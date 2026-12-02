"""Directed signed-reference regression inputs on the 4-by-4 quantile grid.

Unbounded source panels are clipped at a rational Gaussian tail cutoff.
Only the constant, Hermites through degree two, and bounded score/kernel
features occur in the integrated moments, so explicit one-sided tail
integrals suffice.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
import json

from flint import arb, arb_mat, ctx
import numpy as np

from check_three_cell_signed_contact_transfer_panel import (
    Features, Patch, RATES, assemble_panel, gauss, quadrature,
)
from three_cell_signed_contact_directed_kernel import (
    _normal_cdf, directed_joint_covariances, directed_rectangular_grid,
)


FIELDS = ("means", "cross_covariance", "covariance", "head_regression_covariance")


def axis_tiles(left, right, cutoff, width):
    """Split the clipped coordinate interval into bounded subintervals."""
    left = left if left.is_finite() else arb(-cutoff)
    right = right if right.is_finite() else arb(cutoff)
    knots = [left]
    for integer in range(-cutoff+width,cutoff,width):
        point = arb(integer)
        if left < point < right:
            knots.append(point)
        elif not (point <= left or point >= right):
            raise ArithmeticError("Could not resolve a tile endpoint")
    knots.append(right)
    return zip(knots[:-1],knots[1:],strict=True)


def linear_strip(xl, xr, y_lower, y_upper):
    """Map the reference square to a strip with linear upper/lower edges."""
    ll,lr = y_lower
    hl,hr = y_upper
    return Patch((xl+xr)/2,(xr-xl)/2,(ll+lr+hl+hr)/4,(lr+hr-ll-hl)/4,
                 (hl+hr-ll-lr)/4,(hr-lr-hl+ll)/4)


def sector_patches(xl, xr, yl, yr, root3, label):
    """Clip a one-quadrant rectangle to an exact reference sector."""
    if yl >= 0:
        outer,orientation,low,high = 1,1,yl,yr
    elif yr <= 0:
        outer,orientation,low,high = 2,-1,-yr,-yl
    else:
        raise ArithmeticError("The source tile must stay in one quadrant")
    if label not in (0,outer):
        return
    if xr <= 0:
        if label == outer:
            yield None
        return
    if not xl >= 0:
        raise ArithmeticError("The source tile must stay in one quadrant")

    knots = [xl]
    for z in (low/root3,high/root3):
        if xl < z < xr:
            knots.append(z)
        elif not (z <= xl or z >= xr):
            raise ArithmeticError("Could not resolve a sector breakpoint")
    knots.append(xr)
    for left,right in zip(knots[:-1],knots[1:],strict=True):
        height = root3*(left+right)/2
        ray = (root3*left,root3*right)
        lower,upper = (low,low),(high,high)
        if height < low:
            if label == 0:
                continue
        elif height > high:
            if label == outer:
                continue
        elif low < height < high:
            if label == 0:
                upper = ray
            else:
                lower = ray
        else:
            raise ArithmeticError("Could not resolve a sector strip")
        if len(knots)==2 and (height<low or height>high):
            yield None
            continue
        if orientation<0:
            lower,upper = tuple(-y for y in upper),tuple(-y for y in lower)
        yield linear_strip(left,right,lower,upper)


def gaussian_tail(features, cutoff, faces):
    """Absolute moment error on the discarded one-sided Gaussian tails."""
    point = arb(cutoff)
    mass = faces*_normal_cdf(-point)
    radial_second = faces*(point*features.pdf(point)+2*_normal_cdf(-point))
    grid,panel = features.grid,features.panel
    head = (2+max(abs(x).upper() for x in grid.features[panel,1:]))*mass+radial_second
    # The unscaled smooth scores are probabilities. The scaled slope is
    # at most 2*max_z |z phi(z)|/(1-r^2) < 2 here.
    slope_bound = 2*features.pdf(arb(1))/(1-features.rates[-1]**2)
    if not slope_bound < 2:
        raise ArithmeticError("The simple tail slope bound does not apply")
    smooth = np.array([arb(1)]*len(RATES)+[arb(2),arb(1)],dtype=object)
    base = np.array([head]*5+[mass]*(len(grid.mass)-1),dtype=object)
    rows = np.r_[base,mass*smooth]
    errors = np.r_[mass,rows]
    products = np.outer(rows,smooth)
    symmetric = np.vectorize(lambda x: arb(0,x.upper()),otypes=[object])
    return symmetric(errors),symmetric(products)


def _patch_rule(features, patch, products, rules, minimum, error_bits):
    density,bounds = features.product_bounds(patch)
    majorant = 32*density*max(b.upper() for b in bounds).max(1)
    if products:
        majorant *= max(b.upper() for b in bounds[-len(RATES)-2:]).max(1)
    n = minimum
    tolerance = arb(2)**(-error_bits)
    while not majorant*arb(2)**(-2*n) <= tolerance:
        n += 1
        if n>256:
            raise ArithmeticError("Could not meet the quadrature error request")
    if n not in rules:
        rules[n] = gauss(n)
    return rules[n]


def directed_grid_reference_panel(panel, label, *, precision=112, order=24,
                                  score_order=38, error_bits=74, cutoff=11,
                                  width=2):
    """Enclose all signed reference moments on one source panel and label."""
    if not (0<=panel<16 and 0<=label<3 and precision>=64):
        raise ValueError("Expected panel 0..15, label 0..2, and precision >=64")
    if not (2<=order<=256 and score_order>=2 and 0<error_bits<=400
            and cutoff>=2 and 1<=width<=cutoff):
        raise ValueError("Invalid quadrature or clipping parameters")
    with ctx.workprec(precision):
        grid = directed_rectangular_grid(4,RATES[-1],precision=precision)
        f = Features(grid,score_order,panel,label)
        x,y = grid.rectangles[panel]
        faces = sum(not endpoint.is_finite() for endpoint in (*x,*y))
        ordinary,cross = gaussian_tail(f,cutoff,faces)
        wedge = ordinary.copy()
        rules = {}
        for xl,xr in axis_tiles(*x,cutoff,width):
            for yl,yr in axis_tiles(*y,cutoff,width):
                rectangle = linear_strip(xl,xr,(yl,yl),(yr,yr))
                rule = _patch_rule(f,rectangle,True,rules,order,error_bits)
                integrals,products = quadrature(f,rectangle,rule,True)
                ordinary += integrals
                cross += products
                for patch in sector_patches(xl,xr,yl,yr,f.root3,label):
                    # An entire tile in the sector can reuse the ordinary rule.
                    if patch is None:
                        wedge += integrals
                    else:
                        rule = _patch_rule(f,patch,False,rules,order,error_bits)
                        wedge += quadrature(f,patch,rule,False)[0]
        return assemble_panel(grid,panel,ordinary,wedge,cross)


@dataclass(frozen=True)
class MixedRegression:
    coefficients: np.ndarray
    covariance: np.ndarray


def directed_mixed_regression(table, base_gram):
    """Regress on five Hermites and all 15 independent raw Mehler modes.

    All columns of the fit and the Schur complement are interval values.
    A solver still needs an appropriate directed conic representation.
    """
    base = arb_mat(base_gram.tolist())
    joint = table.cross_covariance
    fit = np.array(base.solve(arb_mat(joint.tolist())).tolist(),dtype=object)
    # Evaluate the Schur complement around a fixed dyadic fit. Its
    # dependence on the remaining fit uncertainty is then quadratic.
    approximate = np.vectorize(lambda x:x.mid(),otypes=[object])(fit)
    error = joint-base_gram@approximate
    covariance = table.covariance-joint.T@approximate-approximate.T@error
    covariance -= error.T@(fit-approximate)
    return MixedRegression(fit,covariance)


@lru_cache(maxsize=4)
def _mixed_grams(precision):
    grid = directed_rectangular_grid(4,RATES[-1],precision=precision)
    return directed_joint_covariances(grid,precision=precision)


def _numeric_comparison(result, panel, label, precision, order):
    """Compare midpoints with the separate floating-point transfer quadrature."""
    from three_cell_signed_contact_transfer import (
        _hermites, _quadrature, _simplex_score_values,
    )
    from scipy.special import ndtr

    with ctx.workprec(precision):
        grid = directed_rectangular_grid(4,RATES[-1],precision=precision)
        rectangle = np.asarray(grid.rectangles[panel],dtype=float)
        # Arb infinity converts to NaN on some python-flint versions.
        if panel//4==0:
            rectangle[0,0] = -np.inf
        if panel//4==3:
            rectangle[0,1] = np.inf
        if panel%4==0:
            rectangle[1,0] = -np.inf
        if panel%4==3:
            rectangle[1,1] = np.inf
        points,w = _quadrature(rectangle,order)
        subpoints,subweight = _quadrature(rectangle,order,label)
        rates = tuple(map(float,RATES))
        mass = float(grid.mass[panel])
        head_mu = np.array(grid.features[panel,1:],dtype=float)
        k_mu = np.array(grid.kernel_mean[:-1,panel],dtype=float)
        h_cov = np.array(grid.feature_covariance[panel,1:,1:],dtype=float)
        edges = np.array(grid.edges,dtype=float)
        edges[0],edges[-1] = -np.inf,np.inf
        rho = rates[-1]

        def eval_features(locations):
            score = _simplex_score_values(locations,rates,(label,(label+1)%3))
            signed = np.column_stack((score[:,0],score[:,1,-2]))
            head = _hermites(locations)-head_mu
            cdf = ndtr((edges[None,:,None]-rho*locations[:,None,:])/np.sqrt(1-rho*rho))
            k = np.diff(cdf,axis=1)
            kernels = (k[:,:,0,None]*k[:,None,:,1]).reshape(len(k),16)[:,:-1]-k_mu
            return signed,np.column_stack((head,kernels))

        signed,base = eval_features(points)
        signed_on_sector,base_on_sector = eval_features(subpoints)
        means = np.r_[subweight.sum(),w@signed]/mass
        joint = np.column_stack((subweight@base_on_sector,base.T@(w[:,None]*signed)))/mass
        second = np.empty((len(means),len(means)))
        second[0,:] = second[:,0] = np.r_[subweight.sum(),subweight@signed_on_sector]/mass
        second[1:,1:] = signed.T@(w[:,None]*signed)/mass
        covariance = second-np.outer(means,means)
        residual = covariance-joint[:5].T@np.linalg.solve(h_cov,joint[:5])
        return {key:float(np.max(np.abs(np.asarray(getattr(result,key),dtype=float)-expected)))
                for key,expected in zip(FIELDS,(means,joint,covariance,residual),strict=True)}


def _run(arguments):
    panel,label,options,compare_order,mixed = arguments
    table = directed_grid_reference_panel(panel,label,**options)
    with ctx.workprec(options["precision"]):
        radii = {key:str(max(x.rad().upper() for x in getattr(table,key).flat))
                 for key in FIELDS}
        comparison = (_numeric_comparison(table,panel,label,options["precision"],compare_order)
                      if compare_order else None)
        if mixed:
            fit = directed_mixed_regression(table,_mixed_grams(options["precision"])[panel])
            radii.update({"mixed_"+key:str(max(x.rad().upper() for x in getattr(fit,key).flat))
                          for key in ("coefficients","covariance")})
        return dict(panel=panel,label=label,radii=radii,
                    sector_mass=str(table.means[0]/16),comparison=comparison)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel",type=int)
    parser.add_argument("--label",type=int)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--mixed",action="store_true")
    parser.add_argument("--compare-order",type=int,default=0)
    parser.add_argument("--precision",type=int,default=112)
    parser.add_argument("--order",type=int,default=24)
    parser.add_argument("--score-order",type=int,default=38)
    parser.add_argument("--error-bits",type=int,default=74)
    parser.add_argument("--cutoff",type=int,default=11)
    parser.add_argument("--width",type=int,default=2)
    args = parser.parse_args()
    panels = range(16) if args.panel is None else [args.panel]
    labels = range(3) if args.label is None else [args.label]
    options = {name:getattr(args,name) for name in
               ("precision","order","score_order","error_bits","cutoff","width")}
    jobs = [(p,j,options,args.compare_order,args.mixed) for p in panels for j in labels]
    if args.workers==1:
        records = list(map(_run,jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            records = list(pool.map(_run,jobs))
    if args.label is None:
        with ctx.workprec(args.precision):
            for panel in panels:
                total = sum(arb(x["sector_mass"]) for x in records if x["panel"]==panel)
                if not total.contains(arb(1)/16):
                    raise ArithmeticError("Sector masses do not enclose the panel mass")
    print(json.dumps({"parameters":options,"records":records},sort_keys=True))


if __name__=="__main__":
    main()
