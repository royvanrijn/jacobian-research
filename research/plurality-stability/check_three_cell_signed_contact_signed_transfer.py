"""Directed signed-transfer contact exclusions on the frozen 4-by-4 grid."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path

from flint import arb, arb_mat, ctx
import numpy as np

from check_three_cell_signed_contact_coupled import (
    ANCHORS, DEGREE, HERMITE_DEGREES, PAIRS, PRECISION, RHO, UNIT,
    ConicRows, affine_matrix_apply, arbq, box_of, build_whitening,
    checked_whitening, constant, dot, dual_affine, frontier_map, head_rows,
    kernel_rows, numeric_ray, panel_data, path_id, residual_rows,
    simplex_numbers, simplex_stability, spectrum_rows,
)
from check_three_cell_signed_contact_global import (
    PRICE_BOUNDS, ROOT, children, coordinate_bounds, grid_for_spec, grid_spec,
)
from check_three_cell_signed_contact_transfer_grid import (
    RATES, directed_grid_reference_panel,
)
from three_cell_signed_contact_assignment import simplex_moments
from three_cell_signed_contact_directed_kernel import directed_joint_covariances


BINS = 4
ROOT_PADDING = Fraction(1,2**32)
RECEIPT = Path(__file__).with_name("three_cell_signed_contact_signed_transfer_verification.json.xz")


@dataclass(frozen=True)
class LocalGram:
    head_normalizer: np.ndarray
    kernel_coefficients: np.ndarray
    kernel_root: np.ndarray
    kernel_normalizer: np.ndarray


@dataclass(frozen=True)
class ReferenceFit:
    means: np.ndarray
    head: np.ndarray
    kernel: np.ndarray
    remainder_root: np.ndarray


def solve(matrix, rhs):
    return np.array(arb_mat(matrix.tolist()).solve(arb_mat(rhs.tolist())).tolist(),
                    dtype=object)


def cholesky(matrix):
    """Enclose the unique positive-diagonal Cholesky factor."""
    n = len(matrix)
    root = np.full((n,n),arb(0),dtype=object)
    for i in range(n):
        for j in range(i+1):
            value = matrix[i,j]-sum(root[i,k]*root[j,k] for k in range(j))
            if i==j:
                if not value>0:
                    raise ArithmeticError("Could not certify a positive Cholesky pivot")
                root[i,j] = value.sqrt()
            else:
                root[i,j] = value/root[j,j]
    return root


def normalized_factor(matrix):
    """Enclose a Cholesky factor and its inverse with midpoint preconditioning.

    The provisional lower-triangular factor has exact dyadic entries.
    Factoring its normalized Gram by interval arithmetic proves the result.
    """
    midpoint = np.vectorize(lambda x:x.mid(),otypes=[object])
    provisional = midpoint(cholesky(midpoint(matrix)))
    eye = np.eye(len(matrix),dtype=object)
    inverse = solve(provisional,eye)
    normalized = inverse@matrix@inverse.T
    correction = cholesky(normalized)
    return provisional@correction,solve(correction,inverse)


def local_gram(gram):
    head = gram[:5,:5]
    mixed = gram[:5,5:]
    coefficients = solve(head,mixed)
    cov = gram[5:,5:]-mixed.T@coefficients
    _,head_normalizer = normalized_factor(head)
    kernel_root,kernel_normalizer = normalized_factor(cov)
    return LocalGram(head_normalizer,coefficients,kernel_root,kernel_normalizer)


def reference_fit(table, gram, local):
    cross = table.cross_covariance
    head = solve(gram[:5,:5],cross[:5])
    kernel = local.kernel_normalizer@(cross[5:]-local.kernel_coefficients.T@cross[:5])
    residual = table.covariance-cross[:5].T@head-kernel.T@kernel
    for i in range(len(residual)):
        residual[i,i] += arbq(ROOT_PADDING)
    root,_ = normalized_factor(residual)
    return ReferenceFit(table.means,head,kernel,root)


def directed_table(case):
    panel,label = case
    table = directed_grid_reference_panel(panel,label,precision=PRECISION)
    # Pass exact dyadic endpoints across workers.
    def endpoints(value):
        return tuple(tuple(map(int,x.man_exp())) for x in (value.lower(),value.upper()))
    with ctx.workprec(PRECISION):
        return [(field.shape,[endpoints(x) for x in field.flat])
                for field in (table.means,table.cross_covariance,table.covariance)]


@dataclass(frozen=True)
class DirectedMoments:
    means: np.ndarray
    cross_covariance: np.ndarray
    covariance: np.ndarray


def fits(data, workers):
    grams = directed_joint_covariances(data.grid,precision=PRECISION)
    local = [local_gram(gram) for gram in grams]
    cases = list(product(range(len(grams)),range(3)))
    if workers==1:
        rows = list(map(directed_table,cases))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(directed_table,cases))
    references = np.empty((len(grams),3),dtype=object)
    for (p,j),row in zip(cases,rows,strict=True):
        table = DirectedMoments(*(np.array([arb(lo).union(arb(hi)) for lo,hi in xs],dtype=object).reshape(shape)
                                  for shape,xs in row))
        references[p,j] = reference_fit(table,grams[p],local[p])
    return local,references


def mehler_rows(problem, grid, local, reference, m, d, full, signed, winner):
    n = len(grid.mass)
    coordinates = problem.new(n,n-1,2)
    head_size = problem.new(n,3) if winner else None
    if signed:
        eta = problem.new(n,3,len(reference[0,0].means))
        flows = np.empty_like(eta)
    aggregates = np.full((n,2),constant(0),dtype=object)
    for c in range(n):
        p = grid.mass[c]
        means = grid.kernel_mean[:-1,c]
        normal = local[c].head_normalizer
        for i in range(3):
            mass, deviation = m[c,i],d[c,i]
            k = (coordinates[c,:,i] if i<2 else
                 -(coordinates[c,:,0]+coordinates[c,:,1]))
            h = [dot(row,deviation) for row in normal]
            if winner:
                magnitude = head_size[c,i]
                problem.soc(magnitude,*h)
                h = (magnitude,)
            energy = (*h,*k)
            if signed:
                energy = (*energy,*eta[c,i])
                fit = reference[c,i]
                flows[c,i] = np.array([
                    mass*mu+dot(a,deviation)+dot(b,k)+dot(s,eta[c,i])
                    for mu,a,b,s in zip(fit.means,fit.head.T,fit.kernel.T,
                                        fit.remainder_root,strict=True)
                ],dtype=object)
                same = flows[c,i,0]
                ref_mass = constant(p*fit.means[0])
                problem.positive(same,mass-same,ref_mass-same,
                                 same-mass-ref_mass+constant(p))
            problem.soc(constant(p),mass*2-constant(p),*(x*2 for x in energy))
            coeff = local[c].kernel_coefficients.T
            root = local[c].kernel_root
            value = [mass*mu+dot(a,deviation)+dot(l,k)
                     for mu,a,l in zip(means,coeff,root,strict=True)]
            value.append(mass-sum(value))
            for t,u in enumerate(value):
                problem.positive(u-mass*grid.kernel_lo[t,c],
                                 mass*grid.kernel_hi[t,c]-u)
            if i<2:
                aggregates[:,i] += value
    problem.eq(*(aggregates[:-1,:]-full[:-1,:2]).ravel())
    return flows if signed else None,head_size


def winner_rows(problem, grid, head, bounds, coordinates, box, m, d, z, size):
    """Integrate the stationary winner inequality with zero winner slack."""
    n = len(grid.mass)
    lower_price,upper_price = PRICE_BOUNDS
    price = problem.new(3)
    slots = problem.new(n,3,3)
    problem.eq(sum(price),*slots.sum(axis=2).ravel())
    for i in range(3):
        problem.positive(price[i]-constant(lower_price),constant(upper_price)-price[i])
        problem.eq(*(slots[:,i,:].sum(axis=0)-price*Fraction(1,3)))
    truth = {next(iter(x.coefficients)):arbq(lo).union(arbq(hi))
             for x,(lo,hi) in zip(coordinates,box,strict=True)}
    rates = np.array([arbq(RHO**k) for k in HERMITE_DEGREES],dtype=object)
    covariance = grid.feature_covariance[:,1:,1:]
    signs = np.array(list(product((-1,1),repeat=5)),dtype=object)
    for c in range(n):
        p = grid.mass[c]
        problem.eq(*(slots[c].sum(axis=0)-price*p))
        for i,k in product(range(3),repeat=2):
            mass,product_price = m[c,i],slots[c,i,k]
            low,high = constant(lower_price),constant(upper_price)
            problem.positive(product_price-mass*lower_price,
                             product_price-mass*upper_price-(price[k]-high)*p,
                             mass*upper_price-product_price,
                             mass*lower_price+(price[k]-low)*p-product_price)
            if i==k:
                continue
            left = rates*(bounds[i,:,0]-bounds[k,:,1])
            right = rates*(bounds[i,:,1]-bounds[k,:,0])
            # Use outward exact dyadic endpoints before choosing the midpoint.
            left = np.array([x.lower() for x in left],dtype=object)
            right = np.array([x.upper() for x in right],dtype=object)
            center,radius = (left+right)/2,(right-left)/2
            corners = signs*radius
            spread = max((u@covariance[c]@u).upper() for u in corners).sqrt().upper()
            average = dot(grid.features[c,1:]*rates,head[i]-head[k])
            interval = sum((coefficient*truth[j] for j,coefficient
                            in average.coefficients.items()),arb(0))
            lo,hi = interval.lower(),interval.upper()
            row = (z[c,i,i]-z[c,i,k]+product_price-slots[c,i,i]
                   +dot(center,d[c,i])+size[c,i]*spread)
            problem.positive(row+mass*hi,
                             row+mass*lo+(average-constant(lo))*p)


def simplex_spectrum():
    """Reference chaos weights from the Taylor series of the stability."""
    series = [Fraction(1)]*(DEGREE+1)
    for k in range(3,DEGREE+1):
        series[k] = series[k-2]*Fraction((k-2)**2,k*(k-1))
    pi = arb.pi()
    return np.array([
        arbq(3*series[k]*(1+Fraction(1,2)**k))/(4*pi) if k%2
        else arbq(3*series[k]*(1-Fraction(1,2)**k))/(4*pi*pi)
        for k in range(1,DEGREE+1)
    ],dtype=object)


def simplex_charge_rows(problem, grid, whiten, reference, head, m, d, z, aggregate,
                        flows, residual_norm, residual_overlap, residual_energy):
    n = len(grid.mass)
    r = RHO
    reference_head = np.array(simplex_moments(),dtype=object)
    rates = tuple(arbq(r**d) for d in HERMITE_DEGREES)
    head_error = np.array([a-constant(b) for a,b in
                           zip(head.flat,reference_head.flat,strict=True)],
                          dtype=object).reshape(head.shape)
    p = grid.mass
    phi = grid.features[:,1:]
    j = np.array([row*mass for row,mass in zip(phi,p,strict=True)],dtype=object)
    theta = j*np.array(rates,dtype=object)
    sector_masses = np.array([[p[c]*reference[c,i].means[0] for i in range(3)]
                              for c in range(n)],dtype=object)
    reference_ou = np.array([[reference[c,i].means[len(RATES)] for i in range(3)]
                              for c in range(n)],dtype=object)
    centered_reference = p[:,None]*(reference_ou-arb(1)/3)-theta@reference_head.T
    panel_error = m-np.vectorize(constant,otypes=[object])(sector_masses)
    panel_error -= affine_matrix_apply(j,head_error.T)
    score_error = aggregate-np.vectorize(constant,otypes=[object])(centered_reference)
    for i,arguments,target in (
        (0,score_error,residual_energy),
        (1,score_error,residual_overlap),
        (2,np.concatenate((panel_error,score_error)),residual_norm),
    ):
        weights,alpha = whiten[i]
        problem.energy(affine_matrix_apply(weights,arguments).ravel(),target*alpha,constant(1))

    uncentered = np.empty_like(z)
    for i in range(3):
        uncentered[:,i,i] = flows[:,i,len(RATES)]
        uncentered[:,i,(i+1)%3] = flows[:,i,-1]
        uncentered[:,i,(i+2)%3] = m[:,i]-flows[:,i,len(RATES)]-flows[:,i,-1]
    problem.eq(*(uncentered.sum(axis=1)-np.vectorize(constant,otypes=[object])
                                      (p[:,None]*reference_ou)).ravel())
    piece = np.empty_like(z)
    for c,i,l in product(range(n),range(3),range(3)):
        owned_head = [m[c,i]*u+v for u,v in zip(phi[c],d[c,i],strict=True)]
        piece[c,i,l] = (uncentered[c,i,l]-m[c,i]*Fraction(1,3)
                        -dot(reference_head[l]*np.array(rates,dtype=object),owned_head))
    shifted = z-piece
    cross = piece.sum(axis=0)
    weights = simplex_spectrum()
    ref_tail = simplex_numbers()[0]-arb(1)/3-arbq(r)*weights[0]-arbq(r*r)*weights[1]
    overlap = z.sum(axis=0)-cross-cross.T
    for i,j in product(range(3),repeat=2):
        overlap[i,j] += constant(ref_tail*(arb(int(i==j))-arb(1)/3)/2)
    label_basis = (np.array((arb(1),arb(-1),arb(0)),dtype=object)/arb(2).sqrt(),
                   np.array((arb(1),arb(1),arb(-2)),dtype=object)/arb(6).sqrt())
    b00,b01,b11 = (dot((label_basis[i][a]*label_basis[j][b]
                        for a,b in product(range(3),repeat=2)),overlap.ravel())
                   for i,j in ((0,0),(0,1),(1,1)))
    problem.soc(b00+b11,b00-b11,b01*2)
    charge, pair_charge = problem.new(n,3),problem.new(3,n,3)
    problem.positive(residual_energy-sum(charge.ravel()))
    for k,(i,j) in enumerate(PAIRS):
        value = overlap[i,i]+overlap[j,j]-overlap[i,j]-overlap[j,i]
        problem.positive(value*r**3-sum(pair_charge[k].ravel()))
    for c,i in product(range(n),range(3)):
        problem.energy(shifted[c,i],charge[c,i],m[c,i])
        for k,(j,l) in enumerate(PAIRS):
            problem.energy([shifted[c,i,j]-shifted[c,i,l]],pair_charge[k,c,i],m[c,i])


def signed_spectrum_rows(problem, absolute, head, flows):
    r = RHO
    modes = tuple(range(1,DEGREE+1))
    cutoff = DEGREE+1
    spectrum = problem.new(DEGREE+4)
    problem.signed_spectrum = [next(iter(a.coefficients)) for a in spectrum]
    w = spectrum[:DEGREE]
    mass_tail,energy_tail,square_tail,slope_tail = spectrum[-4:]
    norm = sum(w)+mass_tail
    energy = dot((r**k for k in modes),w)+energy_tail
    square = dot((r**(2*k) for k in modes),w)+square_tail
    slope = dot((k*r**k for k in modes),w)+slope_tail
    absolute_square = dot((r**(2*k) for k in modes),absolute[:DEGREE])+absolute[-2]
    absolute_slope = dot((k*r**k for k in modes),absolute[:DEGREE])+absolute[-1]
    cross = flows.sum(axis=(0,1))
    si = {a:k+1 for k,a in enumerate(RATES)}
    stability,ref_slope = simplex_numbers()
    problem.eq(norm-(constant(2)-cross[0]*2),
               energy-(constant(stability)-cross[si[r]])*2,
               square-absolute_square-constant(simplex_stability(r*r)+arb(1)/3)+cross[si[r*r]]*2,
               slope-absolute_slope-constant(ref_slope)+cross[-2]*2)
    problem.positive(*spectrum,mass_tail*r**cutoff-energy_tail,
                     energy_tail*r**cutoff-square_tail,slope_tail-energy_tail*cutoff,
                     mass_tail*(cutoff*r**cutoff)-slope_tail)
    problem.energy([energy_tail],square_tail,mass_tail)
    for a in (*ANCHORS,r*r):
        target = square if a==r*r else dot((a**k for k in modes),w)
        problem.positive((constant(simplex_stability(a))-cross[si[a]])*2-target)

    weights = simplex_spectrum()
    reference_head = np.array(simplex_moments(),dtype=object)
    for i,columns in enumerate((slice(0,2),slice(2,5))):
        pair = dot(reference_head[:,columns].ravel(),head[:,columns].ravel())
        problem.eq(w[i]-absolute[i]-constant(weights[i])+pair*2)
    tail = (arb(2)/3-sum(weights),
            stability-arb(1)/3-sum(arbq(r**k)*v for k,v in zip(modes,weights,strict=True)),
            simplex_stability(r*r)-arb(1)/3
            -sum(arbq(r**(2*k))*v for k,v in zip(modes,weights,strict=True)),
            ref_slope-sum(arbq(k*r**k)*v for k,v in zip(modes,weights,strict=True)))
    if any(not a>0 for a in tail):
        raise ArithmeticError("The reference Hermite tail must have positive weights")
    for f,e,t in zip(absolute,spectrum,(*weights,*tail),strict=True):
        problem.soc(f+constant(t),f+constant(t)-e,f-constant(t))
    return norm-w[0]-w[1],energy-w[0]*r-w[1]*(r*r),square-w[0]*(r*r)-w[1]*(r**4)


def model(box, data, whiten, local, reference, signed=True, caps=None, winner=False):
    problem = ConicRows()
    grid = data.grid
    n = len(grid.mass)
    m,d,z = problem.new(n,3),problem.new(n,3,5),problem.new(n,3,3)
    charge,pair_charge = problem.new(n,3),problem.new(3,n,3)
    x,spectrum = problem.new(9),problem.new(DEGREE+4)
    head,bounds = head_rows(problem,x,box)
    if caps is not None:
        for i,j in product(range(3),range(5)):
            lower = max(bounds[i,j,0],caps[j][0])
            upper = min(bounds[i,j,1],caps[j][1])
            if not lower<=upper:
                raise ValueError("Empty retained head interval")
            bounds[i,j] = (lower,upper)
            problem.box_positive(head[i,j]-constant(lower),constant(upper)-head[i,j])
    problem.eq(*(m.sum(axis=1)-np.array([constant(p) for p in grid.mass],dtype=object)),
               *(value-constant(Fraction(1,3)) for value in m.sum(axis=0)),*d.sum(axis=1).ravel())
    assigned = affine_matrix_apply(grid.features[:,1:].T,m).T
    problem.eq(*(assigned+d.sum(axis=0)-head).ravel())
    residual_mass,overlap,energy = spectrum_rows(problem,spectrum,head,bounds)
    aggregate = residual_rows(problem,z,m,charge,pair_charge,head,whiten,overlap,energy)
    full = kernel_rows(problem,grid,head,m,aggregate,whiten,residual_mass,overlap)
    flows,size = mehler_rows(problem,grid,local,reference,m,d,full,signed,winner)
    if winner:
        winner_rows(problem,grid,head,bounds,x,box,m,d,z,size)
    problem.signed_spectrum = []
    if signed:
        budgets = signed_spectrum_rows(problem,spectrum,head,flows)
        simplex_charge_rows(problem,grid,whiten,reference,head,m,d,z,aggregate,flows,*budgets)
    return problem


def dual_bound(problem, ray):
    offset,defect = dual_affine(problem,ray)
    enlarged = set(problem.signed_spectrum)
    # Total signed Parseval mass is at most 2. All other auxiliaries have
    # a realization in the unit cube.
    return (offset+sum((2 if i in enlarged else 1)*abs(d).upper()
                       for i,d in enumerate(defect))).upper()/UNIT


def path_box(path):
    if (not isinstance(path,str) or len(path)%2
            or any(a not in "012345678" or b not in "01" for a,b
                   in zip(path[::2],path[1::2],strict=True))):
        raise ValueError("Invalid signed contact path")
    box = ROOT
    for axis,side in zip(path[::2],path[1::2],strict=True):
        box = children(box,int(axis))[int(side)]
    return box


def execute(record, workers, generation):
    if (record.get("correlation")!=str(RHO) or type(record.get("winner")) is not bool
            or not record.get("witnesses")):
        raise ValueError("Expected a nonempty three-quarter signed witness set")
    with ctx.workprec(96):
        caps,_ = coordinate_bounds(grid_for_spec(record["cap_grid"]),record["cap_prices"])
    grid = panel_data(BINS)
    whitening = build_whitening(grid.grams) if generation else record["whitening"]
    whiten = checked_whitening(whitening,grid.grams)
    local,reference = fits(grid,workers)
    received,results = set(),[]
    for proof in record["witnesses"]:
        path = proof["path"]
        if path in received:
            raise ValueError("Repeated signed contact path")
        received.add(path)
        box = path_box(path)
        instance = model(box,grid,whiten,local,reference,caps=caps,winner=record["winner"])
        ray = numeric_ray(instance) if generation else proof["ray"]
        if ray is None:
            continue
        bound = dual_bound(instance,ray)
        if bound<0:
            results.append(dict(path=path,ray=ray,upper_margin=bound.str(18)))
        elif not generation:
            raise ValueError("Signed contact ray fails directed replay")
    return dict(record,whitening=whitening,witnesses=results)


def read_record(path):
    raw = path.read_bytes()
    return json.loads(lzma.decompress(raw) if path.suffix==".xz" else raw)


def generation_input(resume, probes, winner):
    data = resume.read_bytes()
    parent = json.loads(data)
    if parent["correlation"]!=str(RHO) or parent["settings"].get("regret_coordinates"):
        raise ValueError("Expected expanded three-quarter linear-coordinate boxes")
    frontier = frontier_map(parent)
    paths = [path_id(x["path"]) for x in read_record(probes)]
    for key in paths:
        if key not in frontier or path_box(key)!=box_of(frontier[key]):
            raise ValueError("Probe does not correspond to its exact frontier box")
    return dict(parent_sha256=sha256(data).hexdigest(),correlation=str(RHO),winner=winner,
                cap_grid=grid_spec(parent["settings"]),cap_prices=parent["coordinate_prices"],
                witnesses=[{"path":key} for key in paths])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resume",type=Path)
    parser.add_argument("--verify",type=Path,nargs="?",const=RECEIPT)
    parser.add_argument("--generate",type=Path)
    parser.add_argument("--paths",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--winner",action="store_true",help="include exact zero-slack winner rows")
    args = parser.parse_args()
    if (args.generate is None)==(args.verify is None) or args.workers<1:
        parser.error("Choose either --generate or --verify, with a positive worker count")
    if args.generate and (args.paths is None or args.resume is None):
        parser.error("--generate requires --paths and --resume")
    generation = args.generate is not None
    record = (generation_input(args.resume,args.paths,args.winner)
              if generation else read_record(args.verify))
    if args.resume and not generation:
        if record["parent_sha256"]!=sha256(args.resume.read_bytes()).hexdigest():
            raise ValueError("The signed witness belongs to a different frontier")
    with ctx.workprec(PRECISION):
        result = execute(record,args.workers,generation)
    if generation:
        raw = (json.dumps(result,separators=(",",":"))+"\n").encode()
        args.generate.write_bytes(lzma.compress(raw,preset=9) if args.generate.suffix==".xz" else raw)
    print(json.dumps({"attempted":len(record["witnesses"]),
                      "excluded":[[r["path"],r["upper_margin"]] for r in result["witnesses"]]}))


if __name__=="__main__":
    main()
