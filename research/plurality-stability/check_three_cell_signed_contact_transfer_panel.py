"""Directed signed-reference data on one bounded panel at r=3/4.

The source is [0, Phi^{-1}(3/4)]^2, panel 10 of the four-by-four
quantile grid. Features use reference label zero and the next-label
score at r, as in the numerical signed transfer model.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
import json

from flint import arb, arb_mat, ctx
import numpy as np

from three_cell_signed_contact_directed_kernel import (
    _normal_cdf, _rational, directed_rectangular_grid,
)


RATES = (Fraction(1, 2), Fraction(9, 16), Fraction(1731, 2500), Fraction(3, 4))
PANEL = 10


@dataclass(frozen=True)
class Patch:
    """Reference square map x=x0+xz*z, y=y0+yz*z+yw*w+yzw*z*w."""

    x0: arb
    xz: arb
    y0: arb
    yz: arb
    yw: arb
    yzw: arb


@dataclass(frozen=True)
class PanelEnclosures:
    means: np.ndarray
    cross_covariance: np.ndarray
    covariance: np.ndarray
    head_regression_covariance: np.ndarray


def gauss(n):
    return tuple(arb.legendre_p_root(n,j,weight=True) for j in range(n))


class Features:
    def __init__(self, grid, score_order, panel=PANEL, label=0):
        self.grid = grid
        self.panel = panel
        self.label = label
        self.rates = tuple(map(_rational,RATES))
        self.factor = 1/(2*arb.pi()).sqrt()
        self.root2 = arb(2).sqrt()
        self.root3 = arb(3).sqrt()
        self.normals = (
            ((self.root3/2,-arb(1)/2),(self.root3/2,arb(1)/2)),
            ((-self.root3/2,arb(1)/2),(arb(0),arb(1))),
            ((-self.root3/2,-arb(1)/2),(arb(0),-arb(1))),
        )
        self.score_rule = []
        for z,weight in gauss(score_order):
            t = (z+1)/4
            det = 1-t*t
            self.score_rule.append((weight/(8*arb.pi()*det.sqrt()),1/(2*det),t/det))

    def pdf(self, x):
        return self.factor*(-x*x/2).exp()

    def pdf_bound(self, imaginary):
        return self.factor*(imaginary*imaginary/2).exp()

    def cdf_bound(self, imaginary):
        # Integrate the normal density vertically from the real axis.
        return 1+imaginary*self.pdf_bound(imaginary)

    def score(self, x, y, rate, label, with_slope=False):
        scale = rate/(1-rate*rate).sqrt()
        u,v = ((a*x+b*y)*scale for a,b in self.normals[label])
        squared, product = u*u+v*v, u*v
        value = _normal_cdf(u)*_normal_cdf(v)
        value += sum(weight*(-decay*squared+mixed*product).exp()
                     for weight,decay,mixed in self.score_rule)
        # At these real x,y nodes, the Plackett exponent decomposes as
        # -(u+v)^2/[4(1+t)]-(u-v)^2/[4(1-t)]. On the complex radius-two
        # disk, |t|<=3/4, so both reciprocals have positive real part.
        # Also |1-t^2|>=7/16, with the principal square root analytic.
        majorant = 1/(8*arb.pi()*(arb(7)/16).sqrt())
        error = 8*majorant/arb(2)**(2*len(self.score_rule))
        value += arb(0,error.upper())
        if not with_slope:
            return value
        angle = self.root3/2
        du = self.pdf(u)*_normal_cdf((v-u/2)/angle)
        dv = self.pdf(v)*_normal_cdf((u-v/2)/angle)
        return value,(u*du+v*dv)/(1-rate*rate)

    def score_bound(self, xn, xim, yn, yim, rate, label, with_slope=False):
        scale = rate/(1-rate*rate).sqrt()
        u,v = ((abs(a)*xim+abs(b)*yim)*scale for a,b in self.normals[label])
        # Along real Plackett parameters the real-part quadratic is
        # nonnegative, so discarding it gives a uniform complex bound.
        bound = self.cdf_bound(u)*self.cdf_bound(v)
        bound += ((u*u+v*v+u*v)/(arb(3)/2)).exp()/(2*arb.pi()*self.root3)
        if not with_slope:
            return bound
        angle = self.root3/2
        # For z=a+ib, |z phi(z)| <= (1+|b|) exp(b^2/2)/sqrt(2*pi).
        un,vn = ((abs(a)*xn+abs(b)*yn)*scale for a,b in self.normals[label])
        slope = ((1+u).min(un)*self.pdf_bound(u)*self.cdf_bound((v+u/2)/angle)
                 +(1+v).min(vn)*self.pdf_bound(v)*self.cdf_bound((u+v/2)/angle))
        return bound,slope/(1-rate*rate)

    def at(self, x, y):
        grid,rate = self.grid,self.rates[-1]
        sigma = (1-rate*rate).sqrt()
        head = (x,y,(x*x-1)/self.root2,x*y,(y*y-1)/self.root2)

        def one_direction(z):
            values = [arb(0), *(_normal_cdf((e-rate*z)/sigma) for e in grid.edges[1:-1]), arb(1)]
            return [last-first for first,last in zip(values[:-1],values[1:],strict=True)]

        kx,ky = one_direction(x),one_direction(y)
        smooth = [self.score(x,y,a,self.label) for a in self.rates[:-1]]
        smooth.extend(self.score(x,y,rate,self.label,with_slope=True))
        smooth.append(self.score(x,y,rate,(self.label+1)%3))
        centered = [v-m for v,m in zip(head,grid.features[self.panel,1:],strict=True)]
        return np.array([*centered,*[a*b for a in kx for b in ky][:-1],*smooth],dtype=object)

    def product_bounds(self, patch):
        # Bounds on the complex polydisk |z|,|w|<=2.
        xim = 2*abs(patch.xz)
        yim = 2*(abs(patch.yz)+abs(patch.yw))+4*abs(patch.yzw)
        xn,yn = abs(patch.x0)+xim,abs(patch.y0)+yim
        head = (xn,yn,(xn*xn+1)/self.root2,xn*yn,(yn*yn+1)/self.root2)
        centered = [v+abs(h) for v,h in zip(head,self.grid.features[self.panel,1:],strict=True)]
        rate = self.rates[-1]
        scale = rate/(1-rate*rate).sqrt()
        u,v = scale*xim,scale*yim
        # Each real conditional interval probability is at most one.
        kernel = (1+2*u*self.pdf_bound(u))*(1+2*v*self.pdf_bound(v))
        smooth = [self.score_bound(xn,xim,yn,yim,a,self.label) for a in self.rates[:-1]]
        smooth.extend(self.score_bound(xn,xim,yn,yim,rate,self.label,with_slope=True))
        smooth.append(self.score_bound(xn,xim,yn,yim,rate,(self.label+1)%3))
        jacobian = abs(patch.xz)*(abs(patch.yw)+2*abs(patch.yzw))
        x_real = (abs(patch.x0)-xim).max(0)
        y_real = (abs(patch.y0)-yim).max(0)
        density = jacobian*self.pdf_bound(xim)*self.pdf_bound(yim)
        density *= (-(x_real*x_real+y_real*y_real)/2).exp()
        return density,np.array([*centered,*([kernel]*(len(self.grid.mass)-1)),*smooth],dtype=object)



def quadrature(features, patch, rule, products):
    n = len(rule)
    tail = len(RATES)+2
    count = 5+len(features.grid.mass)-1+tail
    moments = np.full(count+1,arb(0),dtype=object)
    cross = np.full((count,tail),arb(0),dtype=object) if products else None
    for z,w1 in rule:
        x = patch.x0+patch.xz*z
        yp = patch.y0+patch.yz*z
        yw = patch.yw+patch.yzw*z
        for w,w2 in rule:
            y = yp+yw*w
            weight = w1*w2*patch.xz*yw*features.pdf(x)*features.pdf(y)
            vals = features.at(x,y)
            moments[0] += weight
            moments[1:] += vals*weight
            if products:
                cross += np.outer(vals,vals[-tail:])*weight
    density,bounds = features.product_bounds(patch)
    # Cauchy on radius 2 bounds the Taylor tail after 2n terms
    # by 2 M 2^{-2n}. The integral and rule each have mass 2.
    # Applying the difference in each of two coordinates costs 32 M.
    error = 32*density/arb(2)**(2*n)
    moments[0] += arb(0,error.upper())
    moments[1:] += np.array([arb(0,(error*b).upper()) for b in bounds],dtype=object)
    if products:
        radii = np.outer(bounds,bounds[-tail:])*error
        cross += np.vectorize(lambda v:arb(0,v.upper()),otypes=[object])(radii)
    return moments,cross


def directed_reference_panel(*, precision=112, order=34, score_order=38):
    """Enclose moments conditional on the fixed bounded panel.

    Cross covariance rows are the five head Hermites and the first 15
    raw Mehler panel probabilities in target order. Reference columns
    are the sector indicator, four OU scores in RATES order, the scaled
    slope of the last score, and the next-label score at the last rate.
    """
    if precision<64 or min(order,score_order)<2:
        raise ValueError("Use precision >=64 and quadrature orders >=2")
    with ctx.workprec(precision):
        grid = directed_rectangular_grid(4,RATES[-1],precision=precision)
        f = Features(grid,score_order)
        q = grid.edges[3]
        half = q/2
        zero = arb(0)
        rectangle = Patch(half,half,half,zero,half,zero)
        # Within this panel, label zero owns 0<=y<=sqrt(3)x
        # until x=q/sqrt(3), then all y through q.
        strip = q/f.root3
        triangle = Patch(strip/2,strip/2,half/2,half/2,half/2,half/2)
        rest = Patch((q+strip)/2,(q-strip)/2,half,zero,half,zero)
        rule = gauss(order)
        ordinary,cross = quadrature(f,rectangle,rule,True)
        wedge = quadrature(f,triangle,rule,False)[0]+quadrature(f,rest,rule,False)[0]
        return assemble_panel(grid,PANEL,ordinary,wedge,cross)


def assemble_panel(grid, panel, ordinary, wedge, cross):
    """Build the conditional covariance tables from Gaussian integrals."""
    mass = grid.mass[panel]
    if not (ordinary[0]/mass).contains(1):
        raise ArithmeticError("The panel integral does not enclose its known mass")
    tail = len(RATES)+2
    means = np.r_[wedge[0]/mass,ordinary[-tail:]/mass]
    base_mean = np.r_[[arb(0)]*5,grid.kernel_mean[:-1,panel]]
    joint = np.column_stack((wedge[1:-tail]/mass,cross[:-tail]/mass))
    joint -= np.outer(base_mean,means)
    second = np.empty((tail+1,tail+1),dtype=object)
    second[0,0] = means[0]
    second[0,1:] = second[1:,0] = wedge[-tail:]/mass
    second[1:,1:] = cross[-tail:]/mass
    covariance = second-np.outer(means,means)
    gram = arb_mat(grid.feature_covariance[panel,1:,1:].tolist())
    fit = np.array(gram.solve(arb_mat(joint[:5].tolist())).tolist(),dtype=object)
    residual = covariance-joint[:5].T@fit
    return PanelEnclosures(means,joint,covariance,residual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--precision",type=int,default=112)
    parser.add_argument("--order",type=int,default=34)
    parser.add_argument("--score-order",type=int,default=38)
    args = parser.parse_args()
    with ctx.workprec(args.precision):
        result = directed_reference_panel(precision=args.precision,order=args.order,
                                          score_order=args.score_order)
        radii = {name:str(max(x.rad().upper() for x in getattr(result,name).flat))
                 for name in ("means","cross_covariance","covariance","head_regression_covariance")}
        summary = {
            "panel":PANEL,
            "rates":[str(a) for a in RATES],
            "precision":args.precision,
            "order":args.order,
            "score_order":args.score_order,
            "means":[x.str(20) for x in result.means],
            "max_radii":radii,
        }
        print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":
    main()
