"""Floating-point full polar comparison for trimmed widened-label rings."""
from fractions import Fraction
from pathlib import Path
import json

import numpy as np
from scipy.special import gammaincc, gammaln

BASE = Path("research/plurality-stability")
FILES = ("three_cell_equal_pair_aligned_refined_inputs.json",
         "three_cell_equal_pair_aligned_inputs.json")
ORDER = 1000


def experiment(name):
    data = json.loads((BASE/name).read_text())
    x = np.asarray([float(Fraction(t)) for t in data["single_label_mass"]])
    p = np.column_stack((x, (1-x)/2, (1-x)/2))
    t = -np.log([float(Fraction(s)) for s in data["survival"][1:-1]])
    h = np.arange(ORDER+1)
    m = h[:,None,None]
    cap = p[None,:,:]*np.sinc(m*p[None,:,:])
    simplex = np.sinc(h/3)/3
    centers = np.column_stack((0*x,np.pi*(1+x)/2,-np.pi*(1+x)/2))
    arc = np.exp(1j*m*centers[None,:,:])*cap
    trim = arc.copy()
    widened = x > 1/3
    for i,angle in ((1,2*np.pi/3),(2,-2*np.pi/3)):
        trim[:,widened,i] = np.exp(1j*h[:,None]*angle)*cap[:,widened,i]
    trim[1:,widened,0] = -trim[1:,widened,1]-trim[1:,widened,2]
    result = []
    for r in sorted(set([float(Fraction(data["rate"])),.97,.98,.99])):
        d = 1-r*r
        accum = np.zeros(3)
        for n in range(ORDER+1):
            inds = h[n%2:n+1:2]
            mass = -np.diff(np.r_[1.,gammaincc(1+n/2,t/d),0.])
            weights = d*r**n*np.exp(
                2*gammaln(1+n/2)-gammaln(1+(n-inds)/2)-gammaln(1+(n+inds)/2)
            )*(1+(inds>0))
            c = np.einsum("s,msi->mi",mass,cap[inds,:,:])
            f = np.einsum("s,msi->mi",mass,arc[inds,:,:])
            tf = np.einsum("s,msi->mi",mass,trim[inds,:,:])
            accum += [weights@np.sum((c-simplex[inds,None])*(c+simplex[inds,None]),axis=1),
                      weights@np.sum(c*c-np.abs(f)**2,axis=1),
                      weights@np.sum(c*c-np.abs(tf)**2,axis=1)]
        result.append(dict(rho=r,aligned_excess=float(accum[0]),
                           consecutive_loss=float(accum[1]),trimmed_loss=float(accum[2]),
                           analytic_tail=(1+r)*r**(ORDER+1)))
    return dict(input=name,results=result)


if __name__ == "__main__":
    print(json.dumps([experiment(name) for name in FILES],indent=2))
