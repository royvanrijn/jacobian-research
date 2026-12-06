"""Undirected diagnostic of the grouped angular debit on the stored step profiles."""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import i0e, roots_legendre
from scipy.stats import ncx2

INPUT = Path("research/plurality-stability/three_cell_compatible_polar_inputs.json")
EPSILON = 0.01
PENALTY = 1e-5


def profile_experiment(record):
    rho = float(Fraction(record["rate"]))
    x = np.asarray([float(Fraction(t)) for t in record["displacement"]])
    e = np.asarray([float(Fraction(t)) for t in record["survival"]])
    with np.errstate(divide="ignore"):
        radii = np.sqrt(-2*np.log(e))
    lower = radii[:-1].copy()
    upper = radii[1:].copy()
    lower[0] = upper[0]/2
    upper[-1] = lower[-1]+1
    i,j = np.triu_indices(len(x),1)
    width_ceiling = np.minimum.reduce([
        np.abs(x[i]-x[j])/2,
        (1/3)-np.maximum(np.abs(x[i]),np.abs(x[j])),
        np.full_like(i,1/6,dtype=float)])
    L0 = width_ceiling/(1+EPSILON)
    chosen = L0 > 0
    i,j,L0 = i[chosen],j[chosen],L0[chosen]
    i,j,L = np.tile(i,3),np.tile(j,3),np.concatenate((L0/4,L0/2,L0))
    min_rad = np.minimum(lower[i],lower[j])
    max_rad = np.maximum(upper[i],upper[j])
    lo = lower**2/(1-rho)
    hi = upper**2/(1-rho)
    t_edges = np.r_[0,np.geomspace(1e-6,1,80),np.linspace(1.25,24,80)]
    nodes, weights = roots_legendre(12)
    total = max_integrand = 0.0
    for t0,t1 in zip(t_edges[:-1],t_edges[1:]):
        midpoint,halflength = (t0+t1)/2,(t1-t0)/2
        for t, w in zip(midpoint+halflength*nodes,halflength*weights):
            s = np.sqrt(2*t)
            ncp = rho*s*s/(1-rho)
            mass = np.maximum(0,ncx2.cdf(hi,2,ncp)-ncx2.cdf(lo,2,ncp))
            g = 2*np.minimum(mass[i],mass[j])
            scale = np.sqrt(rho)*s/(1-rho)
            a0,a1 = scale*min_rad,scale*max_rad
            # Lower bound on the layer-cake density throughout the box range
            # and both receiving groups. Uses monotonicity of i0e.
            extraction = EPSILON*L*(np.pi*L*a0*np.sin(np.pi*L)
                *np.exp(-a1*(1-np.cos(np.pi*(1+EPSILON)*L)))/i0e(a0))
            value = np.max(PENALTY*L*(g*extraction)**2)
            total += w*np.exp(-t)*value
            max_integrand = max(max_integrand,value)
    return dict(rate=record["rate"],angular_penalty=total,
                largest_latent_integrand=max_integrand)


if __name__ == "__main__":
    data = json.loads(INPUT.read_text())["witnesses"]
    print(json.dumps([profile_experiment(record) for record in data], indent=2))
