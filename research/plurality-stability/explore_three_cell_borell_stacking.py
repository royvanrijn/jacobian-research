"""Floating-point experiment for the quantile-stack flow."""
import argparse
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ive, ndtr, ndtri, roots_legendre
from scipy.stats import qmc


def j(u, v, r, angular_nodes):
    # Plackett correlation quadrature, with change c = sin(theta).
    zu, zv = ndtri(np.clip(u, 1e-14, 1-1e-14)), ndtri(np.clip(v, 1e-14, 1-1e-14))
    nodes, weights = roots_legendre(angular_nodes)
    a = np.arcsin(r)
    result = np.zeros_like(zu)
    sumsq, prod = zu*zu + zv*zv, 2*zu*zv
    for theta, weight in zip(a*(nodes+1)/2, a*weights/(4*np.pi), strict=True):
        result += weight*np.exp(-(sumsq-np.sin(theta)*prod)/(2*np.cos(theta)**2))
    return u*v + result


def unheated(x, kind, twist):
    if kind == "slabs":
        return np.digitize(x[:, 0], [ndtri(1/3), ndtri(2/3)])
    radius2 = np.sum(x*x, axis=1)/2
    angle = np.arctan2(x[:,1], x[:,0]) - twist*(radius2**2-4.5*radius2+3)
    return ((angle+np.pi/3) % (2*np.pi)/(2*np.pi/3)).astype(int)


def cone_posterior(x, s, twist, radial_nodes, modes, grid):
    a = np.exp(-s)
    sigma2 = 1-a*a
    if twist == 0:
        local = np.arctan2(x[:,1], x[:,0])[:,None] - 2*np.pi*np.arange(3)[None,:]/3
        radius = np.sqrt(np.sum(x*x, axis=1))[:,None]
        xy = a*radius/np.sqrt(sigma2)
        return j(ndtr(xy*np.cos(local+np.pi/6)),ndtr(xy*np.cos(local-np.pi/6)),.5,32)
    rad_samples = np.linalg.norm(x, axis=1)
    rad_grid = np.linspace(0, max(7, np.max(rad_samples)), grid)
    nodes, weights = roots_legendre(radial_nodes)
    R = (nodes+1)*5
    kappa = a*rad_grid[:,None]*R[None,:]/sigma2
    kern = np.exp(-(R[None,:]-a*rad_grid[:,None])**2/(2*sigma2))*R[None,:]*(weights*5)[None,:]/sigma2
    t = R*R/2
    phase = twist*(t*t-4.5*t+3)
    angles = np.arctan2(x[:,1],x[:,0])
    result = np.full((len(x),3),1/3)
    for m in range(1,modes+1):
        if m % 3 == 0: continue
        row = (kern*ive(m,kappa)) @ np.exp(-1j*m*phase)
        h = CubicSpline(rad_grid,row)(rad_samples)*np.exp(1j*m*angles)
        h = h[:,None]*np.exp(-2j*np.pi*m*np.arange(3)[None,:]/3)
        result += (2*np.sin(m*np.pi/3)/(m*np.pi))*h.real
    # Finite truncation can put tiny tail probabilities outside [0,1].
    result = np.maximum(0,result)
    return result/np.sum(result,axis=1)[:,None]


def posterior(x,s,kind,twist,radial_nodes,modes,grid):
    if kind != "slabs":
        return cone_posterior(x,s,twist,radial_nodes,modes,grid)
    c=np.exp(-s)
    sigma=np.sqrt(1-c*c)
    lo=ndtr((ndtri(1/3)-c*x[:,0])/sigma)
    hi=ndtr((ndtri(1/3)+c*x[:,0])/sigma)
    return np.stack((lo,1-lo-hi,hi),axis=1)


def experiment(rate, exponent, times, radial_nodes, modes, grid, seed, twist, correlations):
    sample = ndtri(qmc.Sobol(4,scramble=True,seed=seed).random_base2(exponent))
    x, y = sample[:,:2], rate*sample[:,:2]+np.sqrt(1-rate**2)*sample[:,2:]
    xy = np.concatenate((x,y))
    for kind, eps in (("slabs",0),("simplex",0),("twist",twist)):
        unheat = unheated(xy,kind,eps)
        S = np.mean(unheat[:len(x)]==unheat[len(x):])
        print("input",rate,seed,kind,"stability",S,flush=True)
        for t in times:
            p, q = np.split(posterior(xy,t,kind,eps,radial_nodes,modes,grid),2)
            same = np.mean(np.sum(j(p,q,rate,correlations),axis=1))
            anti = sum(np.mean(j(p[:,i],q[:,j0],-rate,correlations))
                       for i in range(3) for j0 in range(3) if j0!=i)
            print("flow",rate,seed,kind,t,"Borell",same,
                  "stack",-1/3+4/3*same+anti/3,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--rates",nargs="+",type=float,default=(.75,.9))
    parser.add_argument("--times",nargs="+",type=float,default=(.08,.22,.5,1,1.8,2.6))
    parser.add_argument("--exponent",type=int,default=15)
    parser.add_argument("--nodes",type=int,default=220)
    parser.add_argument("--modes",type=int,default=78)
    parser.add_argument("--grid",type=int,default=170)
    parser.add_argument("--twist",type=float,default=.035)
    parser.add_argument("--seeds",nargs="+",type=int,default=(148,407))
    parser.add_argument("--correlation-nodes",type=int,default=32)
    args=parser.parse_args()
    for r in args.rates:
        for seed in args.seeds:
            experiment(r,args.exponent,args.times,args.nodes,args.modes,args.grid,
                       seed,args.twist,args.correlation_nodes)
