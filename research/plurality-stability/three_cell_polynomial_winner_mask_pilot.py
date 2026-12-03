#!/usr/bin/env python3
"""Floating-point winner-mask pilot on the original two-annulus polar grid."""

from itertools import permutations
from math import asinh, pi, sqrt

import argparse
import numpy as np
from scipy.special import ndtri, roots_legendre
from scipy.optimize import minimize
from scipy.stats import qmc

import three_cell_normalized_assignment_pilot as source


def hermites(x, degree):
    out = np.empty((len(x), degree+1))
    out[:, 0] = 1
    out[:, 1] = x
    for j in range(1, degree):
        out[:, j+1] = (x*out[:, j]-sqrt(j)*out[:, j-1])/sqrt(j+1)
    return out


def panel_coefficients(rate, degree, quadrature):
    nodes, weights = roots_legendre(quadrature)
    cut = sqrt(2*np.log(2))
    angular = np.arange(6)*pi/3
    d = np.arange(degree+1)
    m = d[:, None]+d[None, :]
    power = np.where(m<=degree, rate**m, 0)
    mats = []
    for lower, upper in ((0, cut), (cut, 38)):
        r = lower+(upper-lower)*(nodes+1)/2
        w_r = weights*(upper-lower)/2*r*np.exp(-r*r/2)
        for start in angular:
            a = start+(pi/6)*(nodes+1)
            w_a = weights/12
            x = (r[:, None]*np.cos(a)).ravel()
            y = (r[:, None]*np.sin(a)).ravel()
            root = np.sqrt((w_r[:, None]*w_a).ravel())
            left = hermites(x, degree)*root[:, None]
            right = hermites(y, degree)*root[:, None]
            mats.append((left.T @ right)*power)
    return mats


def score_table(x, coeff, degree):
    Hx = hermites(x[:, 0], degree)
    Hy = hermites(x[:, 1], degree)
    scores = np.empty((len(x), 12))
    for k, C in enumerate(coeff):
        scores[:, k] = np.einsum("pi,pi->p", Hx @ C, Hy)
    assert np.max(np.abs(scores.sum(axis=1)-1)) < 1e-10
    return scores


def grid_probes():
    fractions = np.array([.025,.15,.5,.85,.975])
    angles = np.arange(6)*pi/3
    split = sqrt(2*np.log(2))
    points, labels = [], []
    for annulus, (low, high) in enumerate(((0, split), (split, 3.4))):
        for sector, angle in enumerate(angles):
            r = low + (high-low)*fractions
            a = angle + (pi/3)*fractions
            points.extend(np.stack(np.broadcast_arrays(
                r[:, None]*np.cos(a),r[:, None]*np.sin(a)
            ),axis=-1).reshape(-1,2))
            labels.extend([6*annulus+sector]*len(fractions)**2)
    return np.array(points), np.array(labels)


def eta(rate, degree, p, x):
    q = rate*rate/p
    norm = sqrt(2/3*q**(degree+1)/(1-q)*asinh(2*p/(1-p*p))/(2*p))
    return sqrt(2)*norm*np.exp(p*np.sum(x*x,axis=1)/(2*(1+p)))


def group_caps(S, e, off):
    res = {}
    for a in range(3):
        others = [j for j in range(3) if j!=a]
        H = S[:,a]-np.max(S[:,others],axis=1)
        res[(a,)] = -np.quantile(H-e,2/3)+off
        res[tuple(others)] = -np.quantile(-H-e,1/3)+off
    return res


def calibration(S):
    beta = np.zeros(3)
    for it in range(28):
        previous = beta.copy()
        for i in range(3):
            others = [j for j in range(3) if j!=i]
            h = S[:,i]-np.max(S[:,others]-beta[others],axis=1)
            beta[i] = np.quantile(h,2/3)
        beta -= beta.mean()
        if np.max(np.abs(beta-previous))<1e-10:
            break
    return beta


def directional_caps(W, labels, err):
    A = np.zeros((3,3))
    for i in range(3):
        hits = labels==i
        A[i,:] = np.max(W[hits] - W[hits,i:i+1] - err[hits,None],axis=0)
    return A


def adaptive_winner_slack(P, eP, Q, eQ, partition, panel_id, qmc_allowance):
    # At exact cyclic symmetry all labels have the same prices.
    first = np.argmax(partition[:6], axis=1)
    second = np.argmax(partition[6:], axis=1)
    cyclic = (np.array_equal(first, second) and np.array_equal(first[:3], first[3:])
              and len(set(first[:3]))==3)
    beta = np.zeros(3) if cyclic else calibration(Q)
    P = P-beta
    Q = Q-beta
    assigned = np.argmax(partition[panel_id],axis=1)
    B = directional_caps(P,assigned,eP)
    caps = group_caps(Q,eQ,qmc_allowance)
    best = float("inf")
    for low,mid,high in permutations(range(3)):
        gap1 = caps[tuple(sorted((mid,high)))]
        gap2 = caps[(high,)]
        # For price shifts in this order, d_i-d_j must dominate
        # every excess of target j over assigned i.
        # Intersect 0<=g1<=cap1 and the two pair constraints; same for g2.
        a = max(0, B[mid,low])
        b = min(gap1, -B[low,mid])
        c = max(0, B[high,mid])
        d = min(gap2, -B[mid,high])
        m = max(a-b, c-d, a+c+B[low,high], B[high,low]-b-d,
                B[high,low]+B[low,high])
        best = min(best,m)
    return best, max(B[i,j]+B[j,i] for i,j in ((0,1),(0,2),(1,2))), beta


def check(rate, degree, p, margin, partitions, reference, xprobe, panel_id, qmc_pow):
    mats = panel_coefficients(rate,degree,120)
    sample = ndtri(qmc.Sobol(2,scramble=True,seed=751).random_base2(qmc_pow))
    query = score_table(sample,mats,degree)
    probes = score_table(xprobe,mats,degree)
    eQ = eta(rate,degree,p,sample)
    eP = eta(rate,degree,p,xprobe)
    Q = np.einsum("pq,fqi->fpi",query,partitions)
    P = np.einsum("pq,fqi->fpi",probes,partitions)
    ratios = []
    source.kernel_pilot.ANNULI=2
    source.kernel_pilot.SECTORS=6
    kernel=source.kernel_pilot.integrated_kernel(rate,80)
    errors=partitions-reference
    losses=-np.einsum("fpi,pq,qi->f",errors,kernel,reference)
    ratios=np.einsum("fpi,pq,fqi->f",errors,kernel,errors)/losses
    off=0.003
    results=[]
    for part, W, Wq in zip(partitions,P,Q,strict=True):
        adaptive, twocycle, beta = adaptive_winner_slack(W,eP,Wq,eQ,part,panel_id,off)
        chosen=np.argmax(part[panel_id],axis=1)
        centered=W-beta
        uniform=np.max(np.max(centered,axis=1)-centered[np.arange(len(W)),chosen]-margin)
        results.append((uniform,adaptive,twocycle))
    results=np.array(results)
    idx=np.argmax(ratios)
    print("r",rate,"degree",degree,"QMC points",len(sample),"largest ratio",ratios[idx],
          "winner violations on highest ratio",results[idx],flush=True)
    for name,c in zip(("uniform BW2","adaptive price quantile","adaptive opposite pairs"),results.T,strict=True):
        excluded=c>1e-7
        surviving=~excluded
        print(name,"flags",sum(excluded),"/",len(c),"max surviving ratio",
              max(ratios[surviving],default=float("nan")),
              "smallest positive violation", min(c[excluded],default=float("nan")),flush=True)


def uniform_margin(rate, degree, p, R):
    x = np.array([[R,0]])
    tau = np.exp(-R**2/2)
    if tau>=1/3:
        return np.inf
    return (3*eta(rate,degree,p,x)[0]
            + 2*rate/sqrt(2*pi*(1-rate*rate))*sum(ndtri(a+tau)-ndtri(a) for a in (1/3,2/3)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--low-only", action="store_true")
    args = parser.parse_args()
    labels=np.array(list(source.assignments()))
    partitions=np.eye(3)[labels]
    ref_idx=np.arange(12)%6//2
    reference=np.eye(3)[ref_idx]
    good=source.gauge(partitions,reference,64)&np.any(labels!=ref_idx,axis=1)
    partitions=partitions[good]
    probes,panel=grid_probes()
    if args.low_only:
        for r,N in ((.9,38),(.9,50),(.95,80),(.95,100)):
            res = minimize(lambda v: uniform_margin(r,N,*v), [.996,3.8],
                           bounds=((r*r+.0001,.999999),(3.4,8)))
            p,R=res.x
            check(r,N,p,res.fun,partitions,reference,probes,panel,13)
    else:
        for r,N,p,margin in ((.8,70,.99787,.00046),(.85,90,.99844,.00109),
                             (.9,110,.9988,.01055),(.95,215,.99945,.02330)):
            check(r,N,p,margin,partitions,reference,probes,panel,13)


if __name__=="__main__":
    main()
