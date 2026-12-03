"""Directed Arb replay of posterior-clipping dual witnesses by Gaussian cell means."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import factorial
from pathlib import Path
import json
import lzma

from flint import arb, ctx
import numpy as np

import check_three_cell_affine_regret_head as affine
from check_three_cell_signed_contact_coupled import arbq

DENOMINATOR = 2**38
DEFAULT_RECEIPT = Path(__file__).with_name("three_cell_posterior_head_clipping_verification.json")


def projection_test(z):
    """Choose an exact rational dual vector from a dyadic point in the box."""
    points = [int((v.mid()*DENOMINATOR).floor().unique_fmpz()) for v in z]
    total, threshold = 0, None
    for rank, point in enumerate(sorted(points, reverse=True), 1):
        total += point
        if rank*point <= total-DENOMINATOR:
            break
        threshold = Fraction(total-DENOMINATOR, rank*DENOMINATOR)
    residual = [min(threshold, Fraction(point,DENOMINATOR)) for point in points]
    minimum,maximum = min(residual),max(residual)
    return (np.array([arbq(x) for x in residual], dtype=object),
            arbq(maximum), arbq((minimum+maximum)/2))


def load_witness(item):
    rows = [tuple(map(Fraction, row)) for row in item["lambda"]]
    if len(rows) != 2 or any(len(row) != 6 for row in rows):
        raise ValueError("Invalid centered quadratic coefficient array")
    if any((v*DENOMINATOR).denominator != 1 for row in rows for v in row):
        raise ValueError("Non-dyadic posterior coefficient")
    a,b = rows
    third = tuple(-u-v for u,v in zip(a,b,strict=True))
    return np.array([list(map(arbq,v)) for v in (a,b,third)],dtype=object)


def initial_terms(q0, box, lamb, exact):
    target,norms,maps=exact
    q=arbq(q0)
    outer=(1-q).sqrt()
    scale=np.array([q.sqrt()]*2+[q]*3,dtype=object)
    tail = (arb(8)/3)*(maps[0].T@target[:,:2].ravel())
    linear=tail+(2*outer)*(maps[0].T@(lamb[:,1:3]*scale[:2]).ravel()
                           +maps[1].T@(lamb[:,3:6]*scale[2:]).ravel())
    const=-(arb(8)/3)*norms[0]-(2*outer)*sum((lamb[:,1:]*scale*target).ravel())
    norm=sum(t*t for t in lamb.ravel())
    box_lower=sum(min((u*arbq(lo)).lower(),(u*arbq(hi)).lower())
                  for u,(lo,hi) in zip(linear,box,strict=True))
    return (const+box_lower-outer*norm).lower(),outer

def cell_cache(q_fraction, step, radius):
    q=arbq(q_fraction)
    root2=arb(2).sqrt()
    phi0=(2*arb.pi()).rsqrt()
    density=lambda a: phi0*(-a*a/2).exp()
    cdf=lambda a: (-a/root2).erfc()/2
    grid=[arb(i)/step for i in range(-radius*step,radius*step+1)]
    px=[density(a) for a in grid]
    cx=[cdf(a) for a in grid]
    mass=[b-a for a,b in zip(cx,cx[1:])]
    means=[(a-b)/g for a,b,g in zip(px,px[1:],mass)]
    seconds=[(x*y-z*w)/g for x,y,z,w,g in zip(grid,px,grid[1:],px[1:],mass)]
    variance=[1+c-m*m for m,c in zip(means,seconds)]
    k=(q/(1-q)).sqrt()
    # Third spatial derivative in a unit direction is bounded by
    # sqrt(6)*(q/(1-q))^(3/2), via the third Gaussian Hermite moment.
    remainder=arb(6).sqrt()*k**3/6
    maximal_distance=[max(abs(m-a).upper(),abs(m-b).upper())
                      for a,b,m in zip(grid,grid[1:],means,strict=False)]
    smoother=arb(3).sqrt()/2
    n1=[k*m/2 for m in means]
    n3=[arb(3).sqrt()*m for m in n1]
    normal_coef={d:arb(1)/(2**d*factorial(d)) for d in range(1,18)}
    tail=arb(2)**(-20)

    def probability(a,b):
        old_a,old_b=arb(1),arb(1)
        now_a,now_b=a,b
        correction=normal_coef[1]
        for j in range(2,18):
            correction+=normal_coef[j]*now_a*now_b
            old_a,now_a=now_a,a*now_a-(j-1)*old_a
            old_b,now_b=now_b,b*now_b-(j-1)*old_b
        return cdf(a)*cdf(b)+density(a)*density(b)*correction

    def correction(a,b,v_a,v_b,c_ab):
        x=(b-a/2)/smoother
        y=(a-b/2)/smoother
        p_a=density(a)
        mixed=p_a*density(x)/smoother
        aa=-a*p_a*cdf(x)-mixed/2
        bb=-b*density(b)*cdf(y)-mixed/2
        return (aa*v_a+bb*v_b+2*mixed*c_ab)/2

    for i,j in product(range(len(mass)),repeat=2):
        a,b=n3[i],n1[j]
        v_x,v_y=k**2*variance[i],k**2*variance[j]
        v_a=(3*v_x+v_y)/4
        cov0=(3*v_x-v_y)/4
        cov1=v_y/2
        probabilities=[probability(x,y)+correction(x,y,u,v,c)
                       for x,y,u,v,c in ((a-b,a+b,v_a,v_a,cov0),
                                         (-a+b,2*b,v_a,v_y,cov1),
                                         (-a-b,-2*b,v_a,v_y,cov1))]
        radius_bound=(maximal_distance[i]**2+maximal_distance[j]**2).sqrt()
        err=(tail+remainder*radius_bound*(variance[i]+variance[j])).upper()
        moments=np.array([arb(1),means[i],means[j],seconds[i]/root2,means[i]*means[j],seconds[j]/root2],dtype=object)
        yield mass[i]*mass[j],moments,probabilities,err

def replay(receipt):
    ctx.prec = 96
    boxes, covered, hashes = affine.archive_inputs()
    hashes[affine.RECEIPT.name] = sha256(affine.RECEIPT.read_bytes()).hexdigest()
    prior = json.loads(lzma.decompress(affine.RECEIPT.read_bytes()))
    covered |= set(prior["witnesses"])
    if receipt["sha256"] != hashes or tuple(map(Fraction,receipt["interval"])) != affine.BAND:
        raise ValueError("Unexpected original-root input")
    exact = affine.coefficients()
    witnesses = receipt["witnesses"]
    if not witnesses or not set(witnesses) <= set(boxes)-covered:
        raise ValueError("A posterior witness leaves the uncovered frontier")
    jobs = defaultdict(list)
    for path, item in witnesses.items():
        if boxes[path] != affine.path_box(path):
            raise ValueError("A witness changes its original-root leaf")
        q = Fraction(item["q"])
        step, radius = item["panels_per_unit"], item["support_radius"]
        if not (q in affine.SCALES and type(step) is int and step >= 1
                and type(radius) is int and radius >= 1):
            raise ValueError("Invalid directed integration settings")
        lam = load_witness(item)
        base, outer = initial_terms(q, boxes[path], lam, exact)
        jobs[q,step,radius].append((path, lam, base, outer))

    results = {}
    for (q,step,radius), group in jobs.items():
        values = [arb(0) for _ in group]
        for weight,H,p,error in cell_cache(q,step,radius):
            if not weight > 0:
                raise ArithmeticError("Gaussian cell mass was not positive")
            for i,(_,lam,_,_) in enumerate(group):
                linear = lam@H
                dual,maximum,common = projection_test(linear+p)
                centered = [t-common for t in dual]
                lower = 2*sum(u*v for u,v in zip(dual,linear,strict=True))
                lower += 2*(sum(u*v for u,v in zip(centered,p,strict=True))+common)
                lower -= 2*error*sum(abs(t) for t in centered)
                lower -= 2*maximum + sum(t*t for t in dual)
                if lower > 0:
                    values[i] += weight*lower.lower()
        for (path,_,base,outer),integral in zip(group,values,strict=True):
            lower = (base+outer*integral).lower()
            if not lower > 0:
                raise ArithmeticError(f"Posterior dual does not exclude {path}: {lower}")
            print(path,q,lower,flush=True)
            results[path] = lower
    print("verified",len(results),"minimum directed margin",min(results.values()),flush=True)
    return results


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=DEFAULT_RECEIPT,
                        default=DEFAULT_RECEIPT, type=Path)
    args = parser.parse_args()
    replay(json.loads(args.verify.read_text()))


if __name__ == "__main__":
    main()
