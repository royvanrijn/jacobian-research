"""Replay the complete D900 exterior cover from .888 through .892."""

import argparse
from fractions import Fraction as Q
from functools import cache
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_exterior_0890 as ancestor
from check_three_cell_d900_inner_0890 import verify_scalar
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import simplex_terms

INPUT = Path(__file__).with_name("three_cell_d900_exterior_0892.json.xz")
LEFT, RIGHT = ancestor.LEFT, ancestor.LATER


def curvature_bathtub(r, radius, c, tau, lam, row):
    """Upper curvature for the fourth-power logarithmic deficit."""
    pi=arb.pi()
    weights=(9/(8*pi),9/(16*pi*pi),9/(64*pi))
    # Use the sharp signed third-degree coefficient from the .888 inner proof.
    loss=((3*pi/8).sqrt(),arb(3).sqrt()/2,(3*pi/2).sqrt()/16)
    budget=enclose(tau/(1-c)*radius**2)
    lam=enclose(lam)
    result=arb(0)
    for j in range(64):
        rate=enclose(LEFT+(r-LEFT)*j/64).union(enclose(LEFT+(r-LEFT)*(j+1)/64))
        powers=(9*rate,4*rate**2,rate**3)
        f1,f2,f3=((x*y).upper() for x,y in zip(powers,loss,strict=True))
        A=(f1*arb(2).sqrt()).upper()
        B=f2
        tail=arb(0)
        for lower,upper,diag,origin in row:
            if lower<2:
                cap=min(Q(2),upper) if upper is not None else Q(2)
                core=enclose(4-2*lower)
                if origin:
                    v=arb(2).sqrt()*(f1+f2*enclose(cap/2).sqrt()+f3*core)/diag
                else:
                    R=enclose(2*cap).sqrt()
                    v=(f1*R+f2*enclose(cap)+f3*core*R)/diag
                assert v < lam, (lower,upper,v,lam)
                if upper is not None and upper<=2:
                    continue
                lower=Q(2)
            assert not origin
            # Above t=2 the positive part is one incomplete Gamma integral
            # minus its exponential mass term. Enclose opposite endpoints.
            row_price=(diag*lam).lower()
            u=2*row_price/(A+(A**2+4*B*row_price).sqrt())
            tt=u**2
            start_p=max(enclose(lower).lower(),tt.lower())
            start_m=max(enclose(lower).upper(),tt.upper())
            end_p=enclose(upper).upper() if upper is not None else None
            end_m=enclose(upper).lower() if upper is not None else None
            if end_p is None or start_p<end_p:
                F=lambda x:A*x.gamma_upper(arb(3)/2)+B*(1+x)*(-x).exp()
                tail+=(F(start_p)-(F(end_p) if end_p is not None else arb(0))).upper()
            if end_m is None or start_m<end_m:
                mass=(-start_m).exp()-((-end_m).exp() if end_m is not None else arb(0))
                tail-=(row_price*mass).lower()
        delta=lam*budget+arb(2)*tail/3
        value,slope,second=simplex_terms(rate)
        Q0=(rate**2*second-7*rate*slope+16*value-sum(x*y for x,y in zip(powers,weights,strict=True))+delta)/rate**4
        result=max(result,Q0.upper())
    return result

@cache
def logarithmic_charges():
    c,tau=Q(".9036537"),Q(".64")
    row=verify_scalar(ancestor.DIRECTION,LEFT,RIGHT,c,tau)
    sizes=map(Q,(".026",".029",".032",".036",".04"))
    prices=map(Q,("46.617","45.356","44.21","42.841","41.587"))
    logarithm=(enclose(RIGHT)/enclose(LEFT)).log()
    return [(b**2,(curvature_bathtub(RIGHT,b,c,tau,p,row)*logarithm**2/2).upper())
            for b,p in zip(sizes,prices,strict=True)]


def verify(data, cost, base, full):
    ctx.prec = 220
    later = str(RIGHT)
    ledger = {"inputs": {later: data["raw"]}, "recipes": {later: data["recipes"]}}
    left, right = ancestor.banks(ledger, base, full, cost)
    ancestor.validate(data, left, right, RIGHT, logarithmic_charges)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    data = ancestor.load(INPUT)
    base = ancestor.load(ancestor.old_base.INPUT)
    full = ancestor.load(ancestor.old_full.INPUT)
    inputs = {"inputs": {str(RIGHT): data["raw"]}}
    cost = ancestor.constants(inputs, base, full, args.workers)
    verify(data, cost, base, full)


if __name__ == "__main__":
    main()
