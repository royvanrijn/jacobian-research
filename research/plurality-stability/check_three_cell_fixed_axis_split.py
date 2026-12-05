"""Directed near-axis envelope on the existing shifted-midpoint width input."""

from fractions import Fraction
import json

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import (
    FIXTURE, HEAD, cosine_weights, gamma_masses, harmonic_table,
)
from check_three_cell_radial_angular_prices import enclose

RATE = Fraction(19,20)
BAND = (Fraction(949999,10**6), Fraction(950001,10**6))
INPUT = FIXTURE.with_name("three_cell_shifted_midpoint_trial.json")
ROWS = ((Fraction(0),Fraction(19,500)), (Fraction(1,40000),Fraction(7,200)))


def axis_fixture():
    data = json.loads(INPUT.read_text())
    assert Fraction(data["rate"])==RATE
    widths = data["widths"]
    denominator = data["denominator"]
    panels = data["panel_count"]
    assert panels==len(widths)
    first = tuple(Fraction(row[0],denominator) for row in widths)
    assert sum(first)==Fraction(panels,3)
    assert 0<=min(first) and max(first)<=1
    half = tuple((1-x)/2 for x in first)
    assert half[0]==0 and min(half[1:])>0
    return tuple(zip(first,half,half,strict=True)), min(half[1:])


def axis_gain_upper(widths, rate):
    scale = 1-rate**2
    edges = [Fraction(k,len(widths)) for k in range(len(widths),-1,-1)]
    masses = gamma_masses(edges, scale)
    mean = masses*arb_mat([[enclose(x-Fraction(1,3)) for x in p] for p in widths])
    sine = masses*harmonic_table(widths,True)
    p = arb.pi()
    weight = [scale,scale*rate*p/2]
    for n in range(2,HEAD+1):
        weight.append(weight[n-2]*rate**2*n/(n-1))
    value = arb(0)
    for n in range(HEAD+1):
        piece = arb(0)
        for m,q in cosine_weights(n):
            if m:
                actual = sum(sine[n,3*(m-1)+j]**2 for j in range(3))
                reference = arb(9)/4 if m%3 else arb(0)
                piece += enclose(q)*(actual-reference)/(m*p)**2
            else:
                piece += enclose(q)*sum(mean[n,j]**2 for j in range(3))
        value += weight[n]*piece
    return value+(1+rate)*rate**(HEAD+1)


def total_kernel(rate, cosine):
    x=rate*cosine
    den=1-x*x
    return (1-rate**2)/den*(1+x*(-x).acos()/den.sqrt())


def split_upper(rate, disk, minimum, eps, height):
    # All arguments of the relevant upper curvature bound lie in the
    # fundamental interval or no closer to 2 than the stated lower bound is to 0.
    outside=minimum-eps-height
    assert 0<outside<arb(1)/4
    cm=(outside-eps).cos_pi()
    co=(2*outside).cos_pi()
    assert 0<co and 0<cm
    disk_weight=disk/(1-rate*cm)
    return (2*eps**2*total_kernel(rate,arb(1))
            +(height+eps)**2*disk_weight
            +2*height**2*total_kernel(rate,co))


def main():
    ctx.prec=256
    widths,minimum=axis_fixture()
    r=enclose(RATE)
    disk=-(1-arb(1)/len(widths)).log()
    axis_upper=axis_gain_upper(widths,r)
    assert axis_upper<0
    print("Axis aligned gain <=",axis_upper.upper(),flush=True)
    lo,hi=map(enclose,BAND)
    shift=max(r-lo,hi-r)
    transport=arb(2)/3*shift/(1-hi)
    for eps,height in ROWS:
        E,H=map(enclose,(eps,height))
        loss=8*E+split_upper(r,disk,enclose(minimum),E,H)
        reserve=-axis_upper-loss-transport
        assert reserve>0
        print("Maximum b error",str(eps),"maximum outer split",str(height),
              "error <=",loss.upper(),"transport",transport.upper(),
              "band margin >=",reserve.lower(),flush=True)


if __name__=="__main__":
    main()
