"""Exclude uniform one-probe absorption even against the exact sharp diagonal at .95."""
from fractions import Fraction as Q
import json
from pathlib import Path
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_angular_diagonal import FINE_CUTS,sharp_gram,width_coefficients
from check_three_cell_radial_angular_prices import enclose,positive_pivots

RATE=Q(19,20)
DEGREE=20

def diagonal_upper(x,cs):
    assert Q(0)<x<=Q(40)
    v=enclose(x)
    w0=(-v).exp()
    ang=[w0*(arb.pi()*v).sqrt(),2*w0*v]
    for j in range(1,len(cs)+1):
        ang.append(ang[j-1]*2*v/(j+1))
    # For every n its normalized sharp coefficient is bounded by
    # (27/2)/pi^2 times the sum of the positive Fourier weights, at most one.
    ratio=2*v/(len(cs)+2)
    assert ratio<1
    tail=(ang[-2]+ang[-1])*arb(27)/(2*(1-ratio))
    return ((sum(a*c for a,c in zip(ang,cs))+tail)/arb.pi()**2).upper()


def verify(directions):
    ctx.prec=640
    scale=RATE**2/(1-RATE**2)
    fore=width_coefficients()
    x0=FINE_CUTS[0]
    # The upper ratio at the origin follows by dropping e^{-x} and bounding
    # each nonnegative power x^((n-1)/2) by its upper endpoint value.
    origin=(diagonal_upper(x0,fore)*enclose(x0).exp()*enclose(scale/x0).sqrt()).upper()
    rows=[(Q(0),x0/scale,origin,True)]
    for a,b in zip(FINE_CUTS,FINE_CUTS[1:]):
        rows.append((a/scale,b/scale,min(arb(1),diagonal_upper(b,fore)),False))
    rows.append((FINE_CUTS[-1]/scale,None,arb(1),False))
    G,_=sharp_gram(rows,RATE,DEGREE)
    B=arb_mat([[enclose(Q(z,2**24)) for z in col] for col in zip(*directions,strict=True)])
    I=arb_mat([[int(i==j) for j in range(DEGREE)] for i in range(DEGREE)])
    pivot=positive_pivots(B.transpose()*(G-I)*B)
    print("exact sharp row has two independent dangerous directions",
          "at",RATE,"comparison pivot",float(pivot),flush=True)

if __name__=="__main__":
    d=json.loads(Path(__file__).with_name("three_cell_sharp_radial_rank_floor_095.json").read_text())
    assert d["degree"]==DEGREE
    assert len(d["probes"])==2 and all(len(row)==DEGREE and all(type(z) is int for z in row)
                                      for row in d["probes"])
    verify(d["probes"])
