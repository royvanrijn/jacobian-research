"""Replay three shared moment halfspaces and their same-profile joins."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_binary_annulus import moments
from check_three_cell_d900_binary_cap import D900, simplex
from check_three_cell_radial_angular_prices import enclose

SOURCE = Path(__file__).with_name("three_cell_d900_binary_annulus_wider_band.json.xz")
# Each guard is the allowed decrease in the endpoint price caused by
# moving away from the original pair of moment inequalities.
GUARDS = {Q(".920"): Q(".017"), Q(".950"): Q(".0158"),
          Q(".970"): Q(".0032"), Q(".975"): Q(".00010")}
LEFT = Q(".892")
CURVATURE = {
    Q(".920"): (Q(".39"),Q(".4"),Q(".887"),Q("7.6")),
    Q(".950"): (Q(".312"),Q(".316"),Q(".879"),Q(16)),
    Q(".970"): (Q(".243"),Q(".244"),Q(".873"),Q(34)),
    Q(".975"): (Q(".222"),Q(".223"),Q(".872"),Q(44)),
}


def curvature(right):
    a,b,c,M = CURVATURE[right]
    assert a*a<1-right*right and b*b<=2*(1-right) and c*c<1-right*right/4
    bound = 3/(2*Q("3.14")**2)*(1/(a*a)+right*(Q("22/7")-b)/a**3+right*Q("11/7")/(8*c**3))
    assert bound<M
    return M


def simplex_chord(lo,hi,deficit_lo,deficit_hi):
    """Lower bound the true endpoint chord by short exact simplex chords."""
    A=simplex(lo)-enclose(deficit_lo)
    B=simplex(hi)-enclose(deficit_hi)
    pieces=32
    values=[]
    for j in range(pieces+1):
        u=Q(j,pieces)
        r=(1-u)*lo+u*hi
        values.append((simplex(r)-enclose(1-u)*A-enclose(u)*B).lower())
    return min(values)-enclose(curvature(hi)*((hi-lo)/pieces)**2/8)


def attained_width_law(records, annulus_start):
    """Moment of an exactly balanced radial partition in survival coordinates."""
    a=annulus_start
    assert 0<a<a+Q(1,3)<Q(2,3)<1
    def laguerre_price(lo,hi):
        return sum(enclose(w)*m for w,m in zip(D900,moments(lo,hi,len(D900)),strict=True))
    x=-laguerre_price(arb(0),-enclose(Q(2,3)).log())
    y=laguerre_price(-enclose(a+Q(1,3)).log(),-enclose(a).log())
    assert enclose(Q(".30739"))<x<enclose(Q(".30740"))
    assert y<enclose(Q(".205665625"))
    v=2*x-y
    vals=[]
    for record in records:
        rho=Q(record["rate"])
        lam,xi=tuple(map(Q,record["prices"][:2]))
        value=enclose(lam)*(y-enclose(Q(record["y_min"])))+enclose(xi)*(v-enclose(Q(record["v_min"])))
        assert value>-enclose(GUARDS[rho])
        vals.append(float(value.lower()))
    print("Attained balanced extending width law",a,"x",float(x.mid()),"y",float(y.mid()),
          "price shifts",vals,flush=True)
    return y


def band(records):
    ctx.prec=300
    rates=tuple(GUARDS)
    assert tuple(Q(record["rate"])for record in records)==rates
    margins=tuple(Q(record["margin"])for record in records)
    for record in records:
        assert Q(record["y_min"])==Q(".205665625") and Q(record["v_min"])==Q(".339946875")
        lam,xi=tuple(map(Q,record["prices"][:2]))
        assert lam>=0 and xi>=0 and lam*Q(record["y_min"])+xi*Q(record["v_min"])>GUARDS[Q(record["rate"])]
    deficits=tuple(m-GUARDS[r]for r,m in zip(rates,margins,strict=True))
    assert deficits==(Q(".0055"),Q(".0036"),Q(".0008"),Q(".00020"))
    reserve=deficits[0]-curvature(rates[0])*(rates[0]-LEFT)**2/2
    assert reserve>Q(".0025")
    print("Start chord reserve coefficient",reserve,flush=True)
    for a,b,u,v in zip(rates[:-1],rates[1:],deficits[:-1],deficits[1:],strict=True):
        bound=simplex_chord(a,b,u,v)
        target = Q(".00019") if b==Q(".975") else Q(".0005")
        assert bound>enclose(target)
        print("Wider region on",a,b,"deficit lower",bound.lower().str(12),flush=True)
    y=attained_width_law(records[:3],Q("17/200"))
    assert enclose(Q(".19964"))<y<enclose(Q(".19965"))
    z=attained_width_law(records,Q("2/25"))
    assert enclose(Q(".20069"))<z<enclose(Q(".20070"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached-prices",action="store_true")
    args=parser.parse_args()
    with lzma.open(SOURCE,"rt") as source:
        records=json.load(source)
    if not args.cached_prices:
        from check_three_cell_d900_binary_annulus_0970 import verify
        for record in records:
            verify(record)
    band(records)


if __name__=="__main__":
    main()
