"""Verify fixed-rate angular weighted variance bounds with an extra probe."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import json
from flint import arb,arb_mat,ctx
from check_three_cell_radial_angular_prices import enclose,positive_pivots

def row(x, harmonic):
    k = arb(harmonic)/2
    return (k+1).gamma()/factorial(harmonic)*x**k*(-x).hypgeom_1f1(k,harmonic+1)

def cap_gram(rate,m,J):
    d=1-rate**2
    r,kappa,k=map(enclose,(rate,rate**2/d,Q(m,2)))
    lo=Q(1,1000)
    pts=[lo]
    while pts[-1]<12:
        ps=pts[-1]*Q(51,50)
        # Exact modest denominators retain short intervals after rounding.
        cap=-(-10000000*ps//1)
        pts.append(Q(cap,10000000))
    powers=[arb(0) for _ in range(2*J+1)]
    first=enclose(lo)
    w0=row(kappa*first,m)
    assert w0>0
    for j in range(len(powers)):
        powers[j]=(first.gamma_lower(1+k+j)*first**k/w0)
    for a0,b0 in zip(pts,pts[1:]+[None],strict=True):
        a,b=enclose(a0),enclose(b0) if b0 else None
        w=row(kappa*a,m)
        assert w>0
        # Exact gamma recurrence at positive integer shapes.
        aa=(-a).exp()
        bb=(-b).exp() if b is not None else arb(0)
        fa,fb=aa,bb
        sa,sb=aa,bb
        for j in range(m+len(powers)):
            if j>=m:
                powers[j-m]+=(sa-sb)*factorial(j)/w
            fa*=a/(j+1)
            sa+=fa
            if b is not None:
                fb*=b/(j+1)
                sb+=fb
    basis=arb_mat([
       [r**(k+j)*(arb(factorial(j))/factorial(j+m)).sqrt()
        *arb((-1)**i*comb(j+m,j-i))/factorial(i) if i<=j else arb(0)
        for i in range(J+1)] for j in range(J+1)])
    moments=arb_mat([[powers[i+j] for i in range(J+1)]for j in range(J+1)])
    means=basis*arb_mat([[(k+i+1).gamma()]for i in range(J+1)])
    ed=1-r*r
    mm=arb(0)
    for n in range(m,500,2):
        mm+=ed*r**n*(1+arb(n)/2).gamma()**2/(factorial((n-m)//2)*factorial((n+m)//2))
    # The omitted matching-parity polar coefficients have sum <= r**500.
    mm_up=(mm+r**500).upper()
    out=basis*moments*basis.transpose()-means*means.transpose()/mm_up
    # The reciprocal row bound is 1 + c/(kappa*t) for these two harmonics.
    c=arb(2)/arb.pi() if m==1 else arb(2)
    tol=(r**(m+2*(J+1))*(1+c/(m*kappa))/ed).upper()
    return out,tol

def verify(entry):
    rate = Q(entry["rate"])
    m, J = entry["harmonic"], entry["degree"]
    assert m in (1, 2) and 0 < rate < 1 and J >= 0
    finite, increment, continuum = (
        Q(entry[key]) for key in ("finite", "increment", "continuum")
    )
    assert 0 < finite < continuum < 1 and increment > 0
    direction = entry["direction"]
    assert len(direction) == J+1 and all(type(a) is int for a in direction)
    G, tail = cap_gram(rate,m,J)
    v = arb_mat([[enclose(Q(x,2**24))] for x in direction])
    I = arb_mat([[int(i == j) for j in range(J+1)] for i in range(J+1)])
    pivot = positive_pivots(enclose(finite)*I+enclose(increment)*v*v.transpose()-G)
    assert enclose(finite)+tail < enclose(continuum)
    print(rate, "harmonic",m,"variance coefficient",1-continuum,
          "extra mode price",increment/finite,"finite pivot",float(pivot),flush=True)


def main():
    ctx.prec = 900
    path = Path(__file__).with_name("three_cell_angular_radial_rank_one.json")
    entries = json.loads(path.read_text())
    assert [(Q(e["rate"]),e["harmonic"]) for e in entries] == [
        (r,m) for r in (Q(".92"),Q(".95")) for m in (1,2)
    ]
    for entry in entries:
        verify(entry)


if __name__ == "__main__":
    main()
