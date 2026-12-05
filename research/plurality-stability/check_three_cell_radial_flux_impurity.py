"""Verify uniform Gaussian radial impurity bounds from endpoint inequalities."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

ROWS = (
    (".75",".85",".012"),
    (".85",".88",".0115"),
    (".88",".90",".0108"),
    (".88",".95",".0063"),
    (".95",".95",".0072"),
    (".95",".98",".0035"),
    (".98",".99",".0022"),
)


def verify(lo,hi,impurity):
    assert 0<lo<=hi<1 and 0<impurity<Q(2,9)
    l,u,d=map(enclose,(lo,hi,impurity))
    pi=arb.pi()
    H0=arb(1)/2+((-enclose(Q(2,5))/arb(2).sqrt()).erf())/2
    H1=arb(1)/2+((-enclose(Q(11,25))/arb(2).sqrt()).erf())/2
    assert H1<arb(1)/3<H0
    Delta=(3*((-l).acos()**2-(l/2).acos()**2)/(4*pi**2)
           -(-enclose(Q(2,25))).exp()*l.asin()/pi)
    B=(2*(enclose(Q(11,25))**2/2).exp()/(1-u**2).sqrt()-u)/(1-u)-1
    assert B>0
    chi=32*d*d*(1+(1/(4*d)).log())/pi**2
    gap=Delta-u*d-u*((B*chi).sqrt()+(u*d).sqrt())**2
    assert gap>0,(lo,hi,impurity,gap)
    print(lo,hi,"impurity >",impurity,"margin >",float(gap.lower()))


def label_energy_at_nineteen_twentieths():
    """Lower bound on the individual stability excess at rate .95."""
    r = enclose(Q(19,20))
    q = enclose(Q(4307,10000))
    assert (1+(q/arb(2).sqrt()).erf())/2 < arb(2)/3
    steps = 256
    h = r.asin()/steps
    pi = arb.pi()
    halfspace_excess = h*sum((-q*q/(1+(j*h).sin())).exp()
                             for j in range(1,steps+1))/(2*pi)
    gap = 3*((-r).acos()**2-(r/2).acos()**2)/(4*pi**2)-2*halfspace_excess
    assert gap > enclose(Q(16563,100000)), gap
    print("r=.95 individual stability excess >",float(gap.lower()))


def main():
    ctx.prec=192
    for row in ROWS:
        verify(*map(Q,row))
    label_energy_at_nineteen_twentieths()


if __name__=="__main__":
    main()
