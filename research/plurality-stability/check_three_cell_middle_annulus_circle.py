"""Directed circle-instability inequality for Gaussian radial variables."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

def verify():
    ctx.prec=120
    lo,hi=Q(9,10),Q(97,100)
    ta,tb=Q(1,4),Q(2)
    NR,NT=35,105
    least=arb(1)
    worst=None
    for i in range(NR):
        r0,r1=map(enclose,(lo+(hi-lo)*i/NR,lo+(hi-lo)*(i+1)/NR))
        for j in range(NT):
            t0,t1=map(enclose,(ta+(tb-ta)*j/NT,ta+(tb-ta)*(j+1)/NT))
            a0=2*r0*t0/(1-r0*r0)
            a1=2*r1*t1/(1-r1*r1)
            lower=(a1.bessel_i(0)/a1.bessel_i(1)).lower()
            upper=(a0.bessel_i(0)/a0.bessel_i(1)).upper()
            r=r0.lower().union(r1.upper())
            M=(r*lower.union(upper)-1).abs_upper()
            gap=-(r1.log()+t1/(1-r1*r1)*M*M)
            if gap.lower()<least:
              worst=(i,j)
              least=gap.lower()
    assert least>arb(1)/100, (least,worst)
    print("Circle-instability exponent margin >",float(least),"worst cell",worst)
if __name__=="__main__":
    verify()
