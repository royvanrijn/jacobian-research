
#!/usr/bin/env python3
"""Directed local repair and propagation for the wider exterior seed."""
from fractions import Fraction as F

from flint import arb, ctx

ctx.prec=128

def check():
    q=arb(".0005")
    e=arb("1e-35")
    M=arb(19)
    a2=1-e**2/4
    pi=arb.pi()
    far_midpoint_cap=arb("1e-30")
    density=arb(1)/16384
    d=arb("1e-85")

    # The original CF4 price proof only needs alignment and the
    # small calibration radius, both retained at this larger d.
    lam=d.sqrt()+e
    assert lam<arb("2e-35")
    price_test=4*arb("2e7")*d.sqrt()*lam+1100*arb("4e5")*lam
    price_test+=819200*arb(-800).exp()
    assert price_test<arb("1e-26")
    assert arb("2e5")*arb(2).sqrt()*price_test<arb("1e-20")


    assert (-(arb(12)**2)/2).exp()/(2*pi*a2)<far_midpoint_cap
    assert (-(arb("12.001")**2)/2).exp()/(2*pi)>arb("1e-33")
    assert (-(arb("18.32")**2)/2).exp()/(2*pi)>arb("2e-74")

    shift=q+F(5,2).numerator*e/F(5,2).denominator
    assert (-(M*shift+shift**2/2)/a2).exp()>arb(".99")
    assert (M*q+e**2*M**2/(8*a2))/a2<arb(2).log()
    assert M*q/a2 < arb(2).log()
    assert M*e/(2*a2)<arb(".1")
    assert 4*e<arb("1e-16")
    assert arb("1e-16")*14<arb("1e-14")
    assert e*(M+2)<arb("1e-33")
    assert arb("1.2e6")*pi*q*q*far_midpoint_cap<arb("1e-12")

    correction=4*arb(2).sqrt()*arb("1e-20")+arb("1.5e23")*far_midpoint_cap*pi*q*q
    assert correction<arb("2e-13")
    for value in (e,pi.sqrt()*q):
        assert correction*value<arb(1)/3600

    b=arb("1.01")
    start=arb(69)/4
    finish=arb(173)/10
    assert start/arb(290).sqrt()-b>q
    assert finish+b+q<arb("18.32")
    assert start-b>12
    assert (arb(9)/2)/arb(290).sqrt()>q
    assert d<density*arb("1e-16")**2*arb("1e-33")
    assert d<density*q*q*arb("2e-74")
    assert 1-e**2/2>start/finish
    assert 2*arb("1e-20")<arb(1)/200
    print("Exterior seed, weighted repair, and propagation pass at d <= 1e-85.")
if __name__=="__main__":
    check()
