"""Directed scalar inputs for the balanced stationary-winner quantile cover."""

import argparse
from fractions import Fraction
from math import factorial

from flint import arb, ctx


def enclosure(value):
    value = Fraction(value)
    return arb(value.numerator)/value.denominator


def polar_anchor():
    # Simplex angular coefficients have squared label sum 1/3 at m=0,
    # zero for nonzero multiples of three, and 9/(4 pi^2 m^2) otherwise.
    r = arb(9)/10
    p2 = arb.pi()**2
    total = arb(0)
    for n in range(50):
        gamma = (1+arb(n)/2).gamma()
        numerator = gamma*gamma
        degree = arb(0)
        for m in range(-n,n+1,2):
            if m == 0:
                angular = arb(1)/3
            elif m % 3 == 0:
                continue
            else:
                angular = 9/(4*p2*m*m)
            degree += numerator*angular/(
                factorial((n-m)//2)*factorial((n+m)//2))
        total += (1-r*r)*r**n*degree
    if not total > arb(39)/50:
        raise ValueError("The simplex polar head does not certify the anchor.")
    return total


def cover(radius, mesh):
    if radius <= 0 or mesh <= 0 or mesh % 3:
        raise ValueError("Require a positive radius and mesh divisible by three.")
    rmax = arb(19)/20
    if not (20*rmax**19 < 8 and arb(16)/3 < (arb(7)/3)**2):
        raise ValueError("The maximizer perimeter bound failed")
    h = arb(2)/25
    pi = arb.pi()
    slope = (2/pi).sqrt()*rmax/(1-rmax*rmax).sqrt()
    if not (slope < arb(5)/2 and arb(1)/4-slope*h > arb(1)/20):
        raise ValueError("The anchor ball slope budget failed.")
    if not arb(289)/3750-4*arb(-8).exp() > arb(1)/16:
        raise ValueError("The adjusted score norm does not certify an anchor.")
    radius = enclosure(radius)
    l = arb(2).sqrt()*radius+4+h
    k = arb(361)/78
    n_enclosure = 2*(arb(40).log()+arb(1).exp()*k*l*l)
    n = int(n_enclosure.upper().ceil().unique_fmpz())
    if not arb(n) >= n_enclosure:
        raise ValueError("The integer zero-count enclosure failed.")
    length = pi*pi*l*l*n/h
    phi = (-radius*radius/2).exp()/(2*pi).sqrt()
    tau = min(arb(1),(2*(radius/arb(2).sqrt()).erfc()+arb(4)/mesh).upper())
    diameter = arb(2).sqrt()/(mesh*phi)
    core_error = 3*length/(2*mesh*pi.sqrt())
    return n,length,tau,diameter,core_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius",type=Fraction,default=Fraction(6))
    parser.add_argument("--mesh",type=int,default=3*10**15)
    options = parser.parse_args()
    ctx.prec = 128
    anchor = polar_anchor()
    count,length,tau,diam,core = cover(options.radius,options.mesh)
    print(f"Simplex positive polar head at 0.9: {anchor}")
    print(f"Core radius {options.radius}, quantile intervals per axis {options.mesh}")
    print(f"Zero count per ray and contrast: {count}")
    print(f"Length upper bound per zero set: {length.upper()}")
    print(f"Exterior mass upper bound: {tau.upper()}")
    print(f"Core mismatch upper bound: {core.upper()}")
    print(f"Total mismatch upper bound: {(core+tau).upper()}")
    core_value_error = (5*diam*core).upper()
    total_error = (core_value_error+4*tau).upper()
    print(f"Stationary stability error upper bound: {total_error}")
    print(f"Unchanged-exterior core value error upper bound: {core_value_error}")
    if options.radius == 6 and options.mesh == 3*10**15:
        if not ((core+tau).upper() < arb("2.72e-8") and total_error < arb("1.58e-8")
                and core_value_error < arb("9.1e-15")):
            raise ValueError("The fixed example no longer proves the stated error bounds")


if __name__ == "__main__":
    main()
