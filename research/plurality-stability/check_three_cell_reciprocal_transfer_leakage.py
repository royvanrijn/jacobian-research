"""Directed branch-wide stability comparison for binary transfers with leakage."""
from fractions import Fraction
from flint import arb, ctx


def A(value):
    ratio = Fraction(value)
    return arb(ratio.numerator)/ratio.denominator


def CDF(x):
    return (1 + (x/arb(2).sqrt()).erf())/2


def check():
    ctx.prec = 100
    a = A("0.90")
    sd = (1-a*a).sqrt()
    r0 = (2*arb(2).log()).sqrt()
    phi0 = 1/(2*arb.pi()).sqrt()
    S0 = A("0.00024")*arb(2).sqrt()
    rows = (
        ("0.91","1.65","1.65","0.00005", "0.04","0.000000196"),
        ("0.91","1.70","1.70","0.000025","0.04","0.0000000944"),
        ("0.92","1.65","0.81","0.00005", "0.04","0.0000000850"),
        ("0.95","1.50","1.50","0.000025","0.05","0.000000663"),
        ("0.95","1.50","0.81","0.00005", "0.05","0.000000259"),
    )
    for row in rows:
        b,R,J,delta,h,target = map(A,row)
        zfloor = r0*arb(3).sqrt()/2
        C = phi0*(CDF(R)-CDF((r0*r0-h*h).sqrt()))
        c = CDF(a*zfloor/sd)*(2*CDF(a*h/sd)-1)/h
        def M(s):
            return (b*s*s/(1+b)).exp()/(1-b*b)
        assert A("0.001") < C*h
        coefficient = c/C-2*(M(R).sqrt()+M(J).sqrt()*delta/S0)**2
        assert coefficient > 0
        lower = S0*S0*coefficient
        assert lower > target
        print(row[:4],lower)


if __name__ == "__main__":
    check()
