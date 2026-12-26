"""Bounds in MULTIVARIATE_SHARED_HERMITE_MOTION.md. Use python-flint 0.9.0."""
from argparse import ArgumentParser
from fractions import Fraction
from math import prod

from flint import arb, ctx


def require(test):
    if not test:
        raise ArithmeticError("failed inequality or inconclusive enclosure")


def check_recurrence():
    """Test (1) and the unsummed identity in (4), including the capped tail."""
    rows = [(11003, 11005), (9008, 9007)]
    X = sum(Fraction((a-b)**2, a) for a, b in rows)
    slopes = []
    for a, b in rows:
        d = b-a
        indices = range(1, d+1) if d > 0 else range(-d)
        slopes.extend((1 if d > 0 else -1, abs(d)/(a*X), i/(a*X)) for i in indices)

    for m in (1, 2, 7, 14, 15):
        h = Fraction(1, m)
        for l in (Fraction(1, 80), Fraction(1, 48)):
            z = Fraction(3, 8)

            def P(j, x):
                return prod(x-i*l*h for i in range(j)) if j >= 0 else 0

            weight = 1
            previous = 0
            for k in range(m+1):
                x = l*k*h
                G = prod((1+sign*l*c*x/(1+sign*l*l*nu*h))**sign
                         for sign, c, nu in slopes)
                D = (G-1)/l
                M = (D-x)/l
                B = (sum(2*x*c/(1+sign*l*l*nu*h)/(1+sign*l*l*nu*h+sign*l*c*x)
                         for sign, c, nu in slopes)-2*x)/l
                derivative = sum(2*l*((nu+c*k)*h/(1+sign*l*l*(nu+c*k)*h)
                                      -nu*h/(1+sign*l*l*nu*h))
                                 for sign, c, nu in slopes)
                require(derivative == 2*x+l*B)
                for j in range(m+4):
                    a = min(1, j*h)
                    left = max(0, min(1, (j-1)*h))
                    right = min(1, (j+1)*h)
                    E = ((D-x*M)*P(j, x)+a*(1+(l-x)*D)*P(j-1, x)
                         -(a+right)*P(j+1, x)-(l*a*a+z*a)*P(j, x)-a*left*P(j-1, x))
                    direct = (G-x*D-z*x)*P(j, x)+a*(l-x)*G*P(j-1, x)
                    require(direct == (1-a)*P(j, x)-z*P(j+1, x)+l*E-P(j+2, x))
                    require(weight*x*P(j, x) == previous*P(j, x))
                previous = weight*(l-x)*G
                weight = weight*(m-k)*G/(k+1)
            require(previous == 0)


def verify(extra):
    check_recurrence()
    ctx.prec = 128+extra
    l, H, J = arb(9)/400, arb(1)/14, arb(8)/5
    Z, r, s = arb("2.4"), arb("3.25"), arb("4.5")
    require(1999*l*l > 1)
    require(4*r < 3*s and max(j*(r/s)**(j-1) for j in (1, 2, 3)) < J)

    def values(R):
        w = R+l
        a = 1-l*l*H
        c = a-l*w
        require(c > 0)
        D = w/c
        M = (w*w+l*H*w)/c
        B = 2*w*(1/a/c-1)/l
        U = D+w*M
        V = 1+(w+l)*D
        E = U+V/R+2*R+l+Z+1
        C = (U-w-w**3)/R+(B-2*w*w)/2+2*R**2/3+4*l*H*R+l*l*H*H
        gap = R*R-1-Z*R-l*E
        require(gap > 0)
        return gap, C, V

    gap, C, v = values(r)
    p, Q, _ = values(s)
    yz = (s+l)/p
    w = s+l
    a = 1-l*l*H
    c = a-l*w
    Dh = l*J/c+w*(l*l+l*l*J)/c**2
    Mh = ((2*w+l*H)*l*J+l*w)/c+(w*w+l*H*w)*(l*l+l*l*J)/c**2
    M = (w*w+l*H*w)/c
    Uh = Dh+l*J*M+w*Mh
    Vh = l*J*w/c+(w+l)*Dh
    Bh = 2*J*(1/a/c-1)+2*w/l*(l*l/a**2/c+(l*l+l*l*J)/a/c**2)
    Eh = Uh+Vh/s+J*v/r+(2*J+1)*r+J*(2*l+Z+2)
    yh = (J+l*Eh)/p
    speed = Z*Z+(1+l*Z)*(C+1)
    L = 2*Z+l*(C+1)+(1+l*Z)*Q*yz
    F = (1+l*Z)*(1+(Uh-(1+3*w*w)*l*J)/s+(Bh-4*w*l*J)/2+4*l*r+2*l*l*H+Q*yh)
    require(2+l*speed < Z and L < 21 and F < 10)
    require((41*(-21*l).exp()-20)/21 > arb(1)/4)
    require(arb(4).log()+(l*Z).asin() < arb.pi()/2)
    print("Contraction margins", gap, p)
    print("Displacement and Lipschitz bounds", l*speed, L, F)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.extra_bits)
