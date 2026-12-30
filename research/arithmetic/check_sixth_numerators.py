#!/usr/bin/env python3
"""Exact numerator algebra and finite Poisson checks with Python 3.12.

Run from the repository root. No limiting zeta pairing is tested.
"""
from collections import Counter
from fractions import Fraction as Q
from math import comb, gcd


def require(condition, case):
    if not condition:
        raise AssertionError(case)


def parity():
    # y = Z/sqrt(2). Conjugation on |Z|=1 sends y to 1/(2y).
    def g(y):
        return 1 - (1 - y)**2 / (y * Q(1, 2)**2)

    # After multiplication by y^2, degrees are at most four.
    for y in map(Q, range(1, 6)):
        a, b = g(y), g(1 / (2*y))
        require(a == 9 - 4/y - 4*y, ("parity", y))
        # Gap = -16 (Z-Z^{-1})^2, zero exactly at Z=1 and Z=-1.
        require(9*(a+b) - 9 - a*b == -32*(y - 1/(2*y))**2, ("gap", y))

    # m = E Re G >= 9-6 sqrt(2) > 1/2. Test the sharp ratio by
    # clearing the denominator and interpolating the quadratic.
    require(Q(17, 2)**2 > 72, "denominator")
    for m in (1, 2, 3):
        require(9*m*m - (18*m-9) == 9*(m-1)**2, ("ratio", m))
    # Endpoint mixture with E Z = 8/(6 sqrt(2)) attains m=1.
    mean_square = Q(8**2, 72)
    require(0 < mean_square < 1 and 72*mean_square == (9-1)**2, "attainment")


def prime_law():
    # y = uZ, t = u^2. The cleared J is (1-t)^2 J/u.
    def cleared(y):
        return (1/y - 1)*(1-y)**2

    # Laurent powers -3..3 in y, degree <= 3 in t after cancellation.
    for y in map(Q, range(1, 8)):
        # After division by |1-y|^6 only y^{-1}(1-t/y)^{-3}
        # remains, so the weighted Haar mean vanishes.
        require(cleared(y) == (1-y)**3/y, ("mean", y))
        for p in (2, 3, 5, 7):
            t = Q(1, p)
            require(t*cleared(y)*cleared(t/y) == (1-y)**3*(1-t/y)**3,
                    ("norm", y, t))

    # The normalizing mass is (1+4t+t^2)/(1-t)^5. Its coefficient
    # identity has degree four in n. The normalized squared norm
    # is therefore (1-t)/(1+4t+t^2).
    for n in range(5):
        require(comb(n+2, 2)**2 == comb(n+4, 4)+4*comb(n+3, 4)+comb(n+2, 4),
                ("mass", n))


def poisson():
    cases = 0
    for p in (2, 3, 5, 7):
        for q in range(1, 25):
            units = [b for b in range(q) if gcd(b, q) == 1]
            lifts = [a for a in range(p*q) if gcd(a, q) == 1]
            selected = [a for a in lifts if a % p == 0]
            if q % p == 0:
                # Negative control at m=0. The restricted sum cannot be c_q(0).
                require(not selected and units, ("ramified", p, q))
            for m in range(p*q):
                def phases(values):
                    return Counter((a*m) % (p*q) for a in values)

                if q % p:
                    require(phases(selected) == phases(p*b for b in units),
                            ("dilation", p, q, m))
                full = phases(lifts)
                if m % p:
                    # Each orbit under translation by q sums to zero.
                    require(all(full[j] == full[(j+q) % (p*q)] for j in full),
                            ("cancellation", p, q, m))
                else:
                    require(full == phases(b for b in units for _ in range(p)),
                            ("complete", p, q, m))
                cases += 1
    return cases


if __name__ == "__main__":
    parity()
    prime_law()
    print("Parity, sharp 1/9 and prime-law identities passed")
    print("Finite Poisson cases", poisson())
