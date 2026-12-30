#!/usr/bin/env python3
"""Exact numerator algebra and finite Poisson checks with Python 3.12.

Run from the repository root. No limiting zeta pairing is tested.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial, gcd, prod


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


def fifth_cell():
    # Closed box containing (F22). Test independent choices of the two marks.
    box = [(Q(a, 1000), Q(b, 1000)) for a, b in
           ((260, 265), (485, 494), (735, 740))]
    beta = Q(53, 100)
    for x, y, z in product(*box):
        r = x+y+z
        require(Q(1, 4) < x < y < z < Q(3, 4) and 1 < r < Q(3, 2)
                and x+y > Q(121, 192) and z-x < Q(1, 2)
                and 3*x+r > Q(3, 2) and 3*z+r < Q(9, 2),
                ("fifth cell", x, y, z))
        for t in product(*[(v, 1-v) for v in (x, y, z)]):
            require(1 < sum(t) < 2, ("reflected trace", t))
        for a, b, c in product(*box):
            s = (x, 1-c, y, 1-a, z, 1-b)
            require(s[0]+s[1] <= beta and 2-s[3]-s[4] <= beta,
                    ("swapped lengths", s))
    theta, gamma = Q(7, 64), Q(1, 1000)

    def exponents(t, g):
        return (4*t-2, 1-g, 5*t/2-Q(1, 2)-g/2, 1-3*g/2,
                15*t/2-3+2*g+theta*max(0, 7-13*t))

    require(max(exponents(beta, gamma)) < 1, "power saving")
    require(exponents(Q(207, 389), 0)[-1] == 1, "endpoint")
    require(exponents(Q(2, 3), 0)[-1] > 1, "middle third negative control")

    # Squared Vandermonde by double determinant expansion, then check
    # independently by the five-point closed Newton-Cotes rule per axis.
    def moment(interval, k):
        a, b = interval
        return (b**(k+1)-a**(k+1))/(k+1)

    def delta(t):
        x, y, z = t
        return (y-x)*(z-x)*(z-y)

    # delta(p)/2 is the permutation sign for permutations of 0,1,2.
    perms = list(permutations(range(3)))
    integral = sum(delta(p)*delta(q)*prod(moment(t, i+j)
                   for t, i, j in zip(box, p, q))
                   for p, q in product(perms, repeat=2)) / 16
    weights = (7, 32, 12, 32, 7)
    quad = sum(prod(weights[j] for j in indices) *
               delta([a+(b-a)*j/4 for (a, b), j in zip(box, indices)])**2
               for indices in product(range(5), repeat=3))
    quad *= prod((b-a)/90 for a, b in box) / 4
    require(integral == quad > 0, ("mass", integral, quad))
    return factorial(9)*integral


if __name__ == "__main__":
    parity()
    prime_law()
    print("Parity, sharp 1/9 and prime-law identities passed")
    print("Finite Poisson cases", poisson())
    print("Fifth cell, swapped lengths and scaled mass", fifth_cell())
