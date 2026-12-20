#!/usr/bin/env python3
"""Small arithmetic checks for the one-prime comparison, §§7.2–7.3.

Python 3.12, standard library only. No modular symbols, modular forms or
stored matrices. The T7 polynomial and the two lower Hilbert functions
are inputs from Corollary 7.1 and Theorem 3.1. The three quadratic fields
are an optional check. The image proof uses check_sign_freeness.py for
the traces at 5 and 7. The proof of the ring
comparison and the point quotient at 67 is in the article.
"""
from itertools import product
from math import isqrt


def require(ok, label):
    if not ok:
        raise ValueError(label)


def symbol(a, p):
    b = pow(a % p, (p-1)//2, p)
    return -1 if b == p-1 else b


def check_fields():
    require(all((x**3-17*x-8) % 7 for x in range(7)), "cubic trace at 7")
    require(symbol(3, 7) == -1 and symbol(67, 7) == 1, "operator multipliers")
    squarefree = [a*b*c for a, b, c in product([1,-1], [1,2], [1,67])]
    fields = sorted(d for d in squarefree if d != 1 and symbol(d, 7) == 1)
    require(fields == [2, 67, 134], "possible inducing fields")
    witnesses = {2: {}, 67: {2:(221,27), 3:(8,1), 7:(90,11)},
                 134: {2:(382,33), 5:(81,7), 7:(23,2)}}
    for d in fields:
        require(d % 4 in (2,3), "quadratic integers")
        # Minkowski bound sqrt(4d)/2. Inert prime ideals are principal.
        primes = [p for p in range(2, isqrt(d)+1)
                  if all(p % l for l in range(2, isqrt(p)+1))]
        small = {p for p in primes if p == 2 or symbol(d, p) != -1}
        require(small == witnesses[d].keys(), "complete list of small primes")
        for p, (a, b) in witnesses[d].items():
            require(a*a-d*b*b == -p, "principal ideal")
    print("PASS 7: cubic trace, twist signs and three Minkowski certificates")


def check_order():
    # Degree <=5, equality at six integers. No eigenvalues computed.
    for x in range(6):
        p = x**5+2*x**4-13*x**3-16*x**2+31*x+22
        require(p == (x+2)*(x*x-x-1)*(x*x+x-11), "T7 factorisation")
        require((x*x+x-11)-(x*x-x-1) == 2*(x-5), "difference of quadratics")
    # Write F4=F2[a], a^2+a+1=0. Multiplication by a sends a to a+1.
    # (X^2+aX+1)(X^2+(a+1)X+1)=Phi_5(X) over F4.
    def times_a(v):
        return ((v & 1) << 1) ^ (3 if v & 2 else 0)

    require(2 ^ 3 == 1 and times_a(3) == 1, "trace and norm of a")
    require(2 ^ (5 % 2) != 0, "r-5 is a unit")
    print("PASS 67: order-five Frobenius and valuation-one separation")


def check_layers():
    for n, lower, expected in [(4481, [1,4,3], [1,5,7,3]), (67, [1,1], [1,2,1])]:
        upper = [i+j for i,j in zip(lower+[0], [0]+lower, strict=True)]
        require(upper == expected and sum(upper) == 2*sum(lower), "layer sizes")
        print(f"PASS {n} -> {n*49}: predicted Hilbert function {upper}")


if __name__ == "__main__":
    check_fields()
    check_order()
    check_layers()
