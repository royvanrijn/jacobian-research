#!/usr/bin/env python3
# Second implementation of the upper bounds for the number X(D,m)
# (section "The circles of two consecutive orders" of FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md).
#
# Written on 25 December 2026 by a separate agent during the internal second reading of that section. That agent
# did not read flat_top_linear_angular_two_window.gp or its output. This is a second implementation inside the
# project. It is not an independent replay and not an external review.
#
# Run:  python3 -I flat_top_linear_angular_two_window_circles_second.py
# Recorded output: flat_top_linear_angular_two_window_circles_second.txt.
# Changes from the script as it ran in the second reading: this header only.
#
# A rigorous upper bound for X(D,m) in exact rational arithmetic with outward rounding.
# Every quantity of the chain is nondecreasing in the quantities before it (part 1 of the proposition's proof),
# so replacing a, e_1, eps, exp(tau) and every intermediate value by a rational upper bound gives an upper bound for X,
# and the conditions (10) checked on the upper bounds imply (10).
from fractions import Fraction as F
from math import isqrt, factorial
S = 10**40
def up(x): return F(-((-x.numerator*S)//x.denominator), S)
def sqrt_dn(x): x = F(x); return F(isqrt((x.numerator*S*S)//x.denominator), S)
def sqrt_up(x): x = F(x); return F(isqrt(-((-x.numerator*S*S)//x.denominator))+1, S)
def exp_up(t):
    assert 0 <= t < F(1, 2)
    N = 45
    s = sum(t**j/factorial(j) for j in range(N+1)) + t**(N+1)/factorial(N+1)/(1-t)
    return up(s)
def U1(x): return x**3/(1-x)
def U2(x): return x**3*(3-2*x)/(1-x)**2
def U3(x): return x**3*(9-11*x+4*x*x)/(1-x)**3

def Xup(D, m):
    D = F(D); m = F(m)
    a = up(2/D + 2/sqrt_dn(D)); e1 = up(3/D + F(281, 100)/sqrt_dn(D)); eps = up(2*sqrt_up(D+F(1, 16))/D); f = (4*D+3)/(16*D+1)
    assert eps < F(1, 3)
    lam2 = up(2/(m*D) + 4/D**2 + f*U2(eps))
    def lam1(rho): assert eps*rho < 1; return up(2/(m*D) + 2*rho/D**2 + f*U1(eps*rho)/rho)
    def tau(rho):
        den = 1-rho*lam1(rho); assert den > 0
        return up(((1+rho)**2/(2*D) + 2*lam2)/den)
    r = up(1/(1-2*eps))
    assert r*lam1(r) < 1
    for i in range(4):
        r = min(r, exp_up(tau(r)))
    assert a*r < 1
    assert (1+r)/(m+1) < 1/r
    rp = up(1/(1/r-(1+r)/(m+1)))
    assert eps*rp < 1
    beta = up((r*r/(2*D) + r*lam2/2)/(1-r*lam1(r)))
    gamma = up(2*beta*r*r); omega = up(F(1, 2)+beta*r)
    d2 = up(2/(m*(m+1)*D) + 12/(m*m*D*D) + (e1*U3(a)/a + f*U2(eps))/(m+2))
    d1 = up(2/(m*(m+1)*D) + 6*r/(m*m*D*D) + (e1*U2(a*r)/(a*r) + f*U1(eps*r)/r)/(m+2))
    nu1 = up(2/((m+1)*D) + 2/D**2 + f*U1(eps))
    nu2 = up(4*rp*rp/((m+1)*D) + 6*rp**3/D**2 + f*rp*(U2(eps*rp)+U1(eps*rp)))
    chi = up(r*d2/2 + r*beta*d1 + (rp**3/D + nu1*omega + nu2)/(m+1))
    X = up(2*(m+1)**2/m*chi*r*r + (3+1/m)*gamma)
    return X, r, rp

# note: U_i(x)/x-type quotients are evaluated at the upper bounds of x; they are increasing in x, so this is an upper bound.
for (D, m) in [(110, 4), (66, 30), (64, 200), (512, 4), (63, 200), (65, 30), (105, 4), (89, 5), (74, 8), (63, 1008)]:
    X, r, rp = Xup(D, m)
    print("(D,m)=(%s,%s): (10) holds; X <= %.12f  (r <= %.9f, r' <= %.9f)  %s" % (D, m, float(X), float(r), float(rp), "X<1" if X < 1 else "NOT <1"))
