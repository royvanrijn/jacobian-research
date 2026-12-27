"""Exact bounds for MULTIVARIATE_UNEQUAL_DECREASES.md.

All interval endpoints in the recurrence are integers in units of 2**-128.
The last 64 height intervals together include the limit 1/b = 0.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import prod

from sympy import Poly, cancel, symbols


S = 2**128
N = 18  # indices 0 through 17


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def first_column():
    x, y, z, p, q, e = symbols("x y z p q e")
    t = cancel(((1-e)**-2-1)/e-1)
    a = 1/((1-e*p)*(1-e*q))
    j = cancel((1/((1-e)**2*(1-e-e*p)*(1-e-e*q))-a)/(2*e)-a)
    r = 2+2*(p+q)+(p+q)**2/2+4*(1-p-q)*e
    count = 0
    for expr in (2-t, r*t-(1+e)*(j-t)/e):
        for raw in cancel(expr).as_numer_denom():
            f = Poly(raw, p, q, e)
            g = Poly(sum(c*(2+x)**(f.degree(p)-i)*(2+y)**(f.degree(q)-k)
                         * (15+z)**(f.degree(e)-l)
                         for (i, k, l), c in f.terms()), x, y, z)
            require(g.coeff_monomial(1) > 0 and min(g.coeffs()) >= 0, "column")
            count += len(g.coeffs())
    return count


def rough():
    def upper(a, j):
        return sum((l+1)*Q(15, 28*a)**l*prod(range(j-l+1, j+1))
                   for l in range(j+1))

    needs = {}
    for a in range(2, 256):
        for i in range(2, 20):
            if 14*a*(i+1)*(i+2) >= (2*a+i)*(15*(2*a+i)+14):
                continue
            if upper(a, i)+Q(2*a+i, a*(i+1))*upper(a, i+1) < 2:
                continue
            require(a <= 25 and i <= 11, ("rough", a, i))
            needs.setdefault(a, []).append(i)
    return needs


def rounded(n, d, high):
    return -((-n)//d) if high else n//d


def fixed(x, high):
    return rounded(S*x.numerator, x.denominator, high)


@lru_cache(None)
def power_sums(b, step, high):
    """A positive b is exact. A nonpositive b encodes a cell for 1/b."""
    e = Q(step, 480)
    if b > 0:
        vals = [0]*N
        for l in range(b):
            d = 480*b-l*step
            for k in range(1, N):
                vals[k] += rounded(S*480**k, d**k, high)
        return vals

    lower = Q(-b, 4096)
    upper = lower+Q(1, 4096)
    result = [0]
    for k in range(1, N):
        if k == 1:
            integral = sum(e**j/(j+1) for j in range(6))
            if high:
                integral += e**6/(1-e)
        elif e:
            integral = ((1-e)**(1-k)-1)/(e*(k-1))
        else:
            integral = Q(1)
        if high:
            val = upper**(k-1)*integral
        else:
            val = lower**(k-1)*(integral-upper*((1-e)**(-k)-1))
        require(val >= 0, "integral bound")
        result.append(fixed(val, high))
    return result


def multiply(x, y, high):
    return [rounded(sum(x[k]*y[i-k] for k in range(i+1)), S, high)
            for i in range(N)]


def geometric(x, high):
    return [fixed(x**i, high) for i in range(N)]


@lru_cache(None)
def factors(b, step, high):
    y = Q(1, b) if b > 0 else Q(-b+int(high), 4096)
    return (power_sums(b, step, high), geometric(y, high),
            geometric(y/(1-Q(step, 480)), high))


def endpoints(a, b, step, high):
    p, c, v = factors(a, step, high)
    r, d, t = factors(b, step, high)
    h = [S]
    for k in range(1, N):
        h.append(rounded(sum((p[j]+r[j])*h[k-j] for j in range(1, k+1)),
                         k*S, high))
    w = multiply(h, multiply(v, t, high), high)
    return h, multiply(c, d, high), [
        rounded(z*480**2, (480-step)**2, high) for z in w
    ]


def interval(a, b, indices, l, r):
    a0, c0, w0 = endpoints(a, b, l, False)
    a1, c1, w1 = endpoints(a, b, r, True)
    low, high = [0]*N, [0]*N
    high[N-2] = w1[N-1]
    for i in range(N-3, -1, -1):
        low[i] = max(0, w0[i+1]-c1[i]-c1[i+1]
                     - rounded(r*(c1[i+1]+high[i+1]), 480, True))
        high[i] = (w1[i+1]-c0[i]-c0[i+1]
                   - rounded(l*(c0[i+1]+low[i+1]), 480, False))
        require(high[i] >= low[i], "recurrence")
    x = Q(1, a)+(Q(1, b) if b > 0 else Q(-b, 4096))
    radius = 2+2*x+x*x/2+4*(1-x)*Q(l, 480)
    for i in indices:
        top = high[i-1]+high[i]
        if top*radius.denominator < radius.numerator*a0[i]:
            continue
        if top*a1[i+1] <= (low[i]+low[i+1])*a0[i]:
            continue
        require(r-l > 1, (a, b, l, r, i))
        m = (l+r)//2
        return interval(a, b, indices, l, m)+interval(a, b, indices, m, r)
    return 1


if __name__ == "__main__":
    print(f"{first_column()} nonzero polynomial coefficients checked", flush=True)
    cases = rough()
    print(f"{sum(map(len, cases.values()))} pairs need intervals", flush=True)
    cells = 0
    for a, indices in cases.items():
        for b in list(range(a+1, 64))+list(range(-63, 1)):
            cells += interval(a, b, indices, 0, 32)
    print(f"{cells} certified terminal intervals")
