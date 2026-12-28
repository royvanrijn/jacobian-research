"""Exact finite checks for ZHENG_QUARTIC.md. Run with unoptimized Python 3.12."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, gcd, prod

R = 11
# Low half, including the middle coefficient, of p times the degree-20 factor.
HALF = {5: [5, 5, 5, 7, 6, 2, 1, 2, 2, 4, 3],
        7: [7, 7, 7, 12, 10, 7, 6, -2, -4, -7, -14]}
TRACE37 = [-8, 53, -33, 27, 34, 15, 22, 12, 18, 5, -1, -7, -20, 3, 23, 21, -17]


def interval(x, y, z, w):
    """Real feasibility interval for 108 times the last multiplicity."""
    return max(0, 27*w - 9*z, 27*w - 9*z + 3*y - x), min(27*w, 27*w - 9*z + 3*y)


def vertices(s, limit):
    for h in range(1, limit + 1):
        for x in range(4*h + 1):
            for y in range(4*h - x + 1):
                for z in range(4*h - x - y + 1):
                    v = x, y, z, 4*h - x - y - z
                    if 4 - v.count(0) == s:
                        lo, hi = interval(*v)
                        if lo <= hi:
                            yield h, v


def splitting_data(p, K):
    """Return B/p and the unweighted transition coefficients modulo p^K."""
    M = p**K
    unit = -1
    for _ in range(K):
        unit = (-1 - p**(p-1)*pow(unit, p+1, M)) % M
    assert (1 + unit + p**(p-1)*unit**(p+1)) % M == 0
    # Teichmuller lift of the coefficient of w^4 at t = -3.
    c = pow(3 * pow(27 * pow(256, -1, p), 7, p), M, M)
    assert pow(c, p, M) == c
    ah = [Fraction(1)]
    for n in range(1, p*K + 1):
        j, total = 1, Fraction(0)
        while j <= n:
            total += ah[n-j]
            j *= p
        ah.append(total / n)
    a = [v.numerator * pow(v.denominator, -1, M) % M for v in ah]
    last = [v * pow(c, i, M) % M for i, v in enumerate(a)]

    def entry(P, v):
        x, y, z, w = P[0]-v[0], P[1]-v[1], P[2]-v[2], P[3]-v[3]
        if min(x, y, z, w) < 0:
            return 0
        lo, hi = interval(x, y, z, w)
        result = 0
        for e in range((lo+107)//108, hi//108 + 1):
            d = w - 4*e
            k = z - 3*d
            b = y - 3*k
            j = (x - 3*b)//4
            term = a[j]*a[b]*a[k]*a[d]*last[e]
            result += -term if j % 2 else term
        return result % M

    return unit, entry


def primitive_traces(p):
    """Add the closed walks by support size and least vertex."""
    g = 3 if p == 5 else 2
    K = R + g
    unit, entry = splitting_data(p, K)
    weights = [pow(p*unit, h, p**K) for h in range(K+1)]
    sums = [p**(4*r) for r in range(R+1)]  # empty support
    for s in range(1, 5):
        limit = K if s == 4 else g+s-3
        nodes = list(vertices(s, limit))
        for idx, (h0, start) in enumerate(nodes):
            slope = s - 2 - h0
            prec = g + max(slope, slope*R)
            if prec <= 0:
                break
            mod = p**prec
            # First returns, with B^h0 removed from every step.
            f = [0]*(R+1)
            paths = {start: 1}
            for r in range(1, R+1):
                next_paths = defaultdict(int)
                for u, val in paths.items():
                    val %= mod
                    if not val:
                        continue
                    P = tuple(p*i for i in u)
                    f[r] += val*entry(P, start)
                    if r == R or g + slope*(r+1) <= 0:
                        continue
                    remaining = prec
                    tmp = val
                    while tmp % p == 0:
                        remaining -= 1
                        tmp //= p
                    for j in range(idx+1, len(nodes)):
                        h, v = nodes[j]
                        if h-h0 >= remaining:
                            break
                        coeff = entry(P, v)
                        if coeff:
                            next_paths[v] += val*coeff*weights[h-h0]
                f[r] %= mod
                paths = next_paths
                if not paths:
                    break
            # Coefficients of z f'(z)/(1-f(z)), then restore B^(r h0).
            D = [0]*(R+1)
            for r in range(1, R+1):
                D[r] = (r*f[r] + sum(f[k]*D[r-k] for k in range(1, r))) % mod
                q = p**r
                sums[r] += (q-1)**s * q**(4-s+h0) * pow(unit, r*h0, mod) * D[r]
    traces = []
    for r in range(1, R+1):
        q = p**r
        modulus = q*q*p**g
        value = (sums[r] + modulus//2) % modulus - modulus//2
        assert value % q == 0 and abs(value) <= 21*q*q
        traces.append(value//q)
    return traces


def direct_trace(p, r):
    """Count independently over F_p[X]/(X^r + a X + b) for r = 1,2,3."""
    a, b = {(5, 2): (0, 2), (5, 3): (1, 1),
            (7, 2): (0, 1), (7, 3): (0, 2)}.get((p, r), (0, 0))
    assert r == 1 or (r in (2, 3) and all((x**r+a*x+b) % p for x in range(p)))
    field = list(product(range(p), repeat=r))

    def mul(x, y):
        c = [0]*(2*r-1)
        for i, u in enumerate(x):
            for j, v in enumerate(y):
                c[i+j] += u*v
        for i in reversed(range(r, len(c))):
            c[i-r] -= b*c[i]
            c[i-r+1] -= a*c[i]
        return tuple(v % p for v in c[:r])

    def sub(x, y):
        return tuple((u-v) % p for u, v in zip(x, y))

    rhs = ((-3*27**7 * pow(256**7, -1, p)) % p,) + (0,)*(r-1)
    square = {x: mul(x, x) for x in field}
    cube = {x: mul(x, square[x]) for x in field}
    count = 0
    for y in field:
        freq = defaultdict(int)
        for x in field:
            freq[mul(cube[x], sub(y, x))] += 1
        for z in field:
            count += freq[sub(sub(rhs, cube[z]), mul(cube[y], z))]
    return count - p**(2*r)  # q+1 points at infinity


def divide(f, g):
    """Monic integer polynomial division in ascending order."""
    assert g[-1] == 1
    rem = f[:]
    quotient = [0]*(len(f)-len(g)+1)
    for i in reversed(range(len(quotient))):
        quotient[i] = rem[i+len(g)-1]
        for j, c in enumerate(g):
            rem[i+j] -= c*quotient[i]
    return quotient, rem


def cyclotomics():
    factors = {}
    for n in range(1, 801):
        if sum(gcd(n, j) == 1 for j in range(1, n+1)) > 20:
            continue
        f = [-1] + [0]*(n-1) + [1]
        for d, g in factors.items():
            if n % d == 0:
                f, rem = divide(f, g)
                assert not any(rem)
        factors[n] = f
    return factors


def check_polynomial(p, traces, factors):
    # Newton identities for det(1 - U F/p) on full H^2.
    a = [Fraction(1)]
    powers = [1 + Fraction(t, p**r) for r, t in enumerate(traces, 1)]
    for k in range(1, R+1):
        a.append(-sum(a[-i]*powers[i-1] for i in range(1, k+1))/k)
    assert a[R] != 0
    full = a + a[-2::-1]
    Q, rem = divide([p*v for v in full], [1, -2, 1])
    assert not any(rem) and Q == HALF[p] + HALF[p][-2::-1]
    assert all(any(divide(Q, f)[1]) for f in factors.values())
    values = sum(Q), sum(Q[::2])-sum(Q[1::2])
    assert values == {5: (81, 1), 7: (72, 4)}[p]
    print(f"p={p}, middle={a[R]}, Q(1)={values[0]}, Q(-1)={values[1]}, no cyclotomic factor")


def hasse(p, m):
    """Primitive trace modulo p for t = 1 - m^2, by the multinomial theorem."""
    n = p-1
    coeff = (m*m-1)*pow(27*pow(256, -1, p), 7, p)
    total = 0
    for e in range((20*n+107)//108, 21*n//108 + 1):
        d = n - 4*e
        k = n - 3*d
        b = n - 3*k
        j = (n - 3*b)//4
        assert j+b+k+d+e == n
        multinomial = factorial(n) // prod(map(factorial, (j, b, k, d, e)))
        total += multinomial * (-1)**j * pow(coeff, e, p)
    return total % p


def unrelated_members(primes):
    """Use increasing primes >=109. Carry the congruences for all later m."""
    a, modulus = 2, 35
    for p in primes:
        assert p >= 109 and all(p % i for i in range(2, p))
        inv = pow(modulus, -1, p)
        yield a + modulus*((2-a)*inv % p)
        target = hasse(p, 2)**2 % p
        b = next(j for j in range(3, (p+1)//2) if hasse(p, j)**2 % p != target)
        a += modulus*((b-a)*inv % p)
        modulus *= p


def separate():
    p = 37
    counts = [0]*p
    for x, y, z in product(range(p), repeat=3):
        counts[(-x**4 + x**3*y + y**3*z + z**3) % p] += 1
    c = pow(27*pow(256, -1, p), 7, p)
    traces = [counts[c*(1-j*j) % p]-p*p for j in range(2, 19)]
    assert traces == TRACE37 and len(set(map(abs, traces))) == 17
    assert all(t % p == hasse(p, j) for j, t in enumerate(traces, 2))
    print(f"p=37, traces for j=2,...,18: {traces}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    factors = cyclotomics()
    for p in (5, 7):
        traces = primitive_traces(p)
        print(f"p={p}, primitive traces: {traces}", flush=True)
        assert traces[:3] == [direct_trace(p, r) for r in (1, 2, 3)]
        check_polynomial(p, traces, factors)
    separate()
    primes = [109, 113, 127, 131]
    members = list(unrelated_members(primes))
    for i, (p, m) in enumerate(zip(primes, members)):
        assert m % 35 == 2 and m % p == 2
        for other in members[i+1:]:
            assert other % p not in (0, 1, p-1)
            assert (hasse(p, m)**2 - hasse(p, other)**2) % p
    print(f"First four m in the separated sequence: {members}")
