"""Finite certificates in ZHENG_MIXED.md. Run with unoptimized Python 3.12."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import factorial, floor, gcd, isqrt, lcm, prod

S = (27, -36, 12, -4, 1)
X = (32, -48, 24, -12, 6, -3, 1)
R = 11
# Low half of the reciprocal factor and the power-basis determinant mod 2347.
CERT = {
    (S, 5): ([5, 5, 5, 7, 6, 2, 1, 2, 2, 4, 3], 1036),
    (S, 13): ([13, 13, 0, -4, -16, -18, -11, -16, 6, 27, 24], 466),
    (X, 5): ([5, 0, 0, -2, -2, 2, -4, 0, 0, 1, 2, -1], 1535),
    (X, 13): ([13, 0, -13, 1, 2, -10, 0, 5, -4, 1, 3, 7], 1981),
}


def breakpoints(A):
    return sorted({Fraction(j, abs(a)) for a in A for j in range(abs(a)+1)})


def check_boundary(A, B):
    """Integer polynomial identity for each possible set of trivial characters."""
    for x in B[:-1]:
        zeros = [i for i, a in enumerate(A) if a*x % 1 == 0]
        z = len(zeros)
        assert abs(sum(1 if A[i] > 0 else -1 for i in zeros)) <= 1
        # Both sides have degree <= len(A). Check one more value than the degree.
        for q in range(2, len(A)+3):
            total = 0
            for bits in product((0, 1), repeat=z):
                active = [1]*len(A)
                for i, bit in zip(zeros, bits):
                    active[i] = bit
                m = sum(a or b for a, b in zip(active, active[1:]))
                k = m+1-sum(active)
                assert k >= 0
                total += (-q)**sum(bits) * (q-1)**k * q**(len(A)-1-m)
            assert total == (-1)**z * q**(z//2)


def gamma_table(p, size, modulus):
    """Morita gamma at integers by its functional equation, in both directions."""
    G = {0: 1}
    for i in range(size):
        G[i+1] = -G[i]*(i if i % p else 1) % modulus
        v = -i-1
        G[v] = -G[v+1]*pow(v if v % p else 1, -1, modulus) % modulus
    return G


def interpolate(values, p, M):
    """From values at 0,...,D-1 with D guard digits to ordinary coefficients."""
    poly = [0]*len(values)
    basis = [1]
    for j in range(len(values)):
        f = unit = factorial(j)
        while unit % p == 0:
            unit //= p
        scale = f//unit
        assert values[0] % scale == 0
        c = (values[0]//scale)*pow(unit, -1, M) % M
        assert c % p**((j+1)//2) == 0
        for i, v in enumerate(basis):
            poly[i] = (poly[i] + v*c) % M
        basis = [a-j*b for a, b in zip([0]+basis, basis+[0])]
        values = [b-a for a, b in zip(values, values[1:])]
    return poly


def transfer(A, B, p, C, G, K):
    """Each interval has a polynomial of degree < D. Return sparse matrix rows."""
    M, D, b = p**K, 2*K, (len(A)-3)//2
    L = len(B)-1
    rows = [defaultdict(int) for _ in range(L*D)]
    for j, (left, right) in enumerate(zip(B, B[1:])):
        mid = (left+right)/2
        floors = [floor(a*mid) for a in A]
        h = -sum(floors)
        assert h >= b
        for d in range(p):
            x = (d+mid)/p
            i = sum(x > y for y in B)-1
            assert B[i]*p <= left+d and right+d <= B[i+1]*p
            values = [prod(G[a*(p*k-d)-c] for a, c in zip(A, floors))
                      for k in range(D)]
            scalar = pow(C, d, M)*(-1)**h*p**(h-b)
            w = [z*scalar % M for z in interpolate(values, p, M)]
            for k in range(D):
                for l, z in enumerate(w):
                    if z:
                        rows[i+l*L][j+k*L] += z
                # Multiply by p*x-d for the next input monomial.
                w = [(p*v-d*z) % M for v, z in zip([0]+w, w)]

    powers = {p**j: j for j in range(K+1)}
    costs = [powers[gcd(M, *row.values())] for row in rows]
    order = sorted(range(len(rows)), key=costs.__getitem__)
    index = {k: i for i, k in enumerate(order)}
    return [(costs[i], [(index[k], z % M) for k, z in rows[i].items() if z % M])
            for i in order]


def matrix_traces(rows, p, g):
    """First returns at the least vertex, with common row factors removed."""
    traces = [0]*(R+1)
    for i, (cost, _) in enumerate(rows):
        prec = g + max(1-cost, R*(1-cost))
        if prec <= 0:
            break
        m, scale = p**prec, p**cost
        f = [0]*(R+1)
        paths = {i: 1}
        for r in range(1, R+1):
            if g+r*(1-cost) <= 0:
                break
            new = defaultdict(int)
            for u, val in paths.items():
                for v, c in rows[u][1]:
                    if v >= i:
                        new[v] += val*(c//scale)
            f[r] = new.pop(i, 0) % m
            paths = {k: x % m for k, x in new.items() if x % m}
            if not paths:
                break
        # Coefficients of z f'(z)/(1-f(z)), then restore the row factors.
        coeff = [0]*(R+1)
        for r in range(1, R+1):
            coeff[r] = (r*f[r] + sum(f[k]*coeff[r-k] for k in range(1, r))) % m
            traces[r] += coeff[r]*scale**r
    return traces


def traces(A, p, t):
    """Traces on H^2_prim(S) or H^4_prim(X)(1), both of weight two."""
    b, g = (len(A)-3)//2, 3 if p == 5 else 2
    assert p**g > 44 and t % p not in (0, 1)
    K = R+g
    M, D = p**K, 2*K
    C = (pow(27*pow(256, -1, p), 7, p) if A == S else -pow(4*pow(27, -1, p), 11, p))
    C = pow(C*t, M, M)
    assert pow(C, p, M) == C
    G = gamma_table(p, (D+3)*p*max(map(abs, A)), M*p**D)
    B = breakpoints(A)
    sums = matrix_traces(transfer(A, B, p, C, G, K), p, g)

    # Gamma values at all possible fractional parts of endpoint arguments.
    polys = [interpolate([G[p*i+y] for i in range(D)], p, M) for y in range(p)]
    gamma = {}
    for x in B[:-1]:
        a = x.numerator*pow(x.denominator, -1, M*p) % (M*p)
        gamma[x] = sum(c*pow(a//p, i, M) for i, c in enumerate(polys[a % p])) % M
    out = []
    for r in range(1, R+1):
        q = p**r
        correction = 0
        for point in B[:-1]:
            if (q-1)*point % 1:
                continue
            x = point
            val = pow(C, int((q-1)*x), M)
            for _ in range(r):
                fs = [a*x % 1 for a in A]
                h, j = int(sum(fs)), (fs.count(0)+1)//2
                assert h+j >= b
                val = val*(-1)**h*p**(h+j-b)*prod(gamma[y] for y in fs) % M
                x = p*x % 1
            assert x == point
            correction += val
        val = sums[r] + correction*pow(q-1, -1, M)
        mod = p**(r+g)
        val = (val+mod//2) % mod - mod//2
        assert abs(val) <= (21 if A == S else 22)*q
        out.append(val)
    return out


def direct(A, p, r):
    """Independent point count by distributions of successive chain prefixes."""
    a, b = {(5, 3): (1, 1), (5, 2): (0, 2), (13, 2): (0, 2)}.get((p, r), (0, 0))
    assert r == 1 or (r in (2, 3) and all((x**r+a*x+b) % p for x in range(p)))
    q = p**r
    field = [tuple(x//p**i % p for i in range(r)) for x in range(q)]

    def encode(v):
        return sum((c % p)*p**i for i, c in enumerate(v[:r]))

    def mul(x, y):
        v = [0]*(2*r-1)
        for i, u in enumerate(x):
            for j, z in enumerate(y):
                v[i+j] += u*z
        for i in reversed(range(r, len(v))):
            v[i-r] -= b*v[i]
            v[i-r+1] -= a*v[i]
        return encode(v)

    times = [[mul(x, y) for y in field] for x in field]
    add = [[encode([u+v for u, v in zip(x, y)]) for y in field] for x in field]
    d = 4 if A == S else 3
    c = 27**7*pow(256**7, -1, p) if A == S else 4**11*pow(27**11, -1, p)
    e_power = [times[times[x][x]][x] if d == 4 else times[x][x] for x in range(q)]
    power = [times[y][x] for x, y in enumerate(e_power)]
    counts = [[0]*q for _ in field]
    for x in range(q):
        counts[x][times[p-1][power[x]]] = 1
    for _ in range(len(A)-2):
        new = [[0]*q for _ in field]
        for x, row in enumerate(counts):
            for y, shift in enumerate(times[e_power[x]]):
                translate = add[shift]
                dest = new[y]
                for i, v in enumerate(translate):
                    dest[v] += row[i]
        counts = new
    # t=-3 in all four tests. Count the whole affine cone, including the vertex.
    cone = sum(row[times[-3*c % p][power[w]]] for w, row in enumerate(counts))
    assert (cone-1) % (q-1) == 0
    primitive = (cone-q**(len(A)-2))//(q-1)
    scale = 1 if A == S else q
    assert primitive % scale == 0
    return primitive//scale


def newton(p, ts):
    """Low coefficients of p det(1-U F/p) with F of weight two."""
    assert len(ts) == R
    f = [Fraction(p)]
    for i in range(1, R+1):
        f.append(-sum(f[-j]*Fraction(ts[j-1], p**j) for j in range(1, i+1))/i)
    return f


def polynomial(A, p, ts):
    f = newton(p, ts)
    if A == S:
        assert f[11] == -f[10] != 0
        # Divide by 1-U through degree 10.
        f = [sum(f[:i+1]) for i in range(11)]
    else:
        assert f[11] != 0
    assert all(c.denominator == 1 for c in f)
    half = list(map(int, f))
    assert half == CERT[A, p][0]
    return half+half[-2::-1]


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def remainder(f, g, p):
    f = trim([a % p for a in f])
    inv = pow(g[-1], -1, p)
    while len(f) >= len(g):
        i, c = len(f)-len(g), f[-1]*inv % p
        for j, a in enumerate(g):
            f[i+j] = (f[i+j]-c*a) % p
        trim(f)
    return f


def coprime(f, g, p):
    f, g = (trim([v % p for v in h]) for h in (f, g))
    while g:
        f, g = g, remainder(f, g, p)
    return len(f) == 1


def multiply(x, y, f, p):
    z = [0]*(len(x)+len(y))
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i+j] += a*b
    return remainder(z, f, p)


def x_power(n, f, p):
    a = [1]
    for bit in bin(n)[2:]:
        a = multiply(a, a, f, p)
        if bit == '1':
            a = remainder([0]+a, f, p)
    return a


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n)+1))


def torsion_multiple():
    L = 1
    for p in range(2, 464):
        if prime(p):
            phi = p-1
            while phi <= 462:
                L *= p
                phi *= p
    return L


def power_determinant(f, L):
    p, n = 2347, len(f)-1
    assert prime(p) and f[-1] % p
    assert coprime(f, [j*a for j, a in enumerate(f)][1:], p)
    y = x_power(L, f, p)
    row, rows = [1], []
    for _ in range(n):
        rows.append(row+[0]*(n-len(row)))
        row = multiply(row, y, f, p)
    det = 1
    for i in range(n):
        k = next(k for k in range(i, n) if rows[k][i])
        if i != k:
            rows[i], rows[k] = rows[k], rows[i]
            det = -det
        pivot = rows[i][i]
        det = det*pivot % p
        for k in range(i+1, n):
            c = rows[k][i]*pow(pivot, -1, p)
            rows[k] = [(v-c*w) % p for v, w in zip(rows[k], rows[i])]
    return det


def cubic_local(f, p):
    if p == 5:
        # A reducible degree 22 polynomial has a factor of degree <= 11.
        for i in range(1, 12):
            h = x_power(17**i, f, 17)
            h += [0, 0]
            h[1] -= 1
            assert coprime(f, h, 17)
    else:
        assert p == 13
        assert coprime(f, [j*a for j, a in enumerate(f)][1:], 17)
        assert [x for x in range(17) if sum(a*x**i for i, a in enumerate(f)) % 17 == 0] == [11, 14]


def local_orders(A):
    B = breakpoints(A)
    ends = [[], []]
    for x in B[:-1]:
        m = sum(1 if a > 0 else -1 for a in A if a*x % 1 == 0)
        if m:
            assert abs(m) == 1
            ends[m < 0].append(x)
    assert len(ends[0]) == len(ends[1]) == (21 if A == S else 22)
    linear = [lcm(*(x.denominator for x in end)) for end in ends]
    proj = [lcm(*((x-end[0]).denominator for x in end)) for end in ends]
    assert linear == proj == ([27, 36] if A == S else [32, 48])


def main():
    for q, allowed in ((5, [1, 2, 3, 4]), (13, [2, 5, 8, 11])):
        assert [a for a in range(q) if (a*a+3) % q and
                (12*a*a*pow(a*a+3, -2, q)+3) % q == 0] == allowed
    L = torsion_multiple()
    for A, name in ((S, 'S'), (X, 'X')):
        check_boundary(A, breakpoints(A))
        local_orders(A)
        for p in (5, 13):
            ts = traces(A, p, -3)
            print(f'{name} at {p}, traces {ts}', flush=True)
            small = [direct(A, p, r) for r in range(1, 4 if p == 5 else 3)]
            assert small == ts[:len(small)]
            f = polynomial(A, p, ts)
            det = power_determinant(f, L)
            assert det == CERT[A, p][1]
            values = sum(f), sum(f[::2])-sum(f[1::2])
            if A == S:
                assert values == {5: (81, 1), 13: (12, 4)}[p]
            else:
                assert values == (3, 1)
                cubic_local(f, p)
            print(f'  direct {small}, half {f[:len(f)//2+1]}, values {values}, determinant {det}')
    # A good conic value at 7, with two extra primitive roots at -1.
    ts = traces(S, 7, 6)
    f = newton(7, ts)
    assert f[11] == -f[10] != 0
    f = f[:11]+[-c for c in reversed(f[:11])]
    assert sum(f[::2]) == sum(f[1::2])
    assert sum(i*c*(-1)**i for i, c in enumerate(f)) == 0
    print('S at 7, t=6, primitive polynomial divisible by (1+U)^2')
    print('All checks passed.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    main()
