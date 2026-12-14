"""Finite integer checks of the local counting identities. Python 3, no imports outside stdlib."""
from functools import cache
from itertools import combinations
from math import gcd, lcm, prod


@cache
def factors(n):
    assert n > 0
    p, fs = 2, []
    while p*p <= n:
        e = 0
        while n % p == 0:
            e += 1
            n //= p
        if e:
            fs.append((p, e))
        p += 1
    if n > 1:
        fs.append((n, 1))
    return tuple(fs)


def rad(n):
    return prod(p for p, _ in factors(n))


def triples(cap):
    return [(a, w-a, w) for w in range(2, cap+1)
            for a in range(1, w) if gcd(a, w) == 1]


@cache
def data(row):
    # Recover the least common square and the cube parts directly.
    d = prod(p for p, e in factors(prod(row)) if e == 1)
    W = J = 1
    for q in row:
        y = prod(p for p, e in factors(d*d*q) if e % 2)
        W *= y
        assert d*d*q % y**3 == 0
        r = prod(p**((e-3)//2 if e % 2 and e >= 3 else e//2)
                 for p, e in factors(q))
        J *= y*r
    L = rad(prod(row))
    assert J % L == 0 and J**2 * W == d*d*prod(row)
    return L, J//L


def check_pair(x, y):
    L, J = data(x)
    R, K = data(y)
    g = [gcd(a, b) for a, b in zip(x, y)]
    G = prod(g)
    delta = abs(x[0]*y[2] - x[2]*y[0])
    assert delta > 0 and delta % G == 0
    assert G <= rad(G)**3 * J*K
    for k in range(3):
        H, U, ratios = 1, 1, []
        for i in range(3):
            if k == i:
                continue
            a, b = x[i]*y[k], y[i]*x[k]
            assert abs(a-b) == delta and gcd(a, b) == g[i]*g[k]
            a, b = a//gcd(a, b), b//gcd(a, b)
            H *= max(a, b)
            U = lcm(U, rad(a), rad(b), rad(abs(a-b)))
            ratios.append((a, b))
        assert H*G*g[k] == prod(max(x[i]*y[k], y[i]*x[k]) for i in range(3) if i != k)
        assert (L*R//rad(G)*(delta//G)) % U == 0
        (a, b), (c, d) = ratios
        assert a*d != b*c
        if k == 2:
            # z' = (1-t)/(s-t), z = s z'
            assert (d-c)*b*y[2] == (a*d-b*c)*y[0]
            assert (d-c)*a*x[2] == (a*d-b*c)*x[0]
    return G > rad(G)**3


def check_cluster(rows):
    # gcd of minors, with the three corner contributions divided out.
    m = gcd(*(abs(x[0]*y[2]-y[0]*x[2]) for x, y in combinations(rows, 2)))
    corners = prod(gcd(*column) for column in zip(*rows))
    assert m and m % corners == 0
    E = m//corners
    L = lcm(*(data(x)[0] for x in rows))
    assert (L*E) % lcm(L, rad(m)) == 0
    # Compute the local contact again in an affine chart. Choose a
    # coordinate unit in every row, then a parameter vanishing at the mark.
    for p, v in factors(m):
        den = next(i for i in range(3) if all(x[i] % p for x in rows))
        num = next((i for i in range(3) if all(x[i] % p == 0 for x in rows)),
                   (den+1) % 3)
        assert num != den
        t = [x[num]*pow(x[den], -1, p**(v+1)) % p**(v+1) for x in rows]
        scale = gcd(p**v, *t)
        assert all(ti % scale == 0 for ti in t)
        contact = gcd(p**(v+1), *((ti-t[0])//scale for ti in t[1:]))
        assert contact == gcd(E, p**(v+1))
    return corners > 1, gcd(E, L) > 1, L % rad(E) != 0


def mapped(row, n):
    a, b, c = row
    A, C = (n+1)**(n+1)*a**n*b, n**n*c**(n+1)
    ell = abs(a-n*b)
    assert ell and 0 < A < C and (C-A) % ell**2 == 0
    T = (C-A)//ell
    g = gcd(A, C)
    assert (n*(n+1))**(n+1) % g == 0
    return (A//g, (C-A)//g, C//g), ell, T, rad(T)


def residual(x, y):
    delta = abs(x[0]*y[2] - y[0]*x[2])
    G = prod(gcd(a, b) for a, b in zip(x, y))
    assert delta and delta % G == 0
    return delta//G


def check_vertices(cap=48):
    # Use the valuation-one factors of each reduced row to group least entries.
    bins = {}
    count = forced = extra = 0
    for row in triples(cap):
        d = tuple(prod(p for p, e in factors(q) if e == 1) for q in row)
        for k in range(3):
            bins.setdefault((k, row[k]*prod(d)**2, d), []).append(row)
    for (k, target, d), rows in bins.items():
        i, j = (k+1)%3, (k+2)%3
        F = d[i]*d[j]
        for x, y in combinations(rows, 2):
            count += 1
            L, J = data(x)
            R, K = data(y)
            gap = abs(x[i]-y[i])
            assert gap == abs(x[j]-y[j]) and gap % F == 0
            m = gap//F
            E = residual(x, y)
            assert m % E == 0
            h = m//E
            assert F*h == gcd(x[i], y[i])*gcd(x[j], y[j])
            assert rad(target) == F*rad(x[k])
            assert gcd(L, R) % (rad(target)*rad(h)) == 0
            assert h <= rad(h)**3 * J*K
            forced += F > 1
            extra += h > 1
    assert min(count, forced, extra) > 0
    print("vertex pairs, nontrivial forced divisor, extra gcd:", count, forced, extra)


def check_maps(cap=20):
    maps = range(2, 8)
    points = {x: [mapped(x, n) for n in maps] for x in triples(cap) if x[0] <= x[1]}
    count = colored = repeated = 0
    absorbed = essential = fresh_power = 0
    for x, y in combinations(points, 2):
        divisors, common = [], []
        E = residual(x, y)
        old = data(x)[0]*data(y)[0]
        fresh = prod(p for p, _ in factors(E) if old % p)
        fresh_power += any(old % p and v > 1 for p, v in factors(E))
        delta = abs(x[0]*y[1]-y[0]*x[1])
        for n, (p, e, T, R), (q, f, U, S) in zip(maps, points[x], points[y]):
            count += 1
            g, d = gcd(p[1], q[1]), gcd(e, f)
            assert T*U*d % (g*lcm(R, S)) == 0 and delta % d == 0
            repeated += g*lcm(R, S) > T*U
            # E can disappear at new middle-letter roots. Isolate that loss.
            En = residual(p, q)
            h = gcd(delta, g)
            common.append(h)
            loss = E//gcd(E, En)
            C = (n**n*(n+1)**(n+1))**2
            assert (C*h) % loss == 0
            assert (C*h) % d == 0
            common_part = gcd(E, En)
            assert E//fresh <= loss * (common_part//gcd(fresh, common_part))
            absorbed += loss > 1
            essential += C % loss != 0
            for j, dj in zip(maps, divisors):
                assert (n-j) % gcd(d, dj) == 0
            divisors.append(d)
            assert (x[0]*y[2]-y[0]*x[2])*(p[0]*q[2]-q[0]*p[2]) > 0
            s, t = p[0]*q[1], q[0]*p[1]
            r, w = p[2]*q[1], q[2]*p[1]
            assert abs(s-t) == abs(r-w)
            s, t = s//gcd(s, t), t//gcd(s, t)
            r, w = r//gcd(r, w), w//gcd(r, w)
            if all(gcd(pi, qj) == 1 for i, pi in enumerate(p) for j, qj in enumerate(q) if i != j):
                colored += 1
                chain = (-t*w, (t-s)*w, s*(w-r), s*r)
                assert gcd(*chain) == gcd(s, w) == 1
                assert max(map(abs, chain)) == max(s, t)*max(r, w)
        assert delta*prod(gcd(a, b) for a, b in combinations(divisors, 2)) % prod(divisors) == 0
        assert (delta**2*prod(gcd(*a) for a in combinations(common, 3))) % prod(common) == 0
    assert repeated and colored and absorbed and essential and fresh_power
    print("fresh powers in original pairs, losses, losses beyond constants:",
          fresh_power, absorbed, essential)
    print("map comparisons, double-root cost needed, role-compatible:", count, repeated, colored)


if __name__ == "__main__":
    assert __debug__
    pairs = [check_pair(x, y) for x, y in combinations(triples(48), 2)]
    assert check_pair((32, 1, 33), (32, 3, 35))
    print("pairs, G > rad(G)^3:", len(pairs), sum(pairs))
    for k in (2, 3, 4):
        cases = [check_cluster(rows) for rows in combinations(triples(10), k)]
        totals = tuple(sum(col) for col in zip(*cases))
        assert all(totals)
        print("dimension, subsets, corners, overlap, new primes:", k, len(cases), totals)
    check_maps()
    check_vertices()
