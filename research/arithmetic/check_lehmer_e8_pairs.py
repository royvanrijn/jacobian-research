"""Exact controls for LEHMER_E8_PAIRS.md. CPython, standard library only."""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt


def require(condition):
    if not condition:
        raise ArithmeticError("failed E8 pair check")


def vectors(d, n, parity):
    if d == 0:
        if n == 0:
            yield ()
        return
    m = isqrt(n)
    for i in range(-m + (m - parity) % 2, m + 1, 2):
        for v in vectors(d - 1, n - i*i, parity):
            yield (i,) + v


def shell(p):
    # Store twice each vector, so all arithmetic stays integral.
    return [x for t in (0, 1) for x in vectors(8, 8*p, t) if sum(x) % 4 == 0]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sixth(a, b):
    # Real and imaginary parts of (a + i b)^6.
    c, d = a**3 - 3*a*b*b, 3*a*a*b - b**3
    return c*c - d*d, 2*c*d


def roots():
    R = shell(1)
    require(len(R) == 240)
    coeff = [0, 0]
    for x in R:
        a, b = sixth(x[0], x[4])
        counts = Counter()
        for y in R:
            t = dot(x, y)
            counts[t] += 1
            if t == 0:
                u, v = sixth(y[0], y[4])
                coeff[0] += a*u - b*v
                coeff[1] += a*v + b*u
        require(counts == {-8: 1, -4: 56, 0: 126, 4: 56, 8: 1})
    require(coeff == [737280, 0])
    print("twelfth frequency control", *coeff)


def coordinates(x):
    # p = 3. Scale both Witt coordinates by 2 using the doubled vector.
    a = x[:4]
    i, j, k, l = x[4:]
    b = i+j, i-j, k+l, k-l
    return tuple((s+t) % 3 for s, t in zip(a, b)), tuple((s-t) % 3 for s, t in zip(a, b))


def weight(x):
    s = dot(x[:4], x[:4]) // 4 - 3
    return (7*s**3 - 27*s) // 2


def block(X):
    require(len(X) == 240)
    # Use one of each antipodal pair and multiply the ordered sum by four.
    Y = [x for x in X if next(i for i in x if i) > 0]
    require(len(Y) == 120)
    f = [weight(x) for x in Y]
    require(sum(f) == 0)
    # For doubled vectors at p = 3, 1_perp = 1 - dot^2/144 + 3*1_parallel.
    M = [sum(w*x[i]*x[j] for x, w in zip(Y, f)) for i in range(8) for j in range(8)]
    n = 432*dot(f, f) - dot(M, M)
    require(n % 36 == 0)
    value = n // 36
    check = sum(8*f[i]*f[j] for i, x in enumerate(Y)
                for j, y in enumerate(Y[:i]) if dot(x, y) == 0)
    require(value == check)
    return value


def adapted_counts(X):
    # Split each D4 over F_3 via u = x + H y, v = x - H y, H as in P2.
    def project(x):
        i, j, k, l = x
        return (i+k+l, j+k-l), (i-k-l, j-k+l)

    pure = split = mixed = 0
    grid = defaultdict(list)
    for x in X:
        u, v = project(x[:4])
        w, z = project(x[4:])
        grid[tuple(i % 3 for i in u+w), tuple(i % 3 for i in v+z)].append(x)
    zero = (0,)*4
    us = list(product(range(3), repeat=4))

    def measure(block, product_plane):
        require(len(block) == 240)
        norms = Counter(dot(x[:4], x[:4]) for x in block)
        if product_plane:
            require(norms == {24: 24, 0: 24, 12: 192})
        else:
            require(norms[24] == norms[0] == 0)
        return norms[24]+norms[0], int(product_plane), norms[24]*norms[0]

    for a, b, c, d in us:
        members = []
        for u in us:
            i, j, k, l = u
            v = ((a*j + c*k - d*l) % 3, (-a*i + d*k + c*l) % 3,
                 (-c*i - d*j + b*l) % 3, (d*i - c*j - b*k) % 3)
            members.extend(grid[u, v])
        n, s, m = measure(members, c == d == 0)
        pure += n
        split += s
        mixed += m
    n, s, m = measure([x for v in us for x in grid[zero, v]], True)
    require((pure+3*n, split+3*s, mixed+3*m) == (576, 12, 6912))
    print("adapted mixed count before division", mixed+3*m)


def graphs():
    X = shell(3)
    require(len(set(X)) == len(X) == 6720)
    adapted_counts(X)
    grid = defaultdict(list)
    for x in X:
        u, v = coordinates(x)
        require(dot(u, v) % 3 == 0 and any(u + v))
        grid[u, v].append(x)
    zero = (0,)*4
    us = list(product(range(3), repeat=4))
    vertical = [x for v in us for x in grid[zero, v]]
    vert = block(vertical)
    totals = {}
    for e, h in product(range(3), repeat=2):
        total = 3*vert
        seen = Counter({x: 3 for x in vertical})
        for a, b, c, d in us:
            # Off-diagonal matrix [[c+e, h-d], [d, c]].
            members = []
            for u in us:
                i, j, k, l = u
                v = ((a*j + (c+e)*k + (h-d)*l) % 3, (-a*i + d*k + c*l) % 3,
                     (-(c+e)*i - d*j + b*l) % 3, ((d-h)*i - c*j - b*k) % 3)
                members.extend(grid[u, v])
            total += block(members)
            seen.update(members)
        require(all(seen[x] == 3 for x in X))
        totals[e, h] = total
    print("ordered orthogonal sextic sums", totals)
    expected = (-36578304, -26417664, -25401600)
    for (e, h), total in totals.items():
        require(total == expected[bool(e) + bool(h)])


if __name__ == "__main__":
    roots()
    graphs()
