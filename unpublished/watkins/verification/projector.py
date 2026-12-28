#!/usr/bin/env python3
"""Two opening examples and a dyadic twist pair, using only Python integers and the Farey triangulation.

Columns of T are images on absolute integral homology. Labels and expected
degrees are used for comparison after the calculation. No external input.
"""

from collections import Counter
from math import gcd


def require(ok, message):
    if not ok:
        raise ValueError(message)


def projective_line(N):
    """Cosets of Gamma_0(N) in PSL_2(Z), identified by bottom rows."""
    units = [u for u in range(N) if gcd(u, N) == 1]
    index, reps = {}, []
    for c in range(N):
        for d in range(N):
            if (c, d) in index or gcd(c, d, N) != 1:
                continue
            for u in units:
                index[c * u % N, d * u % N] = len(reps)
            reps.append((c, d))
    return reps, index


def orbits(perm):
    require(sorted(perm) == list(range(len(perm))), "permutation")
    index, cycles = {}, []
    for i in range(len(perm)):
        if i not in index:
            cycle = []
            j = i
            while j not in index:
                index[j] = len(cycles)
                cycle.append(j)
                j = perm[j]
            cycles.append(cycle)
    return index, cycles


def spanning_tree(size, edges):
    """Parent pointers and a root-first ordering of tree edges."""
    graph = [[] for _ in range(size)]
    for e, a, b in edges:
        graph[a].append((b, e))
        graph[b].append((a, e))
    order, parent = [0], {0: None}
    for v in order:
        for w, e in graph[v]:
            if w not in parent:
                parent[w] = v, e
                order.append(w)
    require(len(order) == size, "disconnected graph")
    return parent, [(v, parent[v][1]) for v in order[1:]]


def lift(N, c, d):
    """Lift a projective row to a determinant-one matrix [a b; c d]."""
    while gcd(c, d) != 1:
        d += N
    if not c:
        return 1, 0, 0, 1
    a = pow(d, -1, c)
    b = (a * d - 1) // c
    require(a * d - b * c == 1, "lift")
    return a, b, c, d


def convergents(a, b):
    """The Farey path from infinity to a/b, including negative endpoints."""
    yield 1, 0
    p, q, r, s = 0, 1, 1, 0
    while b:
        k, rem = divmod(a, b)
        p, q, r, s = r, s, p + k * r, q + k * s
        yield r, s
        a, b = b, rem


def hecke(N, prime):
    reps, index = projective_line(N)
    reverse = [index[d, -c % N] for c, d in reps]
    rotation = [index[d, (-c - d) % N] for c, d in reps]
    translation = [index[c, (c + d) % N] for c, d in reps]
    edge, pairs = orbits(reverse)
    face, faces = orbits(rotation)
    cusp, cusps = orbits(translation)
    require(N % prime and all(len(p) == 2 for p in pairs), "elliptic edge or bad prime")
    require(all(len(p) == 3 for p in faces), "elliptic face")
    signs = [1 if i == pairs[edge[i]][0] else -1 for i in range(len(reps))]
    # A directed edge runs from g(0) to g(infinity).
    ends = [(cusp[j], cusp[i]) for i, j in pairs]
    parent, tree = spanning_tree(len(cusps), [(e, *z) for e, z in enumerate(ends)])
    primal = {e for _, e in tree}
    dual_parent, cotree = spanning_tree(
        len(faces),
        [(e, face[i], face[j]) for e, (i, j) in enumerate(pairs) if e not in primal],
    )
    dual = {e for _, e in cotree}
    free = sorted(set(range(len(pairs))) - primal - dual)
    relations = []
    for triangle in faces:
        boundary = Counter()
        for i in triangle:
            boundary[edge[i]] += signs[i]
        relations.append(boundary)

    def coordinates(chain):
        boundary = Counter()
        for e, n in chain.items():
            a, b = ends[e]
            boundary[b] += n
            boundary[a] -= n
        require(not any(boundary.values()), "open cycle")
        potential = {0: 0}
        for f, e in cotree:
            row = relations[f]
            require(abs(row[e]) == 1, "nonunit elimination")
            potential[f] = potential[dual_parent[f][0]] + chain[e] * row[e]
        for f, n in potential.items():
            for j, a in relations[f].items():
                chain[j] -= n * a
        require(all(chain[e] == 0 for e in dual), "dual tree elimination")
        return [chain[e] for e in free]

    def cycle(e):
        z = Counter({e: 1})
        for v, sign in zip(ends[e], (1, -1), strict=True):
            while parent[v] is not None:
                w, j = parent[v]
                z[j] += sign if ends[j] == (w, v) else -sign
                v = w
        return z

    def path(a, b):
        z = Counter()
        it = convergents(a, b)
        p, q = next(it)
        for r, s in it:
            det = r * q - p * s
            require(abs(det) == 1, "non-Farey step")
            i = index[det * s % N, q % N]
            z[edge[i]] += signs[i]
            p, q = r, s
        require(b * p == a * q, "incorrect endpoint")
        return z

    images = []
    for i, _ in pairs:
        a, b, c, d = lift(N, *reps[i])
        z = path(prime * a, c)
        z.subtract(path(prime * b, d))
        for t in range(prime):
            z.update(path(a + t * c, prime * c))
            z.subtract(path(b + t * d, prime * d))
        images.append(z)

    def operator(z):
        out = Counter()
        for e, m in z.items():
            for j, n in images[e].items():
                out[j] += m * n
        return coordinates(out)

    for rel in relations:
        require(not any(operator(rel)), "Hecke image of a face")
    columns = []
    for i, e in enumerate(free):
        z = cycle(e)
        require(coordinates(z.copy()) == [int(j == i) for j in range(len(free))], "cycle basis")
        columns.append(operator(z))
    return list(zip(*columns, strict=True))


def product(A, B):
    columns = list(zip(*B, strict=True))
    return [[sum(a * b for a, b in zip(row, col, strict=True)) for col in columns] for row in A]


def evaluate(T, coeffs, value):
    n = len(T)
    B = [[0] * n for _ in range(n)]
    D = 0
    for a in coeffs:
        D = value * D + a
        B = product(T, B)
        for i in range(n):
            B[i][i] += a
    return B, D


def projector(N, ap, polynomials):
    operators = {p: hecke(N, p) for p in polynomials}
    n = len(operators[3])
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    D = 1
    for p, T in operators.items():
        factor, scale = evaluate(T, polynomials[p], ap[p])
        require(product(T, factor) == [[ap[p] * v for v in row] for row in factor], "eigenspace")
        require(product(factor, factor) == [[scale * v for v in row] for row in factor], "factor")
        if N == 176 and p == 3:
            require(sum(factor[i][i] for i in range(n)) == 8 * scale, "T_3 multiplicity")
        require(product(B, factor) == product(factor, B), "commuting factors")
        B = product(B, factor)
        D *= scale
    require(D and sum(B[i][i] for i in range(n)) == 2 * D, "projector trace")
    for p, T in operators.items():
        require(product(T, B) == [[ap[p] * v for v in row] for row in B], "projector image")
    require(product(B, B) == [[D * v for v in row] for row in B], "idempotent")
    content = gcd(*(a for row in B for a in row))
    return n, D, content, abs(D) // gcd(D, content)


def trace(a, p):
    a1, a2, a3, a4, a6 = a
    return p - sum(
        (y * y + a1 * x * y + a3 * y - x**3 - a2 * x * x - a4 * x - a6) % p == 0
        for x in range(p)
        for y in range(p)
    )


def examples():
    # Coefficients of h(X) in descending order. They are only used as
    # candidates. The three matrix identities verify the projectors.
    for N, a, expected_ap, polys, expected in [
        (
            142,
            [1, -1, 1, -12, 15],
            (-3, -4),
            {3: [1, -3, -14, 46, 39, -169, 1, 153, -27, -27, 0]},
            36,
        ),
        (92, [0, 0, 0, -1, 1], (-3, -2), {3: [1, -1, -5, 5, 0]}, 6),
        (
            176,
            [0, 1, 0, -5, -13],
            (1, 1),
            {3: [1, 1, -18, -18, 97, 97, -144, -144], 5: [1, 0, -11, -6]},
            8,
        ),
        (11, [0, -1, 1, 0, 0], (-1, 1), {3: [1]}, 1),
    ]:
        ap = {p: trace(a, p) for p in (3, 5)}
        require((ap[3], ap[5]) == expected_ap, "point counts")
        dimension, D, content, degree = projector(N, ap, polys)
        print(
            N, ap, "homology rank", dimension, "D", D, "content", content, "optimal degree", degree
        )
        require(degree == expected, N)


if __name__ == "__main__":
    examples()
