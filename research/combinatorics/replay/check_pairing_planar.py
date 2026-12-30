"""Exact planar rim identities and a six-ring transfer divisible by 15. Python 3.12."""

from collections import Counter
from itertools import combinations, product


def words(n, limit):
    """Proper cyclic words with names in order of first appearance."""
    def extend(w):
        if len(w) == n:
            if w[-1]:
                yield w
            return
        for c in range(min(limit, max(w)+2)):
            if c != w[-1]:
                yield from extend(w+(c,))
    yield from extend((0,))


def wheel_lists():
    """Each incident pair of lists has a common colour."""
    pairs = list(combinations(range(4), 2))
    hist = Counter()
    for lists in product(pairs, repeat=5):
        if any(set(lists[i]).isdisjoint(lists[i-1]) for i in range(5)):
            continue
        choices = sum(len(set(w)) == 3 and all(w[i] != w[i-1] for i in range(5))
                      for w in product(*lists))
        hist[choices] += 1
    assert hist == {0: 366, 2: 1680, 4: 600, 6: 480}
    return hist


def six_table():
    table = Counter()
    for part in words(6, 6):
        if any(part[i] == part[k] and part[j] == part[l] and part[i] != part[j]
               for i, j, k, l in combinations(range(6), 4)):
            continue
        N = S = T = P = Q = R = B = 0
        for w in words(6, 4):
            if any(part[i] == part[j] and w[i] != w[j] for i, j in combinations(range(6), 2)):
                continue
            sizes = sorted(Counter(w).values())
            weight = 1 if len(sizes) == 2 else 2
            N += weight
            S += weight*sizes.count(1)
            T += weight*(4-len(sizes))
            if len(sizes) == 2:
                B += weight
            elif sizes == [1, 2, 3]:
                P += weight
            elif sizes == [2, 2, 2]:
                if w[:3] == w[3:]:
                    R += weight
                else:
                    Q += weight
        assert T == P+Q+R+2*B
        assert 21*N-10*S == 8*P+28*Q+18*R+21*B
        table[N, S, T, P, Q, R, B] += 1
    assert table == {(61, 96, 22, 12, 6, 2, 1): 1, (21, 30, 12, 8, 2, 0, 1): 6,
                     (12, 16, 4, 0, 2, 2, 0): 3, (9, 8, 8, 4, 2, 0, 1): 3,
                     (9, 12, 8, 6, 0, 0, 1): 2}
    return table


def rim_kernel():
    """Impose zero extension on words with at most three colours."""
    from fractions import Fraction

    groups = {
        "a": "010203 010213 012023 012302",
        "b": "012031 012131 012132 012313",
        "y0": "010123 012303", "y1": "012123 012301", "y2": "010231 012323",
        "x0": "012312 012321", "x1": "010232 012032", "x2": "012013 012103"
    }
    # Coefficients in a, b, y0, y1.
    a, b, c, d = (tuple(int(i == j) for j in range(4)) for i in range(4))
    spec = {"a": a, "b": b, "y0": c, "y1": d, "y2": (1, 1, -1, -1)}
    for i in range(3):
        spec[f"x{i}"] = tuple(x+y-z for x, y, z in zip(a, b, spec[f"y{i}"]))
    expected = {w: spec[key] for key, names in groups.items() for w in names.split()}
    for n in (5, 6):
        parts = [p for p in words(n, n) if not any(
            p[i] == p[k] and p[j] == p[l] and p[i] != p[j]
            for i, j, k, l in combinations(range(n), 4))]
        rows = {"".join(map(str, w)): [Fraction(all(p[i] != p[j] or w[i] == w[j]
                                                  for i, j in combinations(range(n), 2)))
                                       for p in parts] for w in words(n, 4)}
        pivots = {}

        def reduce_row(row):
            u = row.copy()
            for j, v in pivots.items():
                u = [x-u[j]*y for x, y in zip(u, v)]
            return u

        for w, row in rows.items():
            if "3" not in w:
                u = reduce_row(row)
                if any(u):
                    j = next(i for i, x in enumerate(u) if x)
                    pivots[j] = [x/u[j] for x in u]
        assert (len(rows), len(parts), len(pivots)) == ((10, 6, 5) if n == 5 else (31, 15, 11))
        live = {w: reduce_row(row) for w, row in rows.items() if "3" in w}
        if n == 5:
            assert len(set(map(tuple, live.values()))) == 1
            continue
        assert live.keys() == expected.keys()
        basis = [live[groups[name].split()[0]] for name in ("a", "b", "y0", "y1")]
        for w, row in live.items():
            assert multiply([expected[w]], basis) == [row]
        for i in range(6):
            wts = [expected[w] for w in live if w.count(w[i]) == 1]
            assert list(map(sum, zip(*wts))) == [
                3*(x+y) for x, y in zip(spec[f"x{i % 3}"], a if i % 2 else b)]


# Each letter goes from an inner hexagon to an outer hexagon.
WORD = "CSDABCDAAAAD"
LETTERS = {"A": (1, 1), "B": (2, 0), "C": (3, 0), "D": (3, 1)}
BASIS = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0],
         [0, 0, 0, 1, 0], [0, 0, 0, 0, 1], [0, -1, 0, 1, 1],
         [1, -2, 2, 0, 0], [-1, 0, -3, 2, 3], [0, -2, -1, 2, 2]]


def canonical(w):
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in w)


def states(n):
    reps, idx = [], {}
    for w in words(n, 4):
        if w in idx:
            continue
        for i in range(0, n, n//6):
            idx[canonical(w[i:]+w[:i])] = len(reps)
        reps.append(w)
    return reps, idx


def strip(outer, inner, forbidden):
    """For each fixed outer word count all labelled compatible inner words."""
    def row(x):
        avoid = forbidden(x)

        def extend(w):
            i = len(w)
            if i == len(avoid):
                if w[-1] != w[0]:
                    yield inner[canonical(w)]
                return
            for y in range(4):
                if (not i or w[-1] != y) and y not in avoid[i]:
                    yield from extend(w+(y,))
        return Counter(extend(()))
    return [row(w) for w in outer]


def apply(matrix, columns):
    return [[sum(v*columns[j][i] for j, v in row.items()) for i in range(len(columns[0]))]
            for row in matrix]


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in zip(*b)]
            for row in a]


def matrices():
    six, si = states(6)
    big, bi = states(12)
    assert (len(six), len(big)) == (9, 3754)
    assert ["".join(map(str, w)) for w in six] == [
        "010101", "010102", "010123", "010203", "010212", "010213", "010232", "012012", "012013"]
    wheel = [[4-len(set(w))] for w in six]
    assert wheel == multiply(BASIS, wheel[:5])

    def equal(x):
        return [(x[i-1], x[i]) for i in range(len(x))]

    s = strip(six, si, equal)
    middle = strip(big, bi, equal)
    outside = strip(six, bi, lambda x: [u for i in range(6)
                                       for u in [(x[i],), (x[i], x[(i+1) % 6])]])
    tables = {"S": apply(s, BASIS)}
    for shift in range(2):
        def near(y):
            return [tuple(y[(2*i+shift+d) % 12] for d in (-1, 0, 1)) for i in range(6)]
        a = apply(strip(big, si, near), BASIS)
        for length in range(1, 4):
            for name, spec in LETTERS.items():
                if spec == (length, shift):
                    tables[name] = apply(outside, a)
            if length < 3:
                a = apply(middle, a)
    for m in tables.values():
        assert multiply(BASIS, m[:5]) == m
    result = BASIS[:5]
    for name in WORD:
        result = multiply(tables[name][:5], result)
    assert all(x % 15 == 0 for row in result for x in row)
    assert any(x % 225 for row in result for x in row)
    return result


def tube(word):
    """Build the capped sequence from inside to outside, using unoriented triangles."""
    faces = []
    order = 1
    ring = list(range(1, 7))
    order += 6

    def pole(v):
        faces.extend((v, ring[i-1], a) for i, a in enumerate(ring))

    def band(x, y, shift=None):
        # x is the outer ring in an equal band, the shorter in an unequal one.
        for i, a in enumerate(x):
            b = x[i-1]
            if shift is None:
                faces.extend([(a, b, y[i]), (a, y[i], y[(i+1) % len(y)])])
            else:
                u, v, w = (y[(2*i+shift+d) % 12] for d in (-1, 0, 1))
                faces.extend([(a, b, u), (a, u, v), (a, v, w)])

    pole(0)
    for c in word:
        if c != "S":
            length, shift = LETTERS[c]
            for j in range(length):
                nxt = list(range(order, order+12))
                order += 12
                if j == 0:
                    band(ring, nxt, shift)
                else:
                    band(nxt, ring)
                ring = nxt
        nxt = list(range(order, order+6))
        order += 6
        band(nxt, ring, None if c == "S" else 0)
        ring = nxt
    pole(order)
    return order+1, {tuple(sorted(f)) for f in faces}


def short_cycles(word):
    n, faces = tube(word)
    multiplicities = Counter(e for f in faces for e in combinations(f, 2))
    assert len(faces) == 2*n-4 and set(multiplicities.values()) == {2}
    adj = [set() for _ in range(n)]
    for a, b in multiplicities:
        adj[a].add(b)
        adj[b].add(a)
    assert min(map(len, adj)) >= 5

    def walk(path):
        start = path[0]
        if len(path) >= 3 and start in adj[path[-1]]:
            if path[1] > path[-1]:
                return
            if len(path) == 3:
                assert tuple(sorted(path)) in faces
            else:
                assert len(path) == 5 and any(adj[v] == set(path) for v in adj[start])
            tally[len(path)] += 1
            return
        if len(path) == 5:
            return
        for v in adj[path[-1]]:
            if v > start and v not in path and adj[v].isdisjoint(path[1:-1]):
                walk(path+[v])
    tally = Counter()
    for i in range(n):
        walk([i])
    assert tally[3] == len(faces)
    return n, tally


def vertex_counts(n, faces):
    """Count directly in the symplectic space of dimension four."""
    order = list(faces[0])
    while len(order) < n:
        order.append(max(sorted(set(range(n))-set(order)), key=lambda v:
                         sum(v in f and set(f)-{v} <= set(order) for f in faces)))
    tests = [[] for _ in order]
    for f in faces:
        i, j, k = sorted(map(order.index, f))
        tests[k].append((i, j))
    # For each possible value of a label, record all linear functionals
    # taking value 1 on it. Use both constants when looking for singletons.
    ones = [sum(1 << a for a in range(16) if (a & z).bit_count() % 2) for z in range(16)]
    neighbours = [{y for f in faces if x in f for y in f if x != y} for x in range(n)]
    t = total = 0
    counts = Counter()
    x = [0, 1, 2]+[0]*(n-3)

    def visit(k, d):
        nonlocal t, total
        if k == n:
            if d == 2:
                t += 1
            if d != 4:
                return
            total += 1
            # A singleton cut has a representative in the row space exactly
            # when all other labels lie on a common affine hyperplane missing it.
            alone = []
            for i, z in enumerate(x):
                cand = 65535
                for j, y in enumerate(x):
                    if i != j:
                        cand &= ones[z ^ y]
                        if not cand:
                            break
                if cand:
                    alone.append(order[i])
            alone.sort()
            counts.update(alone)
            counts.update(combinations(alone, 2))
            return
        for z in range({2: 8, 3: 12, 4: 16}[d]):
            w = ((z & 5) << 1) | ((z & 10) >> 1)
            for i, j in tests[k]:
                a, b = x[i], x[j]
                u = ((a & 5) << 1) | ((a & 10) >> 1)
                if not ((u ^ w) & (b ^ z)).bit_count() % 2:
                    break
            else:
                x[k] = z
                visit(k+1, d+int(z >= 1 << d))
    visit(3, 2)

    def deletion(v):
        # Restricted growth words count orbits under the full palette group.
        colour = {}
        vertices = [a for a in order if a != v]
        record = Counter()

        def extend(i, size):
            if i == n-1:
                record[v] += 1
                rim = [colour[u] for u in neighbours[v]]
                for u in neighbours[v]:
                    if rim.count(colour[u]) == 1:
                        record[u] += 1
                return
            a = vertices[i]
            used = {colour[b] for b in neighbours[a] if b in colour}
            for c in range(min(4, size+1)):
                if c not in used:
                    colour[a] = c
                    extend(i+1, max(size, c+1))
                    del colour[a]
        extend(0, 0)
        return record

    six = Counter()
    for v in range(n):
        d = len(neighbours[v])
        data = deletion(v)
        m = n-1-d
        assert t+counts[v] == data[v] << m
        assert (counts[v]-(2**(n-4)-1)*t) % 5 == 0
        for u in range(n):
            if v != u and any(u not in f and v not in f for f in faces):
                assert counts[tuple(sorted((v, u)))] == (data[u] if u in neighbours[v] else t)
        s = sum(data[u] for u in neighbours[v])
        if d in (5, 6):
            assert t == -counts[v] % (1 << (n-7))
        if d == 5:
            assert 3*data[v]-s == 2*t
        if d == 6:
            gap = 21*counts[v]-10*(s << m)
            assert (8*2**m-21)*t <= gap <= (28*2**m-21)*t
            six[counts[v], s, gap] += 1
    return t, total, dict(six)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("wheel lists", wheel_lists())
    rim_kernel()
    print(six_table())
    first = [x % 225 for x in matrices()[0]]
    print("first transfer row modulo 225", first)
    assert first == [0, 180, 90, 45, 45]
    for word, expected in [("SSSSS", (38, {3: 72, 5: 12})),
                           (WORD*2+"S", (686, {3: 1368, 5: 270}))]:
        result = short_cycles(word)
        print(result)
        assert result == expected
    from check_pairing_colours import ico
    from check_pairing_loops import sphere14
    for n, faces in [(12, ico()), (14, sphere14())]:
        result = vertex_counts(n, faces)
        print(n, result)
        assert result == {12: (10, 89550, {}), 14: (20, 1725052, {(6380, 84, 26460): 2})}[n]
