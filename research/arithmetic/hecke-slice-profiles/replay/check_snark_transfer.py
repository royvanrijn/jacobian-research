"""Exact local tables for transferring six matchings on Petersen necklaces.

Run under Python 3.10+ without -O. No third-party packages or arithmetic data.
"""
from collections import Counter, defaultdict
from itertools import product

PAIRS = [a for a in range(64) if a.bit_count() == 2]
P = ([(i, (i+1) % 5) for i in range(5)] + [(i, 5+i) for i in range(5)]
     + [(5+i, 5+(i+2) % 5) for i in range(5)])
POLES = {"X": ([e for e in P if min(e) >= 2], (4, 5, 2, 6))}
for name, j in [("Y", 2), ("Z", 8)]:
    POLES[name] = ([e for e in P if e not in (P[0], P[j])], P[0] + P[j])


def check_cuts(edges, ports):
    vertices = set(sum(edges, ()))
    for bits in range(1, 1 << len(vertices)):
        side = {v for i, v in enumerate(sorted(vertices)) if bits >> i & 1}
        cut = sum((v in side) != (w in side) for v, w in edges)
        assert cut >= 2 or side == vertices
        assert cut + len(side.intersection(ports)) >= (4 if len(side) >= 2 else 3)


def covers(edges, ports, left, right):
    """Labels in edge order followed by the four dangling edges."""
    ends = edges + [(v,) for v in ports]
    used = {v: 0 for v in set(sum(edges, ()))}
    labels = [0]*len(ends)
    used[ports[0]] = labels[-4] = left
    used[ports[1]] = labels[-3] = right

    def fill(todo):
        if not todo:
            assert set(used.values()) == {63}
            assert left ^ right == labels[-2] ^ labels[-1]
            yield tuple(labels)
            return
        i = max(todo, key=lambda e: max(used[v].bit_count() for v in ends[e]))
        for a in PAIRS:
            if all(not used[v] & a for v in ends[i]):
                for v in ends[i]:
                    used[v] ^= a
                labels[i] = a
                yield from fill(todo - {i})
                for v in ends[i]:
                    used[v] ^= a

    yield from fill(set(range(len(ends))) - {len(edges), len(edges)+1})


def signature(edges, ports, labels, c, parity):
    """For I=012, use the fibre 111 for odd c and 001 for c=011."""
    def bit(pair):
        word = 7 ^ (pair & 7)
        if (word & c).bit_count() % 2:
            return int(word == (1 if c == 3 else 7))
        return None

    # Quotient the boundary space by the free internal edge boundaries.
    basis = {}

    def reduce_vector(v):
        while v and v.bit_length() in basis:
            v ^= basis[v.bit_length()]
        return v

    boundary = 0
    for (u, v), label in zip(edges, labels):
        column = (1 << u) ^ (1 << v)
        b = bit(label)
        if b is None:
            pivot = reduce_vector(column)
            if pivot:
                basis[pivot.bit_length()] = pivot
        elif b:
            boundary ^= column
    allowed = []
    for s, t in product(range(2), repeat=2):
        bits = [s, s ^ parity, t, t ^ parity]
        if all(bit(a) in (None, b) for a, b in zip(labels[-4:], bits)):
            if not reduce_vector(boundary ^ sum(b << i for b, i in zip(bits, ports))):
                allowed.append((s, t))
    return tuple(allowed)


def states(a):
    ones = (a & 7).bit_count()
    if ones == 1:
        return (1, 2, 3)  # allowed sets {0}, {1}, {0,1}
    return (1 << int(ones == 0),)


ST = [(a, mask) for a in PAIRS for mask in states(a)]
BLOCKS = [mask-1 if len(states(a)) == 3 else 3 for a, mask in ST]


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def quotient(A):
    rows = {}
    for i, row in zip(BLOCKS, A):
        totals = [sum(t for t, j in zip(row, BLOCKS) if j == b) for b in range(4)]
        assert rows.setdefault(i, totals) == totals
    return [rows[i] for i in range(4)]


def fits(t, u):
    return any(s == z for _, s in t for z, _ in u)


def switch(a):
    """Swap slots 2 and 3, representing a different unordered split."""
    return (a & ~12) | ((a & 4) << 1) | ((a & 8) >> 1)


def local(name, pole):
    check_cuts(*pole)
    totals = [sum(1 for _ in covers(*pole, 3, v)) for v in (3, 5, 12)]
    assert totals == {"X": [114, 12, 8], "Y": [48, 24, 56], "Z": [48, 24, 44]}[name]
    M = [[0]*len(ST) for _ in ST]
    B = [[0]*15 for _ in PAIRS]
    signatures = {c: Counter() for c in (1, 3, 7)}
    for ia, a in enumerate(PAIRS):
        odd = Counter()
        for lab in covers(*pole, a, a):
            b = lab[-1]
            B[ia][PAIRS.index(b)] += 1
            if name != "X":
                assert set(lab) == set(PAIRS)
            for c in (1, 3, 7):
                t, o = (signature(*pole, lab, c, j) for j in (0, 1))
                odd[c] += bool(o)
                if c != 7:
                    assert name == "X" or not t
                    alt = ()
                else:
                    assert t and (len(t) == 1 or name == "X")
                    alt = signature(*pole, tuple(map(switch, lab)), c, 0)
                    S, T = map(set, zip(*t))
                    assert len(t) == len(S)*len(T)
                    j = ST.index((b, sum(1 << x for x in T)))
                    for i, (l, mask) in enumerate(ST):
                        if a == l and any(mask >> x & 1 for x in S):
                            M[i][j] += 1
                signatures[c][a, b, t, o, alt] += 1
        assert sum(B[ia]) == totals[0]
        assert max(odd.values()) <= (36 if name == "X" else 32)
    assert [sum(col) for col in zip(*B)] == [totals[0]]*15
    assert name != "X" or min(map(min, B)) > 0
    assert quotient(M) == {
        "X": [[0, 8, 36, 32], [8, 18, 36, 44], [8, 26, 36, 44], [0, 18, 48, 48]],
        "Y": [[0, 8, 0, 8], [8, 8, 0, 16], [8, 16, 0, 24], [12, 24, 0, 12]],
        "Z": [[0, 0, 0, 16], [0, 32, 0, 0], [0, 32, 0, 16], [24, 0, 0, 24]],
    }[name]
    for j, col in enumerate(zip(*M)):
        if name == "X" or ST[j][1] != 3:
            assert any(n for n, (_, mask) in zip(col, ST) if mask != 3)
        else:
            assert not any(col)
    return B, M, signatures


def joint(name, first, second):
    blocked = []
    difference = 0
    for c in (1, 3, 7):
        lost = swapped = 0
        for (_, b, t, o, h), n in first[c].items():
            for (a, _, u, v, k), m in second[c].items():
                if a != b:
                    continue
                if not fits(t, u) and not fits(o, v):
                    lost += n*m
                if not fits(t, u) and not fits(o, [(x ^ 1, y) for x, y in v]):
                    swapped += n*m
                if c == 7 and fits(t, u) and not fits(h, k):
                    difference += n*m
        assert swapped == lost
        blocked.append(lost)
    assert blocked == {"X": [95856, 52824, 5472], "Y": [82080, 81408, 7776],
                       "Z": [82080, 81312, 7776]}[name]
    assert difference == (5344 if name == "X" else 6656)
    print("X"+name, "blocked for c=1,3,7", blocked, "split difference", difference)


def small_ring(name, expected_all, expected_split):
    """Check the closed 18-vertex graph without using local signatures.

    Count weight-zero covers. For parity-zero witnesses merge the two
    boundary contributions at each seam, then test global consistency.
    """
    e, p = POLES["X"]
    f, q = POLES[name]
    cols = [(1 << a) ^ (1 << b) for a, b in e]
    cols += [(1 << (a+10)) ^ (1 << (b+10)) for a, b in f]
    cols += [sum(1 << v for v in p[i:i+2]) ^ sum(1 << (v+10) for v in q[2-i:4-i])
             for i in (0, 2)]
    right = defaultdict(list)
    for a in PAIRS:
        for lab in covers(f, q, a, a):
            right[a, lab[-1]].append(lab[:-4])
    total = passes = 0
    for a in PAIRS:
        for x in covers(e, p, a, a):
            b = x[-1]
            for y in right[b, a]:
                total += 1
                equations = [0]*20
                labels = x[:-4]+y+(a, b)
                for j, (col, label) in enumerate(zip(cols, labels, strict=True), 1):
                    w = (label & 7).bit_count()
                    for i in range(len(equations)):
                        if col >> i & 1:
                            equations[i] ^= (1 << j) if w == 1 else int(w == 0)
                # Bit zero holds the constant on the right hand side.
                for j in range(len(cols), 0, -1):
                    pivot = next((r for r in equations if r >> j & 1), None)
                    if pivot is not None:
                        equations.remove(pivot)
                        equations = [min(r, r ^ pivot) for r in equations]
                passes += 1 not in equations
    assert (total, passes) == (expected_all, expected_split)
    print("X"+name, "closed weight zero", total, "one even split", passes)


# Internal edges in the order induced by P, then left and right ports.
BARRIER = [
    (34, 17, 24, 12, 40, 36, 33, 3, 18, 20, 6, 9, 5, 10),
    (20, 9, 18, 40, 33, 34, 48, 36, 20, 12, 9, 3, 18, 5, 10, 9, 6),
    (40, 18, 20, 5, 36, 33, 34, 10, 24, 17, 9, 6, 3, 12),
    (17, 6, 24, 36, 34, 40, 48, 33, 17, 5, 6, 10, 24, 3, 12, 6, 9),
]
TRIPLES = [a for a in range(64) if a.bit_count() == 3]


def project(labels, triple, direction):
    """Put the chosen slots of the triple first, so c becomes 1, 3 or 7."""
    indices = [j for mask in (direction, triple ^ direction)
               for j in range(6) if mask >> j & 1]
    return [sum((a >> j & 1) << i for i, j in enumerate(indices)) for a in labels]


def first_failure():
    X, Y = POLES["X"], POLES["Y"]

    def passes(x, y):
        for i in TRIPLES:
            if i & 1:
                for parity in (0, 1):
                    left = signature(*X, project(x, i, i), 7, parity)
                    right = signature(*Y, project(y, i, i), 7, parity)
                    if any((b, a) in right for a, b in left):
                        return True
        return False

    counts, continuations = [], {}
    for b in (3, 5, 12):
        n = 0
        for x in covers(*X, 3, b):
            if x[-2:] not in continuations:
                continuations[x[-2:]] = list(covers(*Y, *x[-2:]))
            for y in continuations[x[-2:]]:
                if y[-2:] == (3, b):
                    assert passes(x, y)
                    n += 1
        counts.append(n)
    assert counts == [288, 36, 80]
    assert sum(a*n for a, n in zip((15, 120, 90), counts)) == 15840

    # Check the four-piece labelling, and a two-piece return for odd r.
    edges, labels = [], []
    for j, (name, lab) in enumerate(zip("XYXY", BARRIER)):
        e, p = POLES[name]
        assert lab in covers(e, p, *lab[-4:-2])
        assert BARRIER[j-1][-2:] == lab[-4:-2]
        edges.extend((u+10*j, v+10*j) for u, v in e)
        labels.extend(lab[:-4])
        if j:
            edges.extend((u, v+10*j) for u, v in zip(prev, p[:2]))
            labels.extend(lab[-4:-2])
        prev = tuple(u+10*j for u in p[2:])
    assert any(y[-2:] == (6, 9) for y in covers(*Y, *BARRIER[0][-2:]))
    assert len(edges) == 52 and set(labels) == set(PAIRS)
    ports = X[1][:2] + prev
    tested = 0
    for triple in TRIPLES:
        for c in range(1, 64):
            if c & triple == c:
                # The four 111 placeholders give zero complement words.
                # This leaves all external witness bits completely free.
                projected = project(labels, triple, c) + [7]*4
                mask = (1 << c.bit_count())-1
                for parity in (0, 1):
                    assert not signature(edges, ports, projected, mask, parity)
                tested += 1
    assert tested == 140
    print("XY: 15840 pass. XYXY: 140 internal obstructions with free ends.")


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    first_failure()
    data = {n: local(n, p) for n, p in POLES.items()}
    B, M, S = data["X"]
    for name, (B2, M2, S2) in data.items():
        joint(name, S, S2)
        D = mul(M, M2)
        for j, col in enumerate(zip(*D)):
            if name == "X" or ST[j][1] != 3:
                assert min(col) > 0
        assert 100*max(map(sum, D)) <= 99*114*sum(B2[0])
        if name != "X":
            small_ring(name, tr(mul(B, B2)), tr(D))
            a, b, d = [[row[i] for i in (0, 1, 3)] for j, row in enumerate(quotient(D))
                       if j != 2]
            coeff = [-(a[0]+b[1]+d[2]), a[0]*b[1]+a[0]*d[2]+b[1]*d[2]
                     - a[1]*b[0]-a[2]*d[0]-b[2]*d[1],
                     -sum(a[i]*(b[i-2]*d[i-1]-b[i-1]*d[i-2]) for i in range(3))]
            assert coeff == ([-4592, 77056, 1916928] if name == "Y"
                             else [-4416, -632832, -15335424])
            print("X"+name, "cubic coefficients", coeff)


if __name__ == "__main__":
    main()
