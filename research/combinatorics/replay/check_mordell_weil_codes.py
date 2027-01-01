"""Division and saturation from the incidence entries in MORDELL_WEIL_CODES.md.

Rows of the input u are indexed by labels starting at bit zero. Columns
are the odd masks in increasing order. The examples below are formal row
data, not assertions about which tables occur for elliptic curves.
"""
from collections import Counter
from itertools import combinations, product


def supports(m):
    return [t for t in range(1 << m) if t.bit_count() & 1]


def rows(u):
    ts = supports(len(u))
    if not u or any(len(row) != len(ts) for row in u):
        raise ValueError("wrong number of rows or columns")
    for i, row in enumerate(u):
        if any((v % 2 != 1 if t >> i & 1 else v != 0)
               for t, v in zip(ts, row)):
            raise ValueError("expected odd entries on incidences and zero elsewhere")
    return [[v * (-1 if (s & t).bit_count() & 1 else 1)
             for t, v in zip(ts, row)]
            for row in u for s in range(0, 1 << len(u), 2)]


def divides(u, a, k):
    """Test 2^k division of the given integral coefficients by (7)-(8)."""
    matrix = rows(u)
    if k < 0 or len(a) != len(matrix[0]):
        raise ValueError("bad exponent or coefficient count")
    return (all(x % (1 << max(0, k - max(0, len(u)-2))) == 0 for x in a)
            and all(sum(x*y for x, y in zip(a, r)) % (1 << k) == 0
                    for r in matrix))


def basis(u):
    """Return pairs (integral numerator column, denominator) for (9)."""
    matrix = rows(u)
    mod = 1 << max(0, len(u)-2)
    n = len(matrix[0])
    cols = [[int(i == j) for i in range(n)] for j in range(n)]
    matrix = [[v % mod for v in r] for r in matrix]
    den = [mod]*n
    # Diagonalize over Z/mod, lifting column swaps and additions integrally.
    # Dropping a finished row leaves the remaining columns unconstrained by it.
    for j in range(n):
        best = mod
        for ri, r in enumerate(matrix):
            for ci in range(j, n):
                v = r[ci]
                if v and v & -v < best:
                    best, pivot, col = v & -v, ri, ci
        if best == mod:
            break
        den[j] = best
        cols[j], cols[col] = cols[col], cols[j]
        for r in matrix:
            r[j], r[col] = r[col], r[j]
        p = matrix.pop(pivot)
        inv = pow(p[j]//best, -1, mod)
        p = [(v*inv) % mod for v in p]
        for r in matrix:
            f = r[j]//best
            if f:
                for i in range(j, n):
                    r[i] = (r[i]-f*p[i]) % mod
        for i in range(j+1, n):
            f = p[i]//best
            if f:
                cols[i] = [x-f*y for x, y in zip(cols[i], cols[j])]
                # The remaining rows have zero in column j.
    return list(zip(cols, den))


def omega(u, c):
    ts = supports(len(u))
    bits = 0
    for e, (i, j) in enumerate(combinations(range(len(u)), 2)):
        value = sum(c[r] * ((u[i][r]//2) ^ (u[j][r]//2))
                    for r, t in enumerate(ts) if t >> i & 1 and t >> j & 1)
        bits |= (value % 2) << e
    return bits


def table(m, digits=0):
    """Use successive bits of digits for the second bits on incidences."""
    out = []
    for i in range(m):
        r = []
        for t in supports(m):
            if t >> i & 1:
                r.append(1+2*(digits & 1))
                digits >>= 1
            else:
                r.append(0)
        out.append(r)
    return out


def span(xs):
    space = {0}
    for x in xs:
        space |= {v ^ x for v in space}
    return space


def check_four():
    ts = supports(4)
    words = list(product(range(2), repeat=8))
    u = table(4)
    halves = {c for c in words if divides(u, c, 1)}
    affine = {tuple((s & t).bit_count() % 2 for t in ts) for s in range(16)}
    assert halves == affine
    assert Counter(map(sum, halves)) == {0: 1, 4: 14, 8: 1}
    assert [c for c in words if divides(u, c, 2)] == [words[0], words[-1]]
    assert [c for c in words if divides(u, c, 3)] == [words[0]]
    # Every possible 4-bit syndrome of sign corrections, before a chosen
    # orientation. Directly test all 256 sign patterns for each syndrome.
    count = Counter()
    for b in words:
        s = 0
        for bit, t in zip(b, ts):
            if bit:
                s ^= t
        count[s] += 1
    assert count == Counter({s: 16 for s in range(16)})
    for s in count:
        u = table(4)
        for i, r in enumerate(u):
            if s >> i & 1:
                r[ts.index(1 << i)] = 3
        assert sum(divides(u, a, 2) for a in product((-1, 1), repeat=8)) == 16
    # Compare one nontrivially oriented Smith lattice with exhaustive
    # enumeration modulo four, using independent subset moment tests.
    u = table(4, 0x526B)
    lattice = basis(u)
    assert Counter(d for _, d in lattice) == {1: 4, 2: 3, 4: 1}
    corners = {tuple(sum(f*x*4//d for (col, d), f, x in zip(lattice, fs, row)) % 4
                     for row in zip(*(col for col, _ in lattice)))
               for fs in product(*(range(d) for _, d in lattice))}
    expected = set()
    for a in product(range(4), repeat=8):
        if tuple(x % 2 for x in a) not in (words[0], words[-1]):
            continue
        if all(sum(x*y for x, y in zip(r, a)) % 4 == 0 for r in u):
            expected.add(a)
    assert len(corners) == 32 and corners == expected
    assert all(divides(u, a, 2) for a in corners)
    print("m=4: 1 + 14 z^4 + z^8, 16 sign patterns per syndrome, index 32")


def check_five():
    c = [1]*16
    edges = list(combinations(range(5), 2))
    inc = [sum(1 << j for j, t in enumerate(supports(5)) if t >> i & 1)
           for i in range(5)]
    # For an all-odd numerator, (14) has right side sum(f_i x_i x_j):
    # every intersection has size 4 or 8. Compare its entire solvable
    # subspace in the 40 second digits with the kernel of (12).
    columns = [sum(((inc[i] & inc[j]) >> t & 1) << (5*i+j)
                   for i in range(5) for j in range(5)) for t in range(16)]
    image = span(columns)
    assert len(image) == 2**11
    linear = span(inc)
    orientations = {b for b in range(1 << 16)
                    if all((b & i & j).bit_count() % 2 == 0
                           for i in inc for j in inc)}
    assert orientations == linear and len(linear) == 32
    for extra in (0, 4):
        u = table(5)
        u[0][0] += extra
        assert not omega(u, c)
        for b in orientations:
            a = [1-2*((b >> j) & 1) for j in range(16)]
            assert divides(u, a, 3) == (extra == 0)
            for word in linear:
                assert all(sum(x*y for j, (x, y) in enumerate(zip(r, a))
                               if word >> j & 1) % 4 == 0 for r in u)
    syndrome, moments = [], []
    for bit in range(40):
        u = table(5, 1 << bit)
        syndrome.append(omega(u, c))
        moments.append(sum((sum((x//2)*((inc[j] >> t) & 1)
                                for t, x in enumerate(u[i])) % 2) << (5*i+j)
                           for i in range(5) for j in range(5)))
    # Eliminate symmetry defects. A basis of the kernel must land in image.
    pivots = {}
    for s, w in zip(syndrome, moments):
        assert s == sum((((w >> (5*i+j)) ^ (w >> (5*j+i))) & 1) << k
                        for k, (i, j) in enumerate(edges))
        while s and s.bit_length() in pivots:
            v, z = pivots[s.bit_length()]
            s, w = s ^ v, w ^ z
        if s:
            pivots[s.bit_length()] = s, w
        else:
            assert w in image
    assert len(pivots) == 9
    for digits in [0, (1 << 40)-1, *(1 << i for i in range(40))]:
        u = table(5, digits)
        for i, r in enumerate(u):
            for j, x in enumerate(r):
                if x:
                    r[j] += 4*((i+j) % 2)
        lattice = basis(u)
        assert all(divides(u, col, d.bit_length()-1) for col, d in lattice)
        assert Counter(d for _, d in lattice) == (
            {1: 5, 2: 6, 4: 5} if omega(u, c) else {1: 5, 2: 6, 4: 4, 8: 1})
    flips = []
    for l, a in edges:
        for r in set(range(5)) - {l, a}:
            mask = 0
            for k, edge in enumerate(edges):
                parents = [t for t in supports(5) if all(t >> i & 1 for i in edge)]
                bit = sum(((t >> r) & 1) * (((t >> l) & 1)*(a in edge)
                          + ((t >> a) & 1)*(l in edge)) for t in parents) % 2
                assert bit == (r not in edge and len(set(edge) & {l, a}) == 1)
                mask |= bit << k
            flips.append(mask)
    def degrees(graph):
        return tuple(sum((graph >> k) & 1 for k, e in enumerate(edges)
                         if i in e) % 2 for i in range(5))

    translations = span(flips)
    assert len(translations) == 32
    assert translations == {g for g in range(1 << 10)
                            if g.bit_count() % 2 == 0 and not any(degrees(g))}
    # Check (15)-(17) on the origin and a basis for the quadratic arrays.
    # A skew integral lift J+2Q has only one freely chosen Boolean
    # coefficient in each test, selected on a slice of three extra bits.
    cases = [(None, 0)]
    for edge in edges:
        extra = set(range(5)) - set(edge)
        cases += [(edge, sum(1 << i for i in monomial))
                  for d in range(3) for monomial in combinations(extra, d)]
    assert len(cases) == 71
    for edge, mon in cases:
        u = table(5)
        R = 0
        for t in range(1, 32):
            labels = [i for i in range(5) if t >> i & 1]
            active = (edge is not None and (t & mon) == mon
                      and set(edge) <= set(labels))
            if len(labels) % 2 == 0:
                if active:
                    R ^= 1 << edges.index(edge)
                continue
            def entry(i, j):
                return ((i < j)-(i > j)
                        + 2*int(active and tuple(sorted((i, j))) == edge))
            col = supports(5).index(t)
            for i in labels:
                u[i][col] = 1+2*((sum(entry(i, j) for j in labels)//2) % 2)
            assert all(sum(entry(i, j)*u[j][col] for j in labels) % 4 == 0
                       for i in labels)
        graph = omega(u, c)
        assert not graph.bit_count() % 2 and degrees(graph) == degrees(R)
    code = span([0x33, 0x55, 0x99, 0x0F])
    assert len(code) == 16 and all((v & w).bit_count() % 2 == 0
                                  for v in code for w in code)
    print("m=5: obstruction rank 9 on formal digits, translation rank 5, 71 skew lifts, both Smith rows")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_four()
    check_five()
