"""Finite consistency tests for KERNEL_DISTANCE.md, Python 3.10+."""
from fractions import Fraction
from math import comb


def span(rows):
    basis = {0}
    for row in rows:
        basis |= {w ^ row for w in basis}
    return basis


def products(x, edges):
    return sum(((x >> i) & (x >> j) & 1) << t for t, (i, j) in enumerate(edges))


def kernels():
    # The zero linear part suffices here. A linear shear preserves the tests.
    for k in range(4, 10):
        h = k // 2
        matching = [(i, h + i) for i in range(h)]
        extra = [(i, h + (i + 1) % h) for i in range(h)]
        if k % 2:
            extra.append((2*h, h))
        for mode in ("graph", "matching", "test"):
            words = set()
            for x in range(1 << k):
                f = products(x, matching)
                if mode == "test":
                    q = (products(x, extra) << 1) ^ ((f.bit_count() % 2) * ((2 << len(extra))-1))
                    m = len(extra) + 1
                else:
                    edges = matching + extra if mode == "matching" else [(0, h)]
                    q, m = products(x, edges), len(edges)
                words.add(x | (q << k))
            periods = {u for u in words if all((u ^ x) in words for x in words)}
            assert len(periods) == (1 << (k-2) if mode == "graph" else 1)
            assert len(span(words)) == 1 << (k + m)


def star_distributions():
    # Compute the minimum over all base words for every parity shift.
    for leaves in range(1, 7):
        edges = [(0, j+1) for j in range(leaves)]
        q = [products(x, edges) for x in range(2 << leaves)]
        counts = [0] * (2*leaves + 2)
        pivot_counts = [0] * len(counts)
        for u in range(len(q)):
            offsets = {a ^ q[x ^ u] for x, a in enumerate(q)}
            r = leaves if u & 1 else int(u != 0)
            assert len(offsets) == 1 << r
            for j in range(leaves-r+1):
                pivot_counts[u.bit_count()+j] += (1 << r) * comb(leaves-r, j)
            for y in range(1 << leaves):
                counts[u.bit_count() + min((y ^ v).bit_count() for v in offsets)] += 1
        # Cancelling pivots is a feasible choice and may miss a closer offset.
        assert all(sum(counts[:j]) >= sum(pivot_counts[:j]) for j in range(len(counts)+1))
        assert (counts == pivot_counts) == (leaves <= 2)
        for z in (Fraction(1, 11), Fraction(2, 5), Fraction(4, 5)):
            a = (1+z)/2
            p, b = z/(1+z), 1/a
            f = p*b**leaves + (1-p)*(1+(b-1)*(1-(1-p)**leaves))
            expected = (1+z)**(leaves+1) * a**leaves * f
            assert sum(n*z**j for j, n in enumerate(pivot_counts)) == (1 << leaves) * expected
            matching = (1+5*z+2*z*z)/(1+z)**3
            assert f**2 >= matching**(leaves+1)
    assert 13**9 * 2**50 * 7**100 * 767**25 < 13**100 * 686**25
    assert 11**5 * 2**24 * 6**50 * 979**12 < 11**50 * 864**12


def check_packing(r, length, auxiliary):
    # Cell values are sets of squarefree monomials, encoded by bit masks.
    blocks = 1 if auxiliary else 2
    cells, slots = {}, []
    for v in range(r):
        for j in range(length):
            if any(v*length-r < (j+t)*r < (v+1)*length for t in (-length, 0, length)):
                for side in range(blocks):
                    cells[v, j+side*length] = set() if auxiliary else {0}
    assert len(cells) <= blocks*(length+2*r)
    reserved = set(cells)
    for side in range(blocks):
        upper, lower = set(), set()
        for i in range(r):
            for w in range(length):
                v = (i+w*r//length) % r
                u = (w+i*length//r) % length + (blocks-1-side)*length
                j, row = w+side*length, (side+1)*r+i
                upper.add((v, j))
                lower.add((row, u))
                assert (v, u) in reserved
                if (v, j) in reserved:
                    continue
                x, y, d = (1 << (3*len(slots)+b) for b in range(3))
                assign = {(v, j): x, (row, u): y}
                if not auxiliary:
                    assign[row, j] = d
                for cell, label in assign.items():
                    assert cell not in cells
                    cells[cell] = {label}
                slots.append((v, row, j, u, {x | y} if auxiliary else {x | y, d}))
        assert len(upper) == len(lower) == r*length
    assert len(slots) == blocks*r*length-len(reserved)
    indices = set()
    for v, row, j, u, expected in slots:
        assert j != u
        indices.add((v, row, min(j, u), max(j, u)))
        result = set()
        for a, b in [((v, j), (row, u)), ((v, u), (row, j))]:
            for x in cells[a]:
                for y in cells.get(b, set()):
                    result ^= {x | y}
        assert result == expected
    assert len(indices) == len(slots)


if __name__ == "__main__":
    assert __debug__, "run without -O"
    kernels()
    star_distributions()
    for r in range(1, 21):
        for length in range(1, 32):
            for auxiliary in (True, False):
                check_packing(r, length, auxiliary)
    print("kernels and spans k=4..9, stars with 1..6 leaves, two rate tests, 1240 block layouts OK")
