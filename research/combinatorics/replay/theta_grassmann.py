"""Exact finite binary checks for THETA_GRASSMANN.md. No arithmetic oracle."""

from collections import Counter
from itertools import combinations


def dot(x, y):
    return (x & y).bit_count() & 1


def wedge(x, y, dim):
    return sum((dot(x, 1 << i) * dot(y, 1 << j) ^ dot(y, 1 << i) * dot(x, 1 << j)) << k
               for k, (i, j) in enumerate(combinations(range(dim), 2)))


def basis(rows):
    pivots = {}
    out = []
    for row in rows:
        v = row
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                out.append(row)
                break
            v ^= pivots[i]
    return out


def planes(t):
    # Choose the two smallest nonzero elements as the ordered basis.
    return {wedge(x, y, t): (x, y) for x, y in combinations(range(1, 1 << t), 2)
            if y < (x ^ y)}


def check_graph(t, x, y, helpers):
    """Test the shortened supports, including every possible row on the retained helpers."""
    support = x | y
    s = support.bit_count()
    rows = basis(h & support for h in helpers if not dot(x, h) and not dot(y, h))
    assert len(rows) == s - 2
    # Core labels are the t ordinary coordinates, then the pivot.
    a = 1 << t
    kept = [1 << i for i in range(t + 1) if (a | support) >> i & 1]

    def project(v):
        return sum(dot(v, b) << i for i, b in enumerate(kept))

    old = [sum(dot(b, h) << (s + 1 + j) for j, h in enumerate(rows))
           for b in kept] + [project(h) for h in rows]
    size = 2*s - 1
    space = [0, x, y, x ^ y]
    space += [a | v for v in space]
    kernel = {v for v in range(1 << size) if all(not dot(v, h) for h in old)}
    assert len(old) == size and kernel == set(map(project, space))
    for z in range(1 << (t + 1)):
        live = [v for v in space if v and not dot(v, z)]
        detected = len(live) == 3
        assert detected or len(live) == 7
        for extra in range(1 << len(rows)):
            border = project(z) | extra << (s + 1)
            matrix = [h | dot(1 << i, border) << size for i, h in enumerate(old)] + [border]
            assert len(matrix) - len(basis(matrix)) == (2 if detected else 4)
            assert all(not dot(project(v), border) for v in live)
        # Equality of wedges tests all ambient alternating forms at once.
        found = wedge(live[0], live[1], t + 1) if detected else 0
        if z & a:
            expected = wedge(x | dot(x, z)*a, y | dot(y, z)*a, t + 1)
        else:
            expected = wedge(a, dot(x, z)*y ^ dot(y, z)*x, t + 1)
        assert found == expected
        yield found


def check_family(t):
    ps = planes(t)
    count = len(ps)
    k = t*(t-1)//2
    assert 6*count == ((1 << t) - 1)*((1 << t) - 2)
    assert len(basis(ps)) == k
    columns = [list(check_graph(t, x, y, range(1, 1 << t))) for x, y in ps.values()]
    assert len(columns[0]) == 1 << (t + 1)
    for z, row in enumerate(zip(*columns, strict=True)):
        expected = k if z >> t else (t - 1 if z else 0)
        assert len(basis(row)) == expected
    frequencies = Counter()
    for b in range(1 << k):
        matrix = [0]*t
        for j, (r, s) in enumerate(combinations(range(t), 2)):
            if (b >> j) & 1:
                matrix[r] |= 1 << s
                matrix[s] |= 1 << r
        rank = len(basis(matrix))
        weight = sum(dot(b, p) for p in ps)
        assert 12*weight == (1 << t)*((1 << t) - (1 << (t - rank)))
        frequencies[weight] += 1
    print(f"t={t} planes={count} spectrum={dict(sorted(frequencies.items()))}")


def check_example():
    chosen = (1, 2, 3, 5, 10, 17, 21, 25, 30, 36, 42, 51, 55, 56, 62)
    helpers = (3, 5, 6, 9, 10, 13, 15)
    ps = planes(4)
    for p in chosen:
        list(check_graph(4, *ps[p], helpers))
    spectrum = Counter(sum(dot(b, p) for p in chosen) for b in range(64))
    assert spectrum == {0: 1, 6: 27, 8: 24, 10: 9, 12: 3}
    assert len(basis(chosen)) == 6 and len(set(chosen)) == 15
    # Removing a needed helper must fail the support test.
    assert any(len(basis(h & (x | y) for h in helpers[:-1] if not dot(x, h) and not dot(y, h)))
               < (x | y).bit_count() - 2 for x, y in map(ps.get, chosen))
    print("puncturing [15,6,6]", dict(sorted(spectrum.items())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for dim in range(2, 6):
        check_family(dim)
    check_example()
