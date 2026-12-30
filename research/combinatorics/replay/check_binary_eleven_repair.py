"""Check the row and column replacement test in BINARY_ELEVEN.md with Python 3."""
from itertools import combinations

ROWS = (11481466881, 13205473282, 15475658756, 620457992, 10094145552,
        7998193696, 6167142464, 11339806848, 8946940160, 15297151488,
        14510117888)
N = 34
ALL = (1 << N) - 1


def span(rows):
    words = [0]
    for row in rows:
        words += [x ^ row for x in words]
    return words


def reduce_rows(rows):
    """Echelon form with highest set bits as pivots."""
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    return basis


def solve(system, mask):
    """Solve (row & x).bit_count() % 2 == rhs with x supported on mask."""
    # The low bit holds the right hand side.
    basis = reduce_rows(((row & mask) << 1) | rhs for row, rhs in system)
    if 0 in basis:
        return []
    xs = [0]
    for j in range(N):
        if not (mask >> j) & 1:
            continue
        if j + 1 not in basis:
            xs += [x | (1 << j) for x in xs]
        else:
            eq = basis[j + 1]
            rhs = eq & 1
            row = eq >> 1
            xs = [x | ((rhs ^ ((row & x).bit_count() % 2)) << j) for x in xs]
    return xs


def extensions(rows):
    """Count lifts modulo the old code and reject every candidate."""
    code = span(rows)
    assert len(set(code)) == 1024
    free = ALL ^ sum(1 << j for j in reduce_rows(rows))
    equations = []
    for c in code[1:]:
        if c.bit_count() in (11, 24):
            mask = c if c.bit_count() == 11 else ALL ^ c
            kernel = solve(((x, 0) for x in rows), mask)
            assert len(kernel) == 2 and kernel[0] == 0
            equations.append((kernel[1], 1))
    candidates = solve(equations, free)
    for x in candidates:
        assert all((x & q).bit_count() % 2 for q, _ in equations)
        assert any(not 11 <= (x ^ b).bit_count() <= 24 for b in code), (rows, x)
    return len(candidates)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the repair test")
    words = span(ROWS)
    assert len(set(words)) == 2048 and all(0 <= x <= ALL for x in words)
    weights = [x.bit_count() for x in words[1:]]
    assert (min(weights), max(weights)) == (11, 24)
    # bad[0] lists disjoint pairs, bad[j + 1] those meeting only at j.
    bad = [[] for _ in range(N + 1)]
    for u, v in combinations(range(1, 2048), 2):
        hit = words[u] & words[v]
        if hit & (hit - 1) == 0:
            bad[hit.bit_length()].append((u, v))
    assert len(bad[0]) == 8
    forced = []
    for j in range(N):
        forced.append([(u, int(c.bit_count() == 11)) for u, c in enumerate(words)
                       if (c.bit_count() == 11 and (c >> j) & 1)
                       or (c.bit_count() == 24 and not ((c >> j) & 1))])

    seeds = set()
    eligible = 0
    count = 0
    for h in range(1, 2048):
        def in_kernel(u):
            return (u & h).bit_count() % 2 == 0

        k = h.bit_length() - 1
        for j in range(N):
            system = [(a, 1) for u, v in bad[0] + bad[j + 1]
                      if in_kernel(u) and in_kernel(v) for a in (u, v)]
            system.extend((u, b) for u, b in forced[j] if in_kernel(u))
            # New column restricted to ker(h), represented with bit k zero.
            choices = solve(system, 2047 ^ (1 << k))
            eligible += bool(choices)
            for s in choices:
                changed = [(r & ~(1 << j)) | (((s >> i) & 1) << j)
                           for i, r in enumerate(ROWS)]
                rows = tuple(r ^ (changed[k] if h >> i & 1 else 0)
                             for i, r in enumerate(changed) if i != k)
                seeds.add(rows)
                count += 1
    assert (eligible, count, len(seeds)) == (9173, 17638, 10840)
    print("disjoint messages", bad[0])
    print("systems with solutions, solutions, distinct lists", eligible, count, len(seeds))
    results = [extensions(rows) for rows in sorted(seeds)]
    assert (results.count(0), sum(results)) == (6598, 97978)
    print("inconsistent, candidates failing weight bounds", results.count(0), sum(results))


if __name__ == "__main__":
    main()
