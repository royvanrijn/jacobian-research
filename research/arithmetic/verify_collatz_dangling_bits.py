"""Exact finite checks for COLLATZ_DANGLING_BITS.md, CPython 3.12."""
from collections import Counter
from itertools import product
from math import comb

from verify_collatz_variations import run, shortcut


def descent():
    assert 3**6309 < 2**10000
    assert 10000**10000 < 2**9500 * 6309**6309 * 3691**3691
    # Compare projected exceptions with the exact binomial count.
    cases = 0
    for L in range(1, 16):
        row = [run(x, L) for x in range(1 << L)]
        counts = Counter(r for y, r in row)
        assert all(counts[j] == comb(L, j) for j in range(L+1))
        assert all(0 <= y < 3**r for y, r in row)
        bad = {x for x, (_, r) in enumerate(row) if r*10000 > 6309*L}
        for k in range(L):
            projected = {x >> k for x in bad}
            assert len(projected) <= sum(comb(L, j) for j in counts if j*10000 > 6309*L)
            cases += 1
    print(cases, "descent projections")


def odd_budget():
    # Least odd budget for a single append. End each orbit at first
    # arrival at 1, so that later visits never create cheaper mergers.
    cap = 1 << 13
    histories = [None]
    for v in range(1, cap):
        x, i, a = v, 0, 0
        steps = {}
        while True:
            steps[x] = (i, a)
            if x == 1:
                break
            a += x % 2
            x = shortcut(x)
            i += 1
        histories.append(steps)
    cost = [0, 0]
    types = Counter()
    for n in range(2, cap):
        D = n.bit_length()
        r = run(n, D-1)[1]
        best = cap
        for m in range(1, D):
            v = n >> m
            # First intersection along n. After that, both odd costs
            # are nondecreasing. All these finite paths reach 1.
            y = next(z for z in histories[n] if z in histories[v])
            i, a = histories[n][y]
            j, c = histories[v][y]
            B = max(a, c)
            best = min(best, max(cost[v], B))
            if a == c and i == m+j:
                types['matched'] += 1
                if i <= D-1:
                    assert r == run(v, D-m-1)[1]
            else:
                types['unmatched'] += 1
                assert y <= 5*9**B and r <= 5*B+3
        assert r <= 5*best+3
        cost.append(best)
    print(sum(types.values()), "prefix pairs", dict(types),
          "maximum optimal budget through 13 bits", max(cost))


def remote_example():
    pattern = '1010010000111?1100??'
    words = []
    for bits in product('01', repeat=3):
        stream = iter(bits)
        words.append(int(''.join(next(stream) if c == '?' else c for c in pattern), 2))
    assert words == [672688+i+64*e for e in range(2) for i in range(4)]
    for n in words:
        assert run(n, 20) == (12629, 9)
        for u in (0, 1, 2, 19, 2**100+51):
            assert run(n+(u << 20), 20) == (12629+19683*u, 9)
        assert all(run(n, j)[0] > 1 for j in range(45))
        assert run(n, 45)[0] == 1
    print(pattern, "eight starts, merger at 20, first arrival at 45")


def grouped_failures():
    # Check the deterministic charging argument with complete rows.
    cases = 0
    for D in (10, 12, 14):
        first = 1 << (D-1)
        for t in (D//2, D, 2*D, 3*D):
            states = [run(n, t) for n in range(first, 2*first)]
            for k, positions in [(0, (1, 3, 5)), (1, (4,)), (2, (4, 7)), (3, (6,))]:
                size = 1 << k
                mask = sum(1 << p for p in positions)
                groups, bad_groups = set(), set()
                bad_rows = 0
                for a in range(0, first, size):
                    key = a & ~mask
                    groups.add(key)
                    if len(set(states[a:a+size])) > 1:
                        bad_rows += 1
                        bad_groups.add(key)
                    if states[a] != states[key]:
                        bad_groups.add(key)
                edges = sum(states[i] != states[i+(1 << p)]
                            for p in positions for i in range(first) if not (i >> p & 1))
                assert len(groups)*size*2**len(positions) == first
                assert len(bad_groups)*size <= bad_rows*size+edges
                cases += 1
    print(cases, "row and remote-edge comparisons")


def suffix_averages():
    # A finite-time label to check the identity behind residue averaging.
    for s in range(1, 8):
        for x in range(1 << s):
            y, r = run(x, s)
            A = 3**r
            t = 6
            assert len({(A*u+y) % (1 << t) for u in range(1 << t)}) == 1 << t
            for u in (128, 177, 191):
                assert run((u << s)+x, s) == (A*u+y, r)
    print("254 suffix lifts and odd multipliers")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Checks require assertions")
    descent()
    odd_budget()
    remote_example()
    grouped_failures()
    suffix_averages()
