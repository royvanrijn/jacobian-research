"""Positive middle and adjacent side at a branching seven. CPython 3.12 and g++ 13.3."""

from collections import Counter, defaultdict
from itertools import product
from os import environ
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_chain import extend
from check_kempe_continuation import low_third, marked_sides, paired
from check_kempe_flow import star
from check_kempe_mixed import OFFSET, encode
from check_kempe_paths import degrees, share
from check_kempe_pentagon import delete


def candidates(sides):
    # y has link Z,a,X,b,T,c,d with side Z and middle X in A.
    # w goes d to a at Z, then X,b,T,c. x goes a to b at X.
    # All charges doubled. Goal 2 R(Z,y) + R(X,y) <= h in ordinary units,
    # even with g on both terms. beta can only occur at d.
    for s, x in product(sides, repeat=2):
        if s[5] != x[0] or share(x) <= 0:
            continue
        if s[5] == 5 and {s[4], x[1]} == {4, 7}:
            continue  # The private five would have another high neighbour.
        side = share(s) + (s[5] == 5 and s[4] == 7)
        middle = share(x) + (x[0] == 5 and x[1] == 7) + (x[5] == 5 and x[4] == 7)
        for c in (5, 6):
            h = (s[0] == 6) + (c == 6)
            need = 2 * side + middle - 2 * h
            if h and need > 0:
                yield s + (7, x[5], 7, c), x, need


def short_tests(solve, cases):
    # First test Z,y alone, then allow the low outside neighbour at d
    # or the next five along X. These are the continuation tests.
    words = sorted({degrees(w) for w, x, _ in cases})
    simple = {('base', w): star(w, True)[:2] for w in words}
    base = solve(simple)
    tests = {}
    for w, x, _ in cases:
        u = degrees(w)
        if ('base', u) in base:
            continue
        if w[0] == 5 and w[1] < 7:
            tests['beta', u] = low_third(u)
        if w[5] == 5 and x[1] <= 5:
            tests['pair', u] = paired(u)
    won = solve(tests)
    live = []
    for w, x, need in cases:
        u = degrees(w)
        if ('base', u) in base:
            continue
        # One unit of beta reduces the doubled discrepancy by four.
        if ('beta', u) in won and (w[1] == 4 or need <= 4):
            continue
        if ('pair', u) in won and w[5] == 5 and x[1] <= 5:
            continue
        live.append((w, x))

    # Use the chain proof's simultaneous deletion at a private five.
    tests, groups = {}, {}
    for w in sorted({w for w, x in live}):
        u = degrees(w)
        if star(u, True)[0] > 15:
            continue
        for i in range(1, 5):
            if w[i] == 4:
                group = {('private', u, i, j): p for j, p in enumerate(extend(u, i))}
                assert group
                tests.update(group)
                groups[w, i] = group.keys()
    won = solve(tests)
    blocked = {w for (w, i), group in groups.items() if group <= won}
    return {(w, x) for w, x in live if w not in blocked}


def three(w, x):
    # The four outside neighbours of X. The extra cross-edge at a five
    # joins the last exclusive neighbour at Z to the first at X.
    # A 7 at any of the eight exclusive positions means retain.
    assert w[5] == x[0] and w[7] == x[5]
    n, g, link = star(w, True)
    h = link[6]
    assert 0 < h < n - 1 and g[h] == {n + 1, link[5], link[7]}
    n, g = delete(n, g, {h: 7})
    mid = len(g) - 1
    positions = range(h - 1, h + 3)
    left = {link[5] + 1, mid}
    if w[5] == 5 and w[4] < 7:
        left.add(link[4] + 1)
    assert [g[i] for i in positions] == [left, {mid}, {mid}, {mid, link[7] + 1}]
    more = {i: t for i, t in zip(positions, x[1:5], strict=True) if t < 7}
    assert more
    r, disk = delete(n, g, more)
    assert len(disk[r]) == len(disk[r + 1]) == 7
    return r, disk


def masks(pairs):
    # Retain low positions, keeping at least one deletion on each arc.
    # No paths are lengthened here.
    options = defaultdict(set)
    for w, x in pairs:
        letters = w[1:5] + x[1:5]
        for t in product(*[(i, 7) if i < 7 else (7,) for i in letters]):
            if min(t[:4]) == 7 or min(t[4:]) == 7:
                continue
            u, v = w[:1] + t[:4] + w[5:], x[:1] + t[4:] + x[5:]
            options[u, v].add((w, x))
    return options


def broad_tests(solve, pairs):
    # Cover by short tests. Try groups of at least four at rim <=15,
    # then groups of at least four at rim 16. An inconclusive mask
    # discards no cases. Each test adds at least four new pairs to its batch.
    opts = masks(pairs)
    for cap, minimum in ((15, 4), (16, 4)):
        relevant = {}
        for key, group in opts.items():
            group.intersection_update(pairs)
            if len(group) < minimum:
                continue
            patch = three(*key)
            if patch[0] <= cap:
                relevant[key] = (group, patch)
        while relevant:
            tests, covered = {}, set()
            order = sorted(relevant, key=lambda k: (-len(relevant[k][0]), relevant[k][1][0], k))
            for key in order:
                group, patch = relevant[key]
                if len(group - covered) >= minimum:
                    tests['mask', key] = patch
                    covered.update(group)
            if not tests:
                break
            for _, key in solve(tests):
                pairs.difference_update(opts[key])
            for _, key in tests:
                del relevant[key], opts[key]
            for group, patch in relevant.values():
                group.intersection_update(pairs)
    return pairs


def outside(w, x):
    n, g = three(degrees(w), degrees(x))
    if w[5] == 6:
        # The outer tip at d has contacts s1,d,c. Since s1 is private
        # this tip is low, so lengthen a one-edge path to two if necessary.
        assert w[0] == 5 and w[1] == 4
        (u,) = (i for i in g[n + 2] if i < n)
        assert g[u] == {n + 2, n + 3, n + 1 + sum(t < 7 for t in w)}
        return 'at d', delete(n, g, {u: 6})

    # Outside tip of s4,t1. Both are low, one private. Since a is five
    # this tip must be six, even when it has four earlier contacts.
    assert w[5] == 5 and max(w[4], x[1]) < 7 and 4 in (w[4], x[1])
    s = n + 2 + sum(t < 7 for t in w[:4])
    t = n + 3 + sum(t < 7 for t in w)
    assert t in g[s] and len(g[s]) == max(5, w[4]) and len(g[t]) == max(5, x[1])
    (u,) = (i for i in g[s] & g[t] if i < n)
    expected = {s, t}
    if w[4] <= 5 and w[3] < 7:
        expected.add(s - 1)
    if x[1] <= 5 and x[2] < 7:
        expected.add(t + 1)
    assert g[u] == expected
    return 'at a', delete(n, g, {u: 6})


def checker(exe):
    counts, rims = Counter(), Counter()

    def solve(tests):
        if not tests:
            return set()
        assert all(n <= 18 and len(g) <= 36 for n, g in tests.values())
        data = ''.join(encode(i, n, g, 2) for i, (n, g) in enumerate(tests.values()))
        result = run([exe], input=data, capture_output=True, check=True, text=True,
                     env={**environ, 'OMP_NUM_THREADS': '4'})
        rows = sorted(tuple(map(int, l.split())) for l in result.stdout.splitlines())
        wins = set()
        for i, ((key, (n, g)), row) in enumerate(zip(tests.items(), rows, strict=True)):
            j, rim, initial, left, code = row
            assert j == i and rim == n and 0 <= left <= initial
            if code >= OFFSET:
                v, u = divmod(code - OFFSET, 64)
                assert left > 0 and v in (0, 1) and u in g[n + v]
                kind = 'spoke'
            elif code > 0:
                assert left == 0
                kind = 'rank'
            else:
                assert left > 0 and code == -left
                kind = 'open'
            if code > 0:
                wins.add(key)
            counts[key[0], kind] += 1
            rims[key[0]] = max(rims[key[0]], rim)
        return wins

    def report():
        print('family, complete, missing, open, max rim', flush=True)
        for tag in rims:
            print(tag, counts[tag, 'rank'], counts[tag, 'spoke'], counts[tag, 'open'],
                  rims[tag], flush=True)

    return solve, report


def main():
    with TemporaryDirectory() as name:
        tmp = Path(name)
        sides = marked_sides(tmp)
        assert len(sides) == 202
        src = Path(__file__).with_name('check_kempe_subsets.cpp')
        exe = tmp / 'subsets'
        run(['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp', src, '-o', exe],
            check=True)
        solve, report = checker(exe)
        cases = list(candidates(sides))
        print('oriented sides, marked cases', len(sides), len(cases), flush=True)
        live = short_tests(solve, cases)
        pairs = {(degrees(w), degrees(x)) for w, x in live}
        print('remaining marked cases, degree pairs', len(live), len(pairs), flush=True)
        pending = broad_tests(solve, pairs)
        print('after masks', len(pending), flush=True)
        tests = {('triple', p): three(*p) for p in sorted(pending)}
        for _, p in solve(tests):
            pending.remove(p)
        print('remaining pairs', len(pending), flush=True)
        tests = {}
        for w, x in sorted(live):
            key = degrees(w), degrees(x)
            if key in pending:
                tag, patch = outside(w, x)
                tests[tag, key] = patch
        assert {k for tag, k in tests} == pending
        wins = solve(tests)
        assert wins == tests.keys(), tests.keys() - wins
        report()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
