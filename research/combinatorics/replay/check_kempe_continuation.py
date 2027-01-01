"""Continuing charge through branching sevens. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import product
from os import environ
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_flow import expose, star
from check_kempe_fork import accounting, delete_pair
from check_kempe_mixed import OFFSET, encode
from check_kempe_paths import DRIVER, SPOKES, arms, degrees, share, tester


def marked_sides(tmp):
    # Regenerate the oriented sides in the path proof and the middle
    # assignment bounds in the fork proof. All high edges here have low tips.
    src = Path(__file__).with_name("check_kempe_rings.cpp").read_text()
    kernel, main, _ = src.partition("int main(")
    assert main and kernel.count("return -left;") == 1
    exe = tmp / "paths"
    run(
        ["g++", "-std=c++20", "-O3", "-x", "c++", "-", "-o", exe],
        input=kernel.replace("return -left;", SPOKES) + DRIVER, text=True, check=True,
    )
    with tester(exe, Counter()) as test:
        sides = arms(test)
    assert len(sides) == 256
    accounting(sides)
    return sorted(s for s in sides if max(s[0], s[5]) < 7)


def solve(exe, tests):
    # Use all interval subsets, with errors on edges of Z and y only.
    data = "".join(encode(i, *patch, 2) for i, patch in enumerate(tests.values()))
    result = run(
        [exe], input=data, capture_output=True, check=True, text=True,
        env={**environ, "OMP_NUM_THREADS": "3"},
    )
    rows = sorted(tuple(map(int, line.split())) for line in result.stdout.splitlines())
    wins = set()
    counts, rims = Counter(), Counter()
    for i, ((key, (n, adj)), row) in enumerate(zip(tests.items(), rows, strict=True)):
        index, rim, initial, left, code = row
        assert index == i and rim == n <= 17 and 0 <= left <= initial
        if code >= OFFSET:
            v, u = divmod(code - OFFSET, 64)
            assert left > 0 and v in (0, 1) and u in adj[n + v]
            kind = "spoke"
        elif code > 0:
            assert left == 0
            kind = "rank"
        else:
            assert left > 0 and code == -left
            kind = "open"
        if code > 0:
            wins.add(key)
        tag = key[0]
        counts[tag, kind] += 1
        rims[tag] = max(rims[tag], rim)
    for tag in rims:
        print(tag, counts[tag, "rank"], counts[tag, "spoke"], counts[tag, "open"],
              rims[tag], flush=True)
    return wins


# The link at y is Z,a,X,b,T,c,d. The ten-cycle starts with the
# Z side from d to a, followed by X,b,T,c. All shares are doubled.
def zero_sides():
    # The edge to y is a side at Z in J0. Either tip can be in the pair.
    for u, v in product((5, 6), repeat=2):
        yield (5, 5, 7, u, 7, v)
        yield (v, 7, u, 7, 5, 5)


def paired(w, opposite=False):
    # The two consecutive deletions of the fork proof. A five at the
    # outside tip of aX (or Tc) is deleted together with X (or T).
    n, adj, link = star(w, True)
    if opposite:
        seven = link[8]
        v = (seven + 1) % n
        assert w[9] == 5 and adj[v] == {link[9]}
        assert adj[seven] == {n + 1, link[7], link[9]}
    else:
        seven = link[6]
        v = (seven - 1) % n
        assert w[5] == 5 and adj[v] == ({link[4], link[5]} if w[4] < 7 else {link[5]})
        assert adj[seven] == {n + 1, link[5], link[7]}
    assert v not in link
    return delete_pair(n, adj, v, seven, 5)


def low_third(w):
    # Both flanks of the common five d are low. Test its outside
    # neighbour at degree six, allowing lengthening from five.
    assert w[0] == 5 and max(w[1], w[9]) < 7
    n, adj, link = star(w, True)
    (v,) = (i for i in adj[link[0]] if i < n)
    assert adj[v] == {link[9], link[0], link[1]}
    r, enlarged = expose(n, adj, {v: 2})
    assert len(enlarged[-1]) == 6
    return r, enlarged


def branch_tests(exe):
    tests = {}
    # Recheck the J part of the fork test at a=b=c=d=5.
    # Only the degree of X and the five next to a are used.
    for u, v in product((5, 6), repeat=2):
        for s in ((5, 7, u, 7, v, 5), (5, u, 7, v, 7, 5)):
            w = s + (7, 5, 7, 5)
            tests["continuation", w] = paired(w)

    # At J1, put the degree opposite to d at c. If the opposite
    # side is 557645 then d is six, c and b are fives, hence a is five.
    for s in zero_sides():
        if s[5] == 5:
            w = s + (7, 5, 7, 11 - s[0])
            tests["heavy", w] = paired(w)
            if s[0] == 6:
                tests["exception", w] = paired(w, opposite=True)

    open_cases = tests.keys() - solve(exe, tests)
    assert all(tag == "continuation" for tag, _ in open_cases)
    remaining = {("continued beta", w): low_third(w) for _, w in sorted(open_cases)}
    assert solve(exe, remaining) == remaining.keys()


def three_centres(w, x):
    # A remaining side at Z has a=6. Expose X with previous contacts
    # y,a,b, then its four other neighbours ordered from a towards b.
    assert w[5] == x[0] == 6 and w[7] == x[5]
    n, adj, link = star(w, True)
    h = link[6]
    assert 0 < h < n - 1 and adj[h] == {n + 1, link[5], link[7]}
    # The new path adds one rim position. All old interior indices
    # increase by one, and X is appended after the old interior.
    n, adj = expose(n, adj, {h: 3})
    middle = len(adj) - 1
    assert len(adj[middle]) == 7
    positions = range(h - 1, h + 3)
    assert [adj[i] for i in positions] == [
        {link[5] + 1, middle}, {middle}, {middle}, {middle, link[7] + 1}
    ]
    selected = {i: d for i, d in zip(positions, x[1:5], strict=True) if d < 7}
    lengths = {}
    for i, d in selected.items():
        new = sum((i + t) % n in selected for t in (-1, 1))
        lengths[i] = d - len(adj[i]) - new - 1
    assert min(lengths.values()) >= 0
    r, disk = expose(n, adj, lengths)
    assert [len(row) for row in disk[-len(selected):]] == list(selected.values())
    assert len(disk[r]) == len(disk[r + 1]) == 7
    return r, disk


def side_tests(exe, sides):
    # At J0 with Z in A, require R <= -1 or -1/2. When a=6 this
    # requirement is conditional on a positive share from X in A.
    marked = {}
    for s in sides:
        if s[0] != 5:
            continue
        need = share(s) + (s[5] == 5 and s[4] == 7) + (2 if s[5] == 5 else 1)
        if need > 0:
            for b in (5, 6):
                marked[s + (7, b, 7, 5)] = need

    # An edge which is a side at two J0 ends.
    both = {s + (7, b, 7, 5) for s in zero_sides() if s[0] == 5 for b in (5, 6)}
    words = sorted({degrees(w) for w in marked} | both)
    print("marked A cases, J0 pairs, degree words", len(marked), len(both), len(words))
    tests = {("two centres", w): star(w, True)[:2] for w in words}
    excluded = solve(exe, tests)
    live = {w for w in words if ("two centres", w) not in excluded}
    tests = {("beta", w): low_third(w) for w in sorted(live) if w[1] < 7}
    paid = solve(exe, tests)
    for w in both & live:
        assert w[5] == 6 and ("beta", w) in paid, w

    remaining = set()
    for w, need in marked.items():
        u = degrees(w)
        if u not in live:
            continue
        if ("beta", u) in paid:
            # The forced high vertex contradicts a private flank at 1.
            if w[1] == 4 or need <= 2:
                continue
        assert w[5] == 6, w
        remaining.add(w)
    print("remaining Z sides", sorted({"".join(map(str, w[:6])) for w in remaining}))

    tests = {}
    for w in sorted(remaining):
        for s in sides:
            if (s[0], s[5]) == (w[5], w[7]) and share(s) > 0:
                u, x = degrees(w), degrees(s)
                tests["three centres", u, x] = three_centres(u, x)
    assert solve(exe, tests) == tests.keys()


def main():
    with TemporaryDirectory() as name:
        tmp = Path(name)
        sides = marked_sides(tmp)
        src = Path(__file__).with_name("check_kempe_subsets.cpp")
        exe = tmp / "subsets"
        run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
        print("family, complete rankings, missing spokes, inconclusive, maximum rim")
        branch_tests(exe)
        side_tests(exe, sides)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
