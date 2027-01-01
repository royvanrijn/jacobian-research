"""Path assignments and odd runs at higher leaves. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import check_kempe_paths as paths
from check_kempe_flow import expose, star
from check_kempe_mixed import OFFSET, cover, encode, joint, matchable


def parse(s):
    # A 7 in a mask retains a position of arbitrary degree.
    return tuple(map(int, s))


def covered(s, t):
    # Keep both tips exact. Reverse the entire disk if needed.
    return any(
        s[0] == u[0] and s[5] == u[5] and all(x <= y for x, y in zip(s, u)) for u in (t, t[::-1])
    )


def senders(tmp):
    # Recreate the path proof's marked sides after its single-star tests.
    src = Path(__file__).with_name("check_kempe_rings.cpp").read_text()
    kernel, main, _ = src.partition("int main(")
    assert main and kernel.count("return -left;") == 1
    kernel = kernel.replace("return -left;", paths.SPOKES)
    exe = tmp / "paths"
    run(
        ["g++", "-std=c++20", "-O3", "-x", "c++", "-", "-o", exe],
        input=kernel + paths.DRIVER,
        text=True,
        check=True,
    )
    with paths.tester(exe, Counter()) as test:
        sides = paths.arms(test)

    # The other high neighbour is still present. Both common tips are low.
    marked = {s for s in sides if 7 in s and max(s[0], s[5]) < 7 and paths.share(s) > 0}
    plain = {min(paths.degrees(s), paths.degrees(s[::-1])) for s in marked}
    old = list(map(parse, ("557776", "655776", "557755")))
    remaining = {s for s in plain if not any(covered(s, t) for t in old)}
    print("marked orientations, plain sides, remaining", len(marked), len(plain), len(remaining))

    masks = list(map(parse, ("557775", "565765", "575566", "577756", "657756", "665576")))
    for s in remaining:
        assert any(covered(s, t) for t in masks), s
    return masks


def receivers(d, a):
    words = list(product((5, 6), repeat=d - 3))
    todo = set()
    for b in words:
        y = (7, a[5]) + b + (a[0],)
        need = max(0, 2 * (d - 6) - y.count(5))
        if matchable(y, need):
            todo.add(b)

    # Each five kept at its true degree on the receiver side shortens the rim by one.
    rim = joint(a + (6,) * (d - 3))[0]
    limit = 18 if d == 10 and a == parse("577756") else 19
    fives = max(0, rim - limit)

    def fits(b, t):
        return all(u <= v for u, v in zip(b, t))

    options = {
        t: {b for b in todo if fits(b, t) or (a == a[::-1] and fits(b[::-1], t))}
        for t in words
        if t.count(5) == fives
    }
    count = len(todo)
    selected = cover(a, todo, options)
    assert not todo and all(joint(s)[0] <= limit for s in selected)
    return count, selected


def generate(masks):
    words = []
    for d in (9, 10, 11):
        total = 0
        for a in masks:
            count, group = receivers(d, a)
            total += count
            words.extend(group)
            print(d, "".join(map(str, a)), count, len(group))
        print("ordered candidates", d, total, flush=True)
    return words


def verify(words, reports):
    ranks, spokes, sweeps = Counter(), Counter(), Counter()
    for i, (s, row) in enumerate(zip(words, reports, strict=True)):
        d = len(s) - 3
        n, adj = joint(s)
        j, r, initial, left, code = row
        assert i == j and r == n and initial > 0 and code > 0, (s, row)
        if code >= OFFSET:
            v, u = divmod(code - OFFSET, 64)
            assert 0 < left <= initial and v in (0, 1) and u in adj[n + v]
            spokes[d] += 1
            print("missing spoke", "".join(map(str, s)), row, (n + v, u))
        else:
            assert not left
            ranks[d] += 1
            sweeps[d] = max(sweeps[d], code)
    print("degree, complete rankings, missing spokes, maximum sweeps")
    for d in (9, 10, 11):
        print(d, ranks[d], spokes[d], sweeps[d])


def odd_runs(exe):
    # The high neighbour is last. In the first two masks the five
    # at index 1 is private. Both of its outside tips are low.
    patches = []
    for mask in ("655555667", "6555556567", "5655555657"):
        n, g, link = star(parse(mask))
        if mask.startswith("6"):
            tips = {v: 2 for v in g[link[1]] if v < n}
            assert len(tips) == 2 and all(len(g[v]) == 2 for v in tips)
            assert max(tips) == min(tips) + 1
            n, g = expose(n, g, tips)
            assert len(g[-1]) == len(g[-2]) == 6
        patches.append((n, g))
    data = "".join(encode(i, *patch, 1) for i, patch in enumerate(patches))
    res = run([exe], input=data, capture_output=True, check=True, text=True)
    rows = sorted(tuple(map(int, x.split())) for x in res.stdout.splitlines())
    for i, (patch, row) in enumerate(zip(patches, rows, strict=True)):
        j, r, initial, left, code = row
        assert j == i and r == patch[0] and initial > 0 and left == 0 and 0 < code < OFFSET
        print("odd run", row, flush=True)


def check():
    with TemporaryDirectory() as name:
        tmp = Path(name)
        words = generate(senders(tmp))
        src = Path(__file__).with_name("check_kempe_subsets.cpp")
        exe = tmp / "subsets"
        run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
        odd_runs(exe)
        data = "".join(encode(i, *joint(s), 2) for i, s in enumerate(words))
        result = run([exe], input=data, capture_output=True, check=True, text=True)
    reports = sorted(tuple(map(int, x.split())) for x in result.stdout.splitlines())
    verify(words, reports)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
