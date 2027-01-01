"""A middle receipt through a six at the sender. CPython 3.12 and g++ 13.3."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_continuation import low_third, marked_sides, paired, zero_sides
from check_kempe_flow import star
from check_kempe_paths import degrees, share
from check_kempe_pentagon import delete
from check_kempe_transfer import checker


def add_arm(n, g, centre, arm):
    # The centre has just three earlier contacts, including its two tips.
    # The four exclusive positions have no cross-edges to earlier deletions.
    assert 0 < centre < n - 1 and len(g[centre]) == 3
    n, g = delete(n, g, {centre: 7})
    positions = range(centre - 1, centre + 3)
    assert [len(g[i]) for i in positions] == [2, 1, 1, 2]
    selected = {i: d for i, d in zip(positions, arm, strict=True) if d < 7}
    return delete(n, g, selected)


def one_six(sides, solve):
    # y = Z,a,X,b,T,c,d with a five and b six.
    # X = y,b,U,k,V,e,a with e five. The outside tip of aZ is s4.
    # If s4 is five the pair rule removes it and Z together.
    arms = sorted({degrees(u) for u in sides if u[0] == 6 and share(u) > 0})
    assert len(arms) == 34
    tests = {}
    for u in arms:
        for d, c in ((5, 6), (6, 5)):
            w = (6, 7, u[5], 7, 5, 5, 7, d, c, 7)
            n, g = paired(w)
            (centre,) = (i for i in g[n] if i < n and n + 2 in g[i] and n + 3 in g[i])
            assert g[centre] == {n, n + 2, n + 3}
            tests['five', u, d] = add_arm(n, g, centre, u[1:5])
    wins = solve(tests)
    assert wins == tests.keys(), tests.keys() - wins

    # Otherwise use Z,y. The Z side starts at d and ends at a.
    # At A use p>0. A possible half receipt from J0 requires a side there.
    checks = {}
    for s in sides:
        if s[5] == 5 and s[4] >= 6 and share(s) > 0:
            checks[s] = share(s)
    for s in zero_sides():
        if s[5] == 5 and s[4] >= 6:
            assert s not in checks
            checks[s] = 1

    def word(s):
        return degrees(s) + (7, 6, 7, 11 - s[0])

    # The next five past a along X is e. If the pair deletion fails,
    # force beta at d. This cancels one unit or contradicts a private mark.
    pairs = {('pair', word(s)): paired(word(s)) for s in checks}
    wins = solve(pairs)
    remaining = {}
    for s, amount in checks.items():
        w = word(s)
        if ('pair', w) in wins:
            continue
        assert w[0] == 5 and w[1] < 7
        assert s[1] == 4 or amount <= 2
        remaining['beta', w] = low_third(w)
    wins = solve(remaining)
    assert wins == remaining.keys(), remaining.keys() - wins


def two_sixes(sides, solve):
    # Z,y, then T with its arm read b to c, then X,e.
    z_sides = sorted({degrees(s) for s in sides if s[0] == 6 and s[5] == 5 and share(s) >= 2})
    t_sides = sorted({degrees(t) for t in sides if t[0] == t[5] == 6 and share(t) >= 2})
    assert len(z_sides) == len(t_sides) == 7
    tests = {}
    for s in z_sides:
        w = s + (7, 6, 7, 6)
        for t in t_sides:
            n, g, link = star(w, True)
            assert g[link[8]] == {n + 1, link[7], link[9]}
            n, g = add_arm(n, g, link[8], t[4:0:-1])
            a = n + 2 + sum(i < 7 for i in s[:5])
            (x,) = (i for i in g[a] & g[n + 1] if i < n)
            assert g[x] == {n + 1, a, a + 1}
            e = (x - 1) % n
            assert g[e] == ({a, a - 1} if s[4] < 7 else {a})
            tests['two sixes', s, t] = delete(n, g, {x: 7, e: 5})
    wins = solve(tests)
    assert wins == tests.keys(), tests.keys() - wins


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    with TemporaryDirectory() as name:
        tmp = Path(name)
        sides = marked_sides(tmp)
        assert len(sides) == 202
        exe = tmp / 'subsets'
        src = Path(__file__).with_name('check_kempe_subsets.cpp')
        run(['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp', src, '-o', exe],
            check=True)
        solve, report = checker(exe)
        one_six(sides, solve)
        two_sixes(sides, solve)
        report()
