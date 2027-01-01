"""Two low gaps at a seven incident with both kinds of high edge. CPython 3.12 and g++ 13.3."""

from collections import Counter
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from check_kempe_continuation import low_third, marked_sides
from check_kempe_flow import star
from check_kempe_paths import degrees, share
from check_kempe_transfer import checker

DIRECT = ("5577757775", "5777565577", "6657765577", "6557767755", "5577765577", "5755665577")
DEBIT = ("5577767775", "5677757775", "5677567775", "5577557776")


def cases(sides):
    # At Y the isolated high I is in A. The other highs form one block.
    # All amounts here are doubled. Need a debit only for totals above four.
    for a, b, c, d in product((5, 6), repeat=4):
        if (a, b) > (c, d):
            continue
        base = 2 * ((a, b, c, d).count(5) - 2)
        ends = (max(a, b) == 6) + (max(c, d) == 6)
        for s in sides:
            if s[0] != a or s[5] != c:
                continue
            if share(s) > 2 and min(b, d) < 6:
                continue
            need = share(s) + base + ends - 4
            if need > 0:
                yield "pairs", s + (d, 7, 7, b), need

    for a, b, g in ((5, 5, 5), (5, 4, 6), (6, 4, 5)):
        for s in sides:
            if s[0] != a or share(s) > 2:
                continue
            # The boundary at the far end of the triple is nonpositive.
            ends = 2 if s[4:] == (7, 5) else 1
            need = share(s) + 2 + ends - 4
            if need > 0:
                yield "triple", s + (7, 7, g, b), need


def fits(v, mask, need, debit):
    w = tuple(map(int, mask))
    x = degrees(v)
    # The common tips are exact. For an added outside neighbour
    # the two flanks must also be exact, even when both are low.
    fixed = (0, 1, 5, 9) if debit else (0, 5)
    if any(w[i] != x[i] for i in fixed):
        return False
    if debit and need > 2 and v[1] != 4 and v[9] != 4:
        return False
    return all(a <= b for a, b in zip(x, w, strict=True))


def coverage(sides):
    assert "5577757775" in DIRECT and {"5677757775", "5577767775"} <= set(DEBIT)
    counts = Counter()
    for tag, v, need in cases(sides):
        reflected = v[5::-1] + v[:5:-1]
        assert any(
            fits(u, mask, need, deb)
            for u in (v, reflected)
            for deb, group in ((False, DIRECT), (True, DEBIT))
            for mask in group
        ), (v, need)
        counts[tag] += 1
    assert counts == {"pairs": 38, "triple": 58}
    print("marked cases", counts)


def check(tmp):
    sides = marked_sides(tmp)
    assert len(sides) == 202
    coverage(sides)
    exe = tmp / "subsets"
    src = Path(__file__).with_name("check_kempe_subsets.cpp")
    run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", src, "-o", exe], check=True)
    tests = {("direct", mask): star(tuple(map(int, mask)), True)[:2] for mask in DIRECT}
    for mask in DEBIT:
        w = tuple(map(int, mask))
        assert w[0] == 5 and max(w[1], w[9]) < 7
        tests["debit", mask] = low_third(w)
    # At a triple ending with six, a positive boundary assignment
    # requires a pair of fives on the other side of that boundary.
    for i in range(1, 4):
        w = (6,) * i + (5, 5) + (7,) * (4 - i) + (6, 7, 5, 5)
        assert len(w) == 10 and w[0] == 6 and w[5] == 7
        tests["far boundary", i] = star(w, True)[:2]
    solve, report = checker(exe)
    wins = solve(tests)
    assert wins == tests.keys(), tests.keys() - wins
    report()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    with TemporaryDirectory() as name:
        check(Path(name))
