"""Isolated receipts for KEMPE_CORNERS at three high neighbours, in half-units."""

from itertools import product

from check_kempe_chain import extend
from check_kempe_continuation import low_third, paired, zero_sides
from check_kempe_flow import star
from check_kempe_gaps import DEBIT, DIRECT, fits
from check_kempe_paths import degrees, share
from check_kempe_receipt import add_arm


def assignments(sides):
    for s in sides:
        yield "A", s, share(s)
    for s in zero_sides():
        yield "path or mark", s, 1
    s = (5, 7, 5, 7, 5, 6)
    for t in (s, s[::-1]):
        yield "opposite", t, 1
    for v in (5, 6):
        yield "compulsory", (5, v, 7, 5, 7, 5), 2


def cases(sides):
    # At K=4 with no receipt use the separate transfer in the proof.
    for tag, s, p in assignments(sides):
        a, c = s[0], s[5]
        for b, d in product((5, 6), repeat=2):
            if (a, b) > (c, d) or tag == "compulsory":
                continue
            if p > 2 and min(b, d) < 6:
                continue
            k = (a, b, c, d).count(5)
            bound = 2 if tag != "A" and k >= 3 else 0
            need = 2 * (k - 2) + p - bound
            if need > 0:
                yield tag, s + (d, 7, 7, b), need
        for b, g in product((4, 5, 6), (5, 6)):
            if b == 4 and max(a, g) < 6:
                continue
            if tag == "compulsory" and b != 6:
                continue
            if p > 2 and min(b, g) < 6:
                continue
            k = (a, b, g).count(5) + 2 * (b == 4)
            if tag == "A":
                bound = (k == 3) - (s[4:] == (7, 5))
            else:
                bound = 2 if k >= 3 else 0
            need = 2 * (k - 2) + p - bound
            if need > 0:
                yield tag, s + (7, 7, g, b), need


def short_masks(data, solve):
    # Reuse the gap masks. Here either centre can be put first.
    direct = DIRECT + (
        "5775667775", "6557765777", "5577755777", "5756665777", "6665765777",
        "6577565777", "5775565777", "5777565775", "5657767756",
    )
    debit = DEBIT + ("5577757776", "5577567776", "5657757776", "5577765776")
    tests = {}
    for m in direct:
        tests["short", m] = star(tuple(map(int, m)), True)[:2]
    for m in debit:
        tests["short debit", m] = low_third(tuple(map(int, m)))
    assert solve(tests) == tests.keys()
    for tag, w, need in data:
        reflected = w[5::-1] + w[:5:-1]
        if not any(
            fits(t, m, need, b)
            for u in (w, reflected) for t in (u, u[5:] + u[:5])
            for b, group in ((False, direct), (True, debit)) for m in group
        ):
            yield tag, w, need


def reduce_cases(data, solve):
    direct = {("direct", degrees(w)): star(degrees(w), True)[:2] for tag, w, need in data}
    ruled = solve(direct)
    live = [(tag, w, need) for tag, w, need in data if ("direct", degrees(w)) not in ruled]
    tests = {}
    for tag, w, need in live:
        for i in (0, 5):
            u = degrees(w[i:] + w[:i])
            if u[0] == 5 and max(u[1], u[9]) < 7:
                tests["debit", u] = low_third(u)
    debits = solve(tests)
    more = []
    for tag, w, need in live:
        for i in (0, 5):
            u = degrees(w[i:] + w[:i])
            if ("debit", u) in debits:
                need -= 2
                if 4 in (w[i - 1], w[i + 1]):
                    need = 0
        if need > 0:
            more.append((tag, w))

    tests, groups = {}, {}
    for tag, w in more:
        assert star(degrees(w), True)[0] <= 15
        for i, v in enumerate(w):
            if v == 4:
                group = {("private", degrees(w), i, j): p for j, p in enumerate(extend(degrees(w), i))}
                assert group
                groups[w, i] = group.keys()
                tests.update(group)
    won = solve(tests)
    blocked = {w for (w, i), group in groups.items() if group <= won}
    return [(tag, w) for tag, w in more if w not in blocked]


def isolated(sides, solve):
    data = list(cases(sides))
    print("isolated candidates", len(data))
    data = list(short_masks(data, solve))
    print("outside short masks", len(data))
    tests = {}
    for tag, w in reduce_cases(data, solve):
        print(tag, "".join(map(str, w)))
        if w[0] == 6:
            w = w[5::-1] + w[:5:-1]
        if tag == "opposite":
            assert w[:6] == (5, 7, 5, 7, 5, 6)
            tests[tag, degrees(w)] = paired(degrees(w[5:] + w[:5]))
        else:
            assert tag == "path or mark" and w[:2] == (5, 5) and w[4:6] == (7, 6)
            n, g, link = star(degrees(w), True)
            options = [u for u in sides if u[0] == 6 and u[5] == w[3] and share(u) > 0]
            assert options
            for u in options:
                tests["start", degrees(w), degrees(u)] = add_arm(n, g, link[4], degrees(u)[4:0:-1])
    assert solve(tests) == tests.keys()
