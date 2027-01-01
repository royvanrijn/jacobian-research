"""Integer checks for the eighteen cases in FIVE_FLOW_DIRECT_NINE.md."""
from itertools import combinations, product
from pathlib import Path


LABELS = set("0123456789ABCDEF")
T = set("3569AC")
TEST = {str(b): {x for x in LABELS if int(x, 16) & b} for b in (1, 2, 4, 8)}
FACE = dict(I=set("159D"), J=set("89AB"), K=set("4567"), L=set("26AE"))
NOTE = Path(__file__).resolve().parents[1] / "FIVE_FLOW_DIRECT_NINE.md"


def dist(i, j):
    return (int(i, 16) ^ int(j, 16)).bit_count()


def reachable(i, sign):
    return {j for j in LABELS if dist(i, j) + dist(i, sign) == dist(j, sign)}


def interval(t, p):
    return {j for j in LABELS if dist(t, j) + dist(j, p) == dist(t, p)}


def geometry():
    assert FACE["I"] == TEST["1"] - TEST["2"]
    assert FACE["L"] == TEST["2"] - TEST["1"]
    assert FACE["K"] == TEST["4"] - TEST["8"]
    assert FACE["J"] == TEST["8"] - TEST["4"]

    def reverse(x):
        return format(int(format(int(x, 16), "04b")[::-1], 2), "X")

    for pair in ("3C", "5A", "96"):
        assert set(map(reverse, pair)) == set(pair)
    assert reverse("9") == "9"
    for src, dst in zip("IJKL", "JILK"):
        assert set(map(reverse, FACE[src])) == FACE[dst]
    assert reachable("9", "6") == {"9"}
    for t, p in product("3C", "5A96"):
        box = interval(t, p)
        assert len(box) == 4 and box & T == {t, p}
        for s in "5A96":
            if p in reachable(t, s):
                assert reachable(t, s) == box
    for p in "5A":
        x, y = [face for face in FACE.values() if p in face]
        assert x & y == {p}
        assert {frozenset(reachable(p, s)) for s in "96"} == {
            frozenset(x), frozenset(y)
        }
        assert reachable(p, "A" if p == "5" else "5") == {p}


def attachments():
    # One bit per tip chooses its target set. Include a possible mark
    # edge to neither set. A nine-cut admits no double at one vertex.
    for cost in (5, 7):
        assert 10 - cost + 2 * ((cost - 1) // 2) == 9
        for a, b, m in product(range(2), range(2), range(3)):
            # At seven, assume an N link. Its ends add one to each side.
            received = [2 * ((a == i) + (b == i)) + (m == i) + (cost == 7)
                        for i in range(2)]
            assert sum(received) == cost - (m == 2)
            assert any(10 - cost + 2 * r < 9 + (i in (a, b))
                       for i, r in enumerate(received))


def potential():
    def g(i):
        return max(-1, min(1, 2 - dist(i, "9")))

    middle = set("3C5A")
    assert g("9") - g("6") == 2
    for i, j in product(LABELS, repeat=2):
        charge = ((i in T) + (j in T)) if i != j else 0
        slack = dist(i, j) - charge
        assert slack >= 0
        if {i, j} == set("3C"):
            assert slack == 2
        if j not in reachable(i, "9"):
            continue
        assert i in reachable(j, "6")
        assert dist(j, "9") - dist(i, "9") == dist(i, j)
        if i != j and {i, j} & middle:
            assert len({i, j} & middle) == 1 and g(i) - g(j) == 1
        else:
            assert 0 <= g(i) - g(j) <= slack
    assert 2 - 2 * ((3 - 4) - 1) == 6 > 4 == 44 - (5 + 5 + 7 + 7 + 9 + 5) - 2


def empty(f):
    return set().union(*(FACE[x] for x in "IJKL"[f:])) - T


def cases(f):
    # Minimal choices beyond cell 9, which is always selected.
    if f == 2:
        required = [TEST["4"] - FACE["K"] - empty(f),
                    LABELS - TEST["1"] - FACE["L"] - empty(f)]
        assert required == [set("CDF"), set("08C")]
        assert 25 - 6 > 3 * 6
    elif f == 3:
        required = [FACE["K"] - FACE["L"]]
        assert 30 - 3 > 3 * 6
    else:
        assert f == 4 and 30 > 4 * 6
        required = [FACE["K"], FACE["L"]]
    pool = sorted(set.union(*required))
    for k in range(1, len(required) + 1):
        for xs in combinations(pool, k):
            chosen = set(xs)
            if all(chosen & s for s in required) and all(
                    any(chosen & s == {x} for s in required) for x in xs):
                yield "".join(sorted(chosen | {"9"}))


def terms(tokens, left, f, chosen):
    for key in tokens.split():
        if key in FACE:
            yield FACE[key], 10
        elif not left:
            if key in TEST:
                yield TEST[key], 11
            else:
                assert key in ("6", "A") and f < 4
                yield {key}, 5
        elif key == "W":
            assert f == 4
            # The bound 26 applies to the sum, irrespective of its split.
            for i, bound in zip("3C5A", (0, 0, 0, 26)):
                yield {i}, bound
        else:
            x = set(key)
            assert x <= LABELS and len(x) == len(key)
            if len(x) == 4:
                assert any(x == interval(t, p) for t, p in product("3C", "5A96"))
                yield x, 10
            elif key == "3C":
                yield x, 8
            elif x & chosen:
                assert len(x) <= 3 and len(T - x) >= 3
                yield x, 10 - len(x & T) % 2
            else:
                assert len(x) == 1 and x <= T
                yield x, 5


def main():
    geometry()
    attachments()
    potential()
    expected = {(f, b) for f in (2, 3, 4) for b in cases(f)}
    assert len(expected) == 18
    table = NOTE.read_text(encoding="utf-8").split("<!-- begin direct nine -->")[1]
    lines = table.split("<!-- end direct nine -->")[0].strip().splitlines()[2:]
    margins = []
    count = 0
    for line in lines:
        f, keys, lhs, rhs, extra = [s.strip() for s in line.strip("|").split("|")]
        f, extra = int(f), int(extra)
        assert extra >= 0
        for key in keys.split():
            expected.remove((f, key))
            a = list(terms(lhs, True, f, set(key)))
            b = list(terms(rhs, False, f, set(key)))
            margin = sum(k for _, k in a) + extra - sum(k for _, k in b)
            assert margin > 0, (key, margin)
            margins.append(margin)
            for i, j in combinations(sorted(LABELS - empty(f)), 2):
                def crossings(column):
                    return sum((i in x) != (j in x) for x, _ in column)
                assert crossings(b) - crossings(a) >= extra * ({i, j} == set("3C")), (
                    key, i, j)
                count += 1
    assert not expected and count == 1803
    print(f"{len(margins)} cases, {count} coefficients, minimum margin {min(margins)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
