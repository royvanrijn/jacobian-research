"""Exact checks for FIVE_FLOW_NINE.md. Run from the repository root with Python 3."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def walk_bound(h, k):
    alpha = Fraction(3 * (h - k), 3 * h - k)

    def interpolate(t):
        j = int(t)
        return 2**j * (1 + t - j)

    return 1 + Fraction(3 * h - k, h) * sum(interpolate(i * alpha) for i in range(4))


def check_walks():
    # Order strictly greater than boundary. The last row starts at k+4.
    for k, first, limit in [(7, 9, 37), (8, 10, 36), (9, 11, 33),
                            (10, 12, 30), (11, 15, 25)]:
        for h in range(first, limit, 2):
            if (h, k) == (15, 11):
                assert walk_bound(h, k) == 15
                assert 3 * Fraction(3 * (h - k), 3 * h - k) > 1
            else:
                assert walk_bound(h, k) > h, (h, k)
        assert walk_bound(limit, k) <= limit


LABELS = set("0123456789ABCDEF")
MARKS = set("3569AC")
ACTIVE = LABELS - set("2E")
CANDIDATES = ACTIVE - set("467A")
BITS = (1, 2, 4, 8)
SIDES = {str(b): {x for x in LABELS if int(x, 16) & b} for b in BITS}
SPECIAL = {"159D", "89AB", "4567", "26AE"}
REMAINDERS = [set("048C"), set("37BF")]


def check_faces():
    # Take the differences for the two pairs of tests agreeing on 3.
    faces = set()
    for i, j in (("1", "2"), ("4", "8")):
        for x, y in ((i, j), (j, i)):
            faces.add("".join(sorted(SIDES[x] - SIDES[y])))
    assert faces == SPECIAL
    for side in SIDES.values():
        for half in (side, LABELS - side):
            face, = (set(s) for s in faces if set(s) <= half)
            residual = half - face
            assert len(residual & MARKS) == 1
            if "6" in half:
                assert residual & set("247E")
                if face == set("26AE"):
                    assert residual in REMAINDERS


def minimal_sets():
    def covers(b):
        return all(s & b and b - s for s in SIDES.values())

    for k in range(1, len(CANDIDATES) + 1):
        for labels in combinations(sorted(CANDIDATES), k):
            b = set(labels)
            if covers(b):
                if "9" in b and all(not covers(b - {x}) for x in b - {"9"}):
                    yield labels
            elif {"5", "9"} <= b:
                # Preserve all the bit values that occur, fixing 5 and 9.
                if all(any(s & b == {x} for s in REMAINDERS) for x in b - {"5", "9"}):
                    yield labels


def crosses(uv, shore):
    u, v = uv
    return int((u in shore) != (v in shore))


def verify(b, left, right, surplus):
    # All coefficients are nonnegative. Only the edge between 3 and C
    # has a prescribed positive multiplicity.
    def lower(word):
        a = set(word)
        if word in SPECIAL:
            return 10
        assert 1 <= len(a) <= 3 and a <= ACTIVE
        if a & b:
            return 10 - len(a & MARKS) % 2
        assert len(a) == 1
        if a <= MARKS:
            return 5
        assert {"5", "9"} <= b and any(a <= s and not b & s for s in REMAINDERS)
        return 4

    assert all(s in SIDES or s in SPECIAL for s in right)
    upper = [SIDES.get(s, set(s)) for s in right]
    for uv in combinations(sorted(ACTIVE), 2):
        cap = sum(crosses(uv, s) for s in upper)
        used = sum(crosses(uv, s) for s in left)
        assert cap - used >= surplus * (uv == ("3", "C")), (b, uv)
    low = sum(lower(s) for s in left) + surplus
    high = sum(11 if s in SIDES else 10 for s in right)
    assert low > high, (b, low, high)
    return low - high


def check_table():
    text = (Path(__file__).resolve().parents[1] / "FIVE_FLOW_NINE.md").read_text()
    table = text.split("<!-- begin cut sums -->")[1].split("<!-- end cut sums -->")[0]
    required = {"".join(labels) for labels in minimal_sets()}
    assert len(required) == 25
    seen = set()
    margins = []
    for line in table.strip().splitlines()[2:]:
        cases, left, right, surplus = (c.strip() for c in line.strip("|").split("|"))
        assert surplus in ("0", "1", "5")
        for code in cases.split():
            assert code in required and code not in seen
            seen.add(code)
            margins.append(verify(set(code), left.split(), right.split(), int(surplus)))
    assert seen == required
    print(f"{len(seen)} cases, {len(seen) * 91} coefficient tests, minimum margin {min(margins)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_walks()
    check_faces()
    check_table()
