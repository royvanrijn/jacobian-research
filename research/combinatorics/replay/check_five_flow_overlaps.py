"""Exact integer checks of the overlap proof and its cut sum table (Python 3)."""
from itertools import combinations
from pathlib import Path


LABELS = set("0123456789ABCDEF")
MARKS = set("3569AC")
TEST = {str(b): {x for x in LABELS if int(x, 16) & b} for b in (1, 2, 4, 8)}
FACE = dict(I=set("159D"), J=set("89AB"), K=set("4567"), L=set("26AE"))
DIFF = dict(U=FACE["I"] - FACE["J"], V=FACE["J"] - FACE["I"])
REMAINDERS = [set("048C"), set("37BF")]


def check_geometry():
    assert DIFF == dict(U=set("15D"), V=set("8AB"))
    for s in TEST.values():
        half = s if "6" in s else LABELS - s
        face, = (a for a in FACE.values() if a <= half)
        if face == FACE["L"]:
            assert half - face in REMAINDERS
        else:
            assert face == FACE["K"]
            assert half - face in (set("0123"), set("CDEF"))
    # Swapping the bits 4 and 8, and reversing the bit order.
    images = []
    for p in [(1, 2, 8, 4), (8, 4, 2, 1)]:
        def transform(x):
            return format(sum(a for i, a in enumerate(p) if int(x, 16) & (1 << i)), "X")
        assert {transform(x) for x in "3C"} == set("3C")
        names = {frozenset(s): k for k, s in FACE.items()}
        images.append("".join(names[frozenset(map(transform, s))] for s in FACE.values()))
    assert images == ["IKJL", "JILK"]
    neighbors = {format(9 ^ i, "X") for i in (1, 2, 4, 8)}
    assert neighbors == set("18BD")
    for d in (3, 12):
        # A tip at d can reach 9 only with sign mask 6.
        for sign in (5, 10, 6, 9):
            possible = {x for x in range(16) if not ((x ^ d) & (sign ^ d))}
            if 9 in possible:
                assert sign == 6 and possible - {9, d} <= {int(x, 16) for x in neighbors}


def cases(group):
    if group == "25":
        required = ["1D", "89B", "08C", "3BF", "013", "CDF"]
        optional = []
    else:
        required = ["5", "89B" if group == "35" else "8B"]
        optional = ["08C", "3BF"]
    pool = sorted(set("".join(required + optional)))
    for k in range(len(pool) + 1):
        for xs in combinations(pool, k):
            b = set(xs)
            if not all(set(s) & b for s in required):
                continue
            if all(any(set(s) & b == {x} for s in required + optional) for x in xs):
                yield "".join(xs)


def separated(s, x, y):
    return int((x in s) != (y in s))


def verify(group, code, left, right, extra):
    b = set(code)
    active = LABELS - (set("247E") if group == "25" else set("2E"))
    fixed = {**TEST, **FACE, **DIFF, "6": {"6"}, "A": {"A"}}
    value = {**dict.fromkeys(TEST, 11), **dict.fromkeys(FACE, 10), "6": 5, "A": 5,
             "U": 9 if group[1] == "5" else 11, "V": 11 if group[1] == "5" else 9}

    def missing(a):
        return group != "25" and any(a <= s and not b & s for s in REMAINDERS)

    lower = 0
    sums = []
    for word in left:
        if word in FACE:
            sums.append(FACE[word])
            lower += 10
        elif word.startswith("+"):
            a = set(word[1:])
            assert a in REMAINDERS and missing(a)
            sums.extend({x} for x in a)
            lower += 27
        else:
            a = set(word)
            assert a <= active and 1 <= len(a) <= 3
            sums.append(a)
            if word == "9" and group == "25":
                lower += 9
            elif a & b:
                k = len(a & MARKS)
                improved = (k == 1 and a & set("569A") and group[1] not in a
                            and (group != "25" or (a & b) - MARKS))
                lower += 11 if improved else 10 - k % 2
            else:
                assert len(a) == 1 and (a <= MARKS or missing(a))
                lower += 5 if a <= MARKS else 4
    margin = lower + extra - sum(value[s] for s in right)
    assert margin > 0, (group, code, margin)
    count = 0
    for x, y in combinations(sorted(active), 2):
        cost = sum(separated(fixed[s], x, y) for s in right)
        used = sum(separated(s, x, y) for s in sums)
        assert cost >= used + extra * ((x, y) == ("3", "C")), (group, code, x, y)
        count += 1
    return count, margin


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_geometry()
    proof = (Path(__file__).resolve().parents[1] / "FIVE_FLOW_OVERLAPS.md").read_text()
    table = proof.split("<!-- start overlap inequalities -->")[1].split("<!-- end overlap inequalities -->")[0]
    need = {(g, c) for g in ("25", "35", "3A") for c in cases(g)}
    seen = set()
    count = 0
    margins = []
    for row in table.strip().splitlines()[2:]:
        g, codes, left, right, extra = (v.strip() for v in row.strip("|").split("|"))
        assert extra in ("0", "1")
        for code in codes.split():
            assert (g, code) in need - seen, (g, code)
            seen.add((g, code))
            size, margin = verify(g, code, left.split(), right.split(), int(extra))
            count += size
            margins.append(margin)
    assert need == seen, need - seen
    print(f"{len(need)} cases, {count} coefficient checks, minimum margin {min(margins)}")


if __name__ == "__main__":
    main()
