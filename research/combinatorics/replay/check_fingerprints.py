"""Construct, read and certify two ternary 4-frameproof codes. Python 3.10+."""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path
from random import Random

DATA = Path(__file__).resolve().parents[1] / "data"
# Each pair of lists gives the positions of symbols 1 and 2, starting at zero.
SEEDS = (
    ((0,), (2, 4, 18, 24)),
    ((0, 15, 19, 26), (13,)),
    ((0, 18), (3, 6, 7)),
    ((0, 25), (9, 17, 26)),
    ((0, 3, 13), (8, 23)),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def balanced_deletions(marks):
    """Anchor a deleted row of the earliest affected orbit by translation."""
    def extend(deleted, used, left):
        need = 7 - len(deleted)
        if len(left) < need or len({i for i, t in used}) + 5*need < 27:
            return
        if not need:
            yield deleted
            return
        for k, i in enumerate(left):
            more = [j for j in left[k+1:] if marks[j].isdisjoint(marks[i])]
            yield from extend(deleted + (i,), used | marks[i], more)

    for a in range(0, 135, 27):
        left = [j for j in range(a+1, 135) if marks[j].isdisjoint(marks[a])]
        yield from extend((a,), marks[a], left)


def score(marks, deleted):
    """Sum of inverse fourth roots for covering at least four of the five marks."""
    kept = [row for i, row in enumerate(marks) if i not in deleted]
    count = Counter(x for row in kept for x in row)
    total = score_floor = 0
    for row in kept:
        a, b, c, d, e = (count[x]-1 for x in row)
        hits = a*b*c*d + e*(a*b*c + a*b*d + a*c*d + b*c*d)
        total += hits
        # Ordered choices with replacement, including the target.
        bad = 128**4 - 127**4 + 24*hits
        score_floor += isqrt(isqrt(10**64 // bad))
    return score_floor, total


def packed():
    marks = [frozenset(((i+k) % 27, t) for t, pos in enumerate(seed, 1)
                       for i in pos) for seed in SEEDS for k in range(27)]
    require(all(len(row) == len(dict(row)) == 5 for row in marks), "invalid mark coordinates")
    overlap = Counter(len(x & y) for x, y in combinations(marks, 2))
    require(overlap == {0: 5157, 1: 3888}, "cyclic packing failed")
    trials = [(score(marks, r), r) for r in balanced_deletions(marks)]
    require(len(trials) == 63, "unexpected deletion count")
    (best, hits), drop = min(trials, key=lambda x: (-x[0][0], x[1]))
    require(drop == (0, 1, 59, 92, 98, 105, 121), "deletion choice changed")
    require(hits == min(s[1] for s, r in trials) == 8958060, "near covers changed")
    # All other candidates either translate this one or have disjoint score bounds.
    for (value, _), other in trials:
        shifted = tuple(sorted(27*(i//27) + (i+1) % 27 for i in other))
        require(other == drop or shifted == drop or value + 128 < best, "score tie")
    kept = [dict(row) for k, row in enumerate(marks) if k not in drop]
    return [tuple(row.get(i, 0) for i in range(27)) for row in kept]


def weighted_type(tilt=True):
    """Modal grouped counts for the tilted common law on 16 four-trit blocks."""
    # Draw four positions without replacement from 10 marked among 38.
    # After choosing the locations, mark labels are independent fair choices.
    def mass(h):
        return 12*comb(10, h)*comb(28, 4-h)*2**(4-h) // comb(4, h)

    u = {z: mass(4-z.count(0)) for z in product(range(3), repeat=4)}
    require(sum(u.values()) == 12*16*comb(38, 4), "block normalization")
    weights = []
    for h in range(5):
        z = (1,)*h + (0,)*(4-h)
        # Inclusion-exclusion over target positions missed by every draw.
        bad = 0
        for mask in product((0, 1), repeat=4):
            missed = sum(t for x, t in u.items()
                         if all(not b or i != j for b, i, j in zip(mask, x, z)))
            bad += (-1)**sum(mask) * missed**4
        # Compare fourth powers to avoid rounding r_h proportional to u_h D_h^(-1/4).
        weights.append(Fraction((comb(4, h)*2**h*mass(h))**4, bad if tilt else 1))
    counts = [0]*5
    for _ in range(16):
        h = max(range(5), key=lambda i: weights[i] / (counts[i]+1)**4)
        counts[h] += 1
    require(counts == ([3, 7, 5, 1, 0] if tilt else [5, 7, 4, 0, 0]), "unexpected mode")
    return counts


def orbit(counts, trial):
    rng = Random(trial)
    profile = [h for h, n in enumerate(counts) for _ in range(n)]
    rng.shuffle(profile)
    seed = []
    for h in profile:
        block = [rng.choice([1, 2]) for _ in range(h)] + [0]*(4-h)
        rng.shuffle(block)
        seed.extend(block)
    rows = []
    for a, b, flip in product(range(16), range(4), range(2)):
        rotated = [seed[4*((i+a) % 16) + (j+b) % 4]
                   for i in range(16) for j in range(4)]
        rows.append(tuple(3-t if flip and t else t for t in rotated))
    return rows


def weighted():
    rows = orbit(weighted_type(), 128)
    require("".join(map(str, rows[0])) ==
            "0000001020002200100200012020120020100000112000000010000110000020",
            "random generator differs from the CPython 3.12 sample")
    return rows


def header(n):
    return ["recipient_id"] + [f"t{i:02}" for i in range(1, n+1)]


def write_csv(path, rows):
    with path.open("x", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header(len(rows[0])))
        for i, row in enumerate(rows, 1):
            writer.writerow([i, *row])


def read_csv(path, n):
    with path.open(encoding="ascii", newline="") as stream:
        data = csv.reader(stream)
        require(next(data, None) == header(n), f"bad header in {path}")
        rows = []
        for i, fields in enumerate(data, 1):
            require(len(fields) == n+1 and fields[0] == str(i) and
                    set(fields[1:]) <= {"0", "1", "2"}, f"bad row {i}")
            rows.append(tuple(map(int, fields[1:])))
    require(len(rows) == len(set(rows)) == 128, "expected 128 distinct words")
    return rows


def mismatch(x, z):
    return sum((a != b) << j for j, (a, b) in enumerate(zip(x, z)))


def certify(rows):
    n = len(rows[0])
    if n == 27:
        require(all(r.count(0) == 22 for r in rows), "weight changed")
        shared = Counter(sum(a == b != 0 for a, b in zip(x, y))
                         for x, y in combinations(rows, 2))
        require(shared == {0: 4647, 1: 3481}, "matching marks")
        loads = Counter(tuple(c.count(t) for t in range(3)) for c in zip(*rows))
        require(loads == {(104, 12, 12): 14, (104, 11, 13): 5, (105, 11, 12): 8},
                "position load")
        coalition, missing = (3, 6, 7, 15), 3
        # Two disjoint pairs can both output the all-zero word.
        for i, j in [(2, 3), (4, 5)]:
            require(all(0 in t for t in zip(rows[i-1], rows[j-1])), "pair example")
    else:
        require(is_frameproof(rows), "covered orbit target")
        coalition, missing = (29, 33, 54, 122), 43
    absent = [j for j, t in enumerate(rows[0], 1)
              if all(rows[k-1][j-1] != t for k in coalition)]
    require(absent == [missing], "one-position example")
    print(f"{n} trits: 128 words, minimum separation 1. "
          f"Against row 1, {coalition} miss only t{missing:02}.", flush=True)


def exhaustive(rows):
    """All coalitions, with every outsider tested in parallel. No design assumptions."""
    width = len(rows[0]) + 1
    low = sum(1 << (i*width) for i in range(len(rows)))
    guard = low << (width-1)
    # Each lane contains the positions where this member differs from the target.
    packed_masks = [sum(mismatch(x, z) << (j*width) for j, z in enumerate(rows))
                    for x in rows]
    count = 0
    for i, j, k in combinations(range(len(rows)-1), 3):
        triple = packed_masks[i] & packed_masks[j] & packed_masks[k]
        for m in packed_masks[k+1:]:
            absent = triple & m
            # A guard survives subtraction exactly in lanes with a missing symbol.
            ok = ((absent | guard) - low) & guard
            if ok.bit_count() != len(rows)-4:
                raise ValueError(f"failure in coalition #{count+1}")
            count += 1
    require(count == comb(128, 4), "coalition enumeration incomplete")
    print(f"  {count:,} coalitions, {count*124:,} outsider tests, zero violations.",
          flush=True)


def is_frameproof(rows):
    """Orbit test. Can two pairs jointly supply every symbol in row 1?"""
    target = rows[0]
    others = rows[1:]
    misses = [mismatch(x, target) for x in others]
    n = len(others)
    full = (1 << (n*n))-1
    allowed = []
    for j, t in enumerate(target):
        # Bit n*i+k means that member i or k supplies target[j].
        lose = sum((x[j] != t) << i for i, x in enumerate(others))
        fail = sum(lose << (i*n) for i, x in enumerate(others) if x[j] != t)
        allowed.append(full ^ fail)
    for left in sorted({a & b for a, b in combinations(misses, 2)}, key=int.bit_count):
        possible = full
        while possible and left:
            bit = left & -left
            possible &= allowed[bit.bit_length()-1]
            left -= bit
        if possible:
            return False
    return True


def comparison():
    profiles = [weighted_type(tilt) for tilt in (True, False)]
    outcomes = Counter(tuple(is_frameproof(orbit(profile, i)) for profile in profiles)
                       for i in range(256))
    require(outcomes == {(True, True): 148, (True, False): 44,
                         (False, True): 48, (False, False): 16}, "orbit comparison")
    print("256 paired seeds: 148 both, 44 weighted only, 48 control only, 16 neither.")


def constant_weight_failure(n, w):
    """One indexed target and four independent coalition draws, all of weight w."""
    count = 0
    for j in range(min(n-w, w)+1):
        for i in range(w+1):
            avoid = sum(comb(i, k)*comb(n-i-j, w-j-k)*2**(w-k)
                        for k in range(min(w-j, i)+1))
            count += (-1)**(i+j)*comb(w, i)*comb(n-w, j)*avoid**4
    return Fraction(count, (comb(n, w)*2**w)**4)


def benchmarks():
    # Forbes, arXiv:2202.13911v2, Theorem 3.1, type 4^12 8^1.
    bases = [(0, 1, 3, 11, 32), (0, 4, 9, 34, 48), (0, 6, 26, 41, 51)]
    blocks = [{(x+j) % 48 if x < 48 else 48 + (x+j) % 8 for x in base}
              for base in bases for j in range(48)]
    def group(x):
        return x % 12 if x < 48 else 12
    pairs = Counter(pair for block in blocks for pair in combinations(sorted(block), 2))
    require(len(blocks) == 144 and all(len(b) == 5 for b in blocks), "Forbes blocks")
    require(all(pairs[i, j] == (group(i) != group(j))
                for i, j in combinations(range(56), 2)), "Forbes pairs")
    # Pair points within groups to obtain 28 ternary coordinates.
    print("Forbes conversion: 144 words of length 28.")

    def threshold(p):
        return next(n for n in range(1, 101) if 5*comb(160, 4)*p**n <= 1)
    require(threshold(Fraction(513, 625)) == 95, "Dalai et al. threshold")
    require(threshold(Fraction(65, 81)) == 85, "uniform threshold")
    # Among K independent samples a failure count below K-127 suffices.
    factor = 158*comb(157, 4)
    for n, w, lower, upper in [(77, 24, 3213, 3214), (78, 24, 2518, 2519)]:
        prob, weight = min((constant_weight_failure(n, k), k) for k in range(n+1))
        require(weight == w and lower < 100*factor*prob < upper, "deletion trial")
    print("Independent thresholds 95 and 85. Weight 24 at length 78 suffices.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="repeat the paired trials and test all coalitions directly")
    parser.add_argument("--export", type=Path, help="write fresh CSVs to a new directory")
    parser.add_argument("--lookup", metavar="TRITS", help="exact match in the 27-trit CSV")
    args = parser.parse_args()
    if args.lookup is not None:
        if len(args.lookup) != 27 or not set(args.lookup) <= {"0", "1", "2"}:
            parser.error("provide exactly 27 trits from 0, 1, 2")
        if args.all or args.export:
            parser.error("run --lookup separately")
        rows = read_csv(DATA / "fingerprints27.csv", 27)
        require(rows == packed(), "unexpected codebook")
        word = tuple(map(int, args.lookup))
        print(f"Exact match for recipient {rows.index(word)+1}" if word in rows
              else "No exact match. No attribution.")
        return
    benchmarks()
    if args.all:
        comparison()
    folder = args.export or DATA
    if args.export:
        folder.mkdir(parents=True, exist_ok=False)
    for n, build in [(27, packed), (64, weighted)]:
        expected = build()
        path = folder / f"fingerprints{n}.csv"
        if args.export:
            write_csv(path, expected)
        rows = read_csv(path, n)
        require(rows == expected, f"{path} differs from construction")
        certify(rows)
        if args.all:
            exhaustive(rows)


if __name__ == "__main__":
    main()
