"""Check the depth-18 joint payments at 257 using the six raw mask lists."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import lzma
from pathlib import Path
import sys

P = 257
Q = P**29
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
INPUT = Path(__file__).with_name("erdos404_joint_payment_indices.bin.xz")
# Layer at start, number of consecutive layers, number of masks
POOLS = ((3, 1, 2008871), (4, 1, 145355), (6, 2, 42846),
         (7, 1, 2011362), (8, 1, 145352), (10, 2, 672952))
TARGET = sum(d*P**i for i, d in enumerate((1, 2, 3, 4, 5, 0, 6, 7, 8, 9, 10, 11), 16))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def terminal_profiles():
    # The archived report includes a histogram over all parameters and
    # a separate one for zero. The first minimum is unique.
    path = INPUT.with_name("erdos404_depth18_row_histogram.txt")
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() ==
            "bf4fd4183b9c996eadb086c836ee4988e119c0cca7693310cc3e3ffc484e4050",
            "different terminal enumeration")
    histograms = []
    for line in raw.decode("ascii").splitlines():
        if line.startswith("minimum"):
            histograms.append(Counter())
        elif line[0].isdigit():
            size, count = map(int, line.split())
            histograms[-1][size] = count
    all_rows, deep = histograms
    require(all_rows.total() == P**4 and deep.total() == P**3, "terminal counts")
    require(deep <= all_rows and all_rows[141] == 1 and
            b"minimum 141 at 3060532 12 " in raw, "unique parameter")
    units = all_rows-deep
    other = units.copy()
    del other[141]
    for label, hist, expected in (
            ("unit", units, [117, 28315, 6728072, 1546609005]),
            ("unit except 12", other, [116, 28308, 6728056, 1546608978]),
            ("zero", deep, [112, 26170, 6018253, 1178760261])):
        thresholds = []
        for h in range(1, 5):
            need, total = P**(h-1), 0
            for size, count in sorted(hist.items()):
                take = min(need, count)
                total += take*size
                need -= take
            require(need == 0, "not enough rows")
            thresholds.append(P**h+1-total)
        require(thresholds == expected, label)
        print(label, thresholds)


def decode(directory):
    raw = lzma.decompress(INPUT.read_bytes())
    require(len(raw) == 115322*15, "incorrect certificate length")
    codes = [int.from_bytes(raw[i:i+15], "little") for i in range(0, len(raw), 15)]
    masks = [0]*len(codes)
    for layer, width, count in POOLS:
        with (directory / f"masks{layer}").open("rb") as src:
            pool = sorted(int(line, 16) for line in src)
        require(len(pool) == count, f"incorrect length of masks{layer}")
        size = 1 << (count-1).bit_length()
        forbidden = sum(1 << (j*P+i) for j in range(width) for i in ANCHORS)
        for k, code in enumerate(codes):
            codes[k], index = divmod(code, size)
            mask = pool[index]
            require(0 <= mask < 1 << (P*width) and not mask & forbidden,
                    f"out of range or anchor overlap in masks{layer}")
            masks[k] |= mask << ((10-layer)*P)
        del pool
    require(not any(codes), "nonzero padding")
    require(len(set(masks)) == len(masks), "duplicate joint mask")
    return masks


def values():
    # Compute in (N-12p)! units at N=2p^18. Bit zero denotes N-10p.
    a, b = 1, 0
    w = []
    for i in range(1, 10*P):
        c = 2*P**18-12*P+i
        a, b = a*c % Q, (a+b*c) % P**3
        if i >= 2*P:
            w.append((a, b))
    return w


def evaluator(weights):
    # Precompute exact eight-bit partial sums, including the last short byte.
    tables = []
    for j in range(0, len(weights), 8):
        col = [(0, 0)]
        for a, b in weights[j:j+8]:
            col += [(x+a, y+b) for x, y in col]
        tables.append(col)

    def evaluate(mask):
        a = b = 0
        for col, digit in zip(tables, mask.to_bytes(len(tables), "little"), strict=True):
            x, y = col[digit]
            a += x
            b += y
        return a % Q, b % P**3
    return evaluate


def rows(masks):
    weights = values()
    first = evaluator(weights[:4*P])
    second = evaluator(weights[4*P:])
    result = [[[] for _ in range(5)] for _ in range(P)]
    frozen = Counter()
    for mask in masks:
        later, earlier = divmod(mask, 1 << (4*P))
        a, b = first(earlier)
        c, d = second(later)
        require(a % P**20 == TARGET % P**20 and c % P**20 == 0, "wrong first four digits")
        h = a // P**20 % P
        require(h < 5 and b % P**2 == d % P**2 == 0, "carry or slope")
        full = (a+c) % Q
        z = full // P**21 % P
        require(full % P**28 == TARGET + z*P**21, "wrong matched label")
        result[z][h].append((full // P**28, (b+d) // P**2 % P))
        frozen[z, earlier] += 1
    require(max(frozen.values()) == 2, "frozen payment multiplicity")
    return result


def digits(points, v):
    seen = repeated = 0
    for a, b in points:
        bit = 1 << ((a+v*b) % P)
        repeated |= seen & bit
        seen |= bit
    return seen, seen ^ repeated


def verify(groups):
    triples = list(combinations(range(5), 3))
    limits = [[P+1, 0] for _ in range(3)]
    smallest, largest = P, 0
    equality = None
    for z, row in enumerate(groups):
        sizes = [len(g) for g in row]
        smallest, largest = min(smallest, *sizes), max(largest, *sizes)
        require(min(sizes) > 11 and 3*max(sizes) <= 2*P, "invalid triple weights")
        for v in range(P):
            seen, single = zip(*(digits(g, v) for g in row), strict=True)
            sizes1 = [x.bit_count() for x in seen]
            sizes3 = []
            for i, j, k in triples:
                a, b, c = seen[i], seen[j], seen[k]
                total = (a | b | c).bit_count()
                sizes3.append(total)
                # With a uniform carry and uniform mask within that carry,
                # a digit hit at least twice has mass >= 1/p.
                denom = 3*sizes[i]*sizes[j]*sizes[k]
                cap = denom*total
                for l, others in ((i, b | c), (j, a | c), (k, a | b)):
                    unique = (single[l] & ~others).bit_count()
                    cap -= unique*max(0, 3*sizes[l]-P)*(denom // (3*sizes[l]))
                require(cap >= 127*denom, f"clipped mass failed at {(z, v, i, j, k)}")
                if cap == 127*denom and total == 127:
                    equality = z, v, i, j, k
            all_five = (seen[0] | seen[1] | seen[2] | seen[3] | seen[4]).bit_count()
            for pair, counts in zip(limits, [sizes1, sizes3, [all_five]], strict=True):
                pair[0] = min(pair[0], min(counts))
                pair[1] = max(pair[1], max(counts))
    require((smallest, largest) == (61, 121), "group cardinalities")
    require(limits == [[48, 106], [127, 203], [181, 236]], "support extrema")
    require(equality == (240, 223, 0, 3, 4), "expected equality case")
    # Test the obstruction to a twelfth deletion with the terminal
    # cardinality and progression guarantees alone.
    z, v, *triple = equality
    digits_here = Counter((a+v*b) % P for h in triple for a, b in groups[z][h])
    require(len(digits_here) == 127 and digits_here.total() == 216 and
            Counter(digits_here.values())[1] == 70, "extremal multiplicities")
    longest = 0
    for step in range(1, P):
        for start in digits_here:
            if (start-step) % P in digits_here:
                continue
            length = 1
            while (start+length*step) % P in digits_here:
                length += 1
            longest = max(longest, length)
    require(longest == 12, "earlier progression length")
    print("masks per carry", smallest, largest)
    print("support ranges for one, three and five carries", limits)
    print("triple tests", P*P*len(triples), "minimum clipped mass 127 at", equality)


if __name__ == "__main__":
    terminal_profiles()
    verify(rows(decode(Path(sys.argv[1]))))
