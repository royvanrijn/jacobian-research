"""Recompute the four-layer shifts for the GPU coverage test."""
from array import array
from hashlib import sha256
from pathlib import Path
import sys

P = 257
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
COUNTS = {3: 2_008_871, 4: 145_355, 7: 2_011_362, 8: 145_352}
MASKS = Path(__file__).with_name("erdos404_guard_shifts.txt")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def coefficients(layer, length):
    """Value and derivative in units of (N - 12p)! at N = 0."""
    a, b = 1, 0
    table = []
    for i in range(12*P - 1, (layer-length)*P, -1):
        a, b = -i*a % P**25, (a-i*b) % P**7
        if i <= layer*P:
            table.append((a, b))
    require(len(table) == length*P, "interval")
    return table


def decode(directory, j):
    length = 1 if j in COUNTS else 2
    table = coefficients(j, length)
    excluded = sum(1 << (i + t*P) for i in ANCHORS for t in range(length))
    cutoff = 11 + (9 if j < 7 else 5) + length-1
    # Tabulate eight adjacent decisions at a time.
    sums = []
    for i in range(0, len(table), 8):
        col = [0]
        for a, _ in table[i:i+8]:
            col += [z+a for z in col]
        sums.append(col)
    out = array("Q")
    slopes = set()
    if length == 1:
        path = directory / f"masks{j}"
    else:
        path = MASKS
    with path.open() as stream:
        for line in stream:
            if length == 2:
                key, line = line.split()
                if int(key) != j:
                    continue
            mask = int(line, 16)
            require(0 <= mask < 1 << len(table) and not mask & excluded, "exclusion")
            a = sum(col[t] for col, t in zip(sums, mask.to_bytes(len(sums), "little"), strict=True))
            z, low = divmod(a, P**cutoff)
            require(low == 0, "constant guard")
            out.append(z % P**(6-length))
            if length == 2:
                b = sum(x for i, (_, x) in enumerate(table) if mask >> i & 1)
                require(b % P**(cutoff-15) == 0, "linear guard")
                slopes.add(b // P**(cutoff-15) % P)
    if length == 2:
        require(len(slopes) == 1 and len(out) == 160, "common slope")
        require(len(set(x % P**3 for x in out)) == len(out), "different guards")
    else:
        require(len(out) == COUNTS[j], "incomplete input")
    if sys.byteorder == "big":
        out.byteswap()
    payload = out.tobytes()
    print(j, len(out), slopes, sha256(payload).hexdigest(), flush=True)
    (directory/f"test{j}").write_bytes(payload)


if __name__ == "__main__":
    for layer in (6, 10, 3, 4, 7, 8):
        decode(Path(sys.argv[1]), layer)
