"""Decode the common-slope nonanchor shifts in the twelve-layer normalization."""
from pathlib import Path

P = 257
ANCHORS = (4, 9, 43, 115, 143, 165, 199, 211, 234)
FILE = Path(__file__).with_name("erdos404_depth19_shifts.txt")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def shifts():
    # Keep both coefficients as integers, including all signs.
    a, b = 1, 0
    table = []
    for d in range(12*P-1, 4*P, -1):
        a, b = -d*a, a-d*b
        if d <= 6*P:
            table.append((a, b))
    require(len(table) == 2*P, "interval")
    excluded = sum(1 << (i+j*P) for i in ANCHORS for j in (0, 1))
    out = []
    for line in FILE.read_text().splitlines():
        bits = int(line, 16)
        require(0 < bits < 1 << (2*P) and not bits & excluded, "site exclusion")
        a, b = (sum(pair[k] for i, pair in enumerate(table) if bits >> i & 1)
                for k in (0, 1))
        s, low = divmod(a, P**21)
        require(low == 0, "constant guard")
        require(b % P**7 == 216*P**6, "common linear term")
        s %= P**5
        require((12111*s - 380945706194) % P**5 < 5 << 36, "shift interval")
        out.append(s)
    require(len(set(out)) == len(out) == 99, "shift count")
    return out


if __name__ == "__main__":
    for value in shifts():
        print(value)
