"""Check X1020 integral point counts directly with integer arithmetic."""

import json
import sys
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "x1020-search"))
from verify import MODEL, certificate


def check(row):
    m, n = row["r"]
    if n <= 0 or gcd(m, n) != 1:
        raise ValueError("parameter")
    A, B = [
        sum(int(c) * m**i * n ** (len(MODEL[key]) - 1 - i) for i, c in enumerate(MODEL[key]))
        for key in ("A", "B")
    ]
    if not 4 * A**3 + 27 * B**2:
        raise ArithmeticError("singular fibre")
    a, b, c, d, e = row["minimal"]
    b2, b4, b6 = a * a + 4 * b, 2 * d + a * c, c * c + 4 * e
    c4 = b2**2 - 24 * b4
    c6 = -(b2**3) + 36 * b2 * b4 - 216 * b6
    u = isqrt(isqrt((-48 * A) // c4))
    if not u or (c4 * u**4, c6 * u**6) != (-48 * A, -864 * B):
        raise ArithmeticError("change of model")
    common = gcd(c4, c6)
    i = 2
    while i**4 <= common:
        if common % i**4 == 0 and c6 % i**6 == 0:
            raise ArithmeticError("minimality test inconclusive")
        i += 1
    xs = row["x"]
    if len(set(xs)) != len(xs) or any(type(x) is not int for x in xs):
        raise ArithmeticError("abscissas")
    for x in xs:
        t = a * x + c
        rhs = x**3 + b * x * x + d * x + e
        y = (isqrt(t * t + 4 * rhs) - t) // 2
        other = -t - y
        if other == y or y * y + t * y != rhs or other * other + t * other != rhs:
            raise ArithmeticError("integral lifts")
    ps = [tuple(map(Fraction, p)) for p in row["points"]]
    if not all(y * y == x**3 + A * x + B for x, y in ps):
        raise ArithmeticError("point off curve")
    certificate(A, B, ps)
    return (m, n), len(ps), 2 * len(xs)


if __name__ == "__main__":
    rows = json.loads((HERE / "integral.json").read_text())
    expected = [
        ((-198, 5), 24, 8788),
        ((-5713, 2297), 26, 7912),
        ((-25, 26), 22, 7774),
        ((-13, 2), 18, 7286),
        ((-85, 54), 22, 6742),
        ((-1585, 254), 24, 6588),
    ]
    for row, target in zip(rows, expected, strict=True):
        (m, n), rank, count = check(row)
        if ((m, n), rank, count) != target:
            raise ArithmeticError("unexpected certificate")
        print(f"r={m}/{n}  rank >= {rank}  integral points >= {count}")
