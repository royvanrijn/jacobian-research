"""Verify the integral pairs on the published equation of ICARM 8073."""

import json
from math import gcd, isqrt
from pathlib import Path

A = -26213668123183048897531936531015670991941810
B = 54361071759099149338792711046179793970682080339246354891888788100


def main():
    c4, c6 = 1 - 48 * A, -1 + 72 * A - 864 * B
    if c4**3 == c6**2 or gcd(c4, c6) != 1:
        raise ArithmeticError("smoothness or minimality check failed")
    xs = json.loads(Path(__file__).with_name("abscissas.json").read_text())
    if not all(type(x) is int for x in xs) or len(xs) != 8969 or len(set(xs)) != len(xs):
        raise ValueError("expected 8969 distinct integers")
    for x in xs:
        rhs = x**3 + A * x + B
        y = (isqrt(x**2 + 4 * rhs) - x) // 2
        other = -x - y
        if y == other or y * (y + x) != rhs or other * (other + x) != rhs:
            raise ArithmeticError(f"failed to lift {x}")
    print(f"{len(xs)} distinct abscissas, {2 * len(xs)} affine integral points")


if __name__ == "__main__":
    main()
