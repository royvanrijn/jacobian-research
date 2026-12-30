#!/usr/bin/env python3
"""A 2-local row certificate for the 37 Gross ternary series at 431.

Run with sage -python, PARI/GP and a C++17 compiler. The geometric
interpretation of the local signs is in HECKE_PRIME_PAIRING.md.
"""
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from sage.all import ZZ, matrix
from check_prime_pairing import BASE, COMMON, EXPECTED, GP, LOCAL, PENCIL, POINT, gp
from check_prime_spin import lattices, ternary

SEEDS = [15193, 19417]
FIRST = [
    3593, 8849, 20641, 22073, 32801, 36833, 41521, 41969, 42337, 55697,
    59209, 63097, 64969, 77377, 80761, 82721, 88937, 90017, 92353, 99721,
    102673, 108401, 108769, 125641, 129169, 131321, 133417, 137321, 159473,
]


def counts(exe, primes):
    targets = [17447 * r for r in primes]
    seen = set()
    for row in lattices():
        i, j, p, q, *z = map(int, row.split())
        if i != j:
            continue
        assert i not in seen
        seen.add(i)
        a, b, c, _, d, e, _, _, f = ternary(matrix(ZZ, 4, z[16:]), p).list()
        minors = [a*d - b*b, a*e - b*c, a*f - c*c]
        assert all(m % 431 == 0 for m in minors)
        form = [1, a, b, c, *(m//431 for m in minors)]
        data = "1\n" + " ".join(map(str, form)) + "\n" + "\n".join(map(str, targets)) + "\n"
        raw = subprocess.check_output([exe], text=True, input=data)
        pairs = [tuple(map(int, line.split())) for line in raw.splitlines()]
        assert [n for n, _ in pairs] == targets
        yield [v for _, v in pairs]
    assert seen == set(range(37))


def main():
    assert gp(COMMON + GP) == EXPECTED
    assert gp(BASE + POINT).endswith("15193   non-torsion point, every lifting form zero")
    assert gp(BASE + PENCIL + LOCAL).endswith("19417   first form zero, second nonzero")
    bits = gp(BASE + f"\nL={FIRST + SEEDS};\n" +
              "for(i=1,#L,print(ellrank(curve(L[i]))[3]))\n")
    assert list(map(int, bits.split())) == [2] * len(FIRST) + [0, 0]
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "theta"
        src = Path(__file__).with_name("prime_spin_theta.cpp")
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        rows = matrix(ZZ, list(counts(exe, FIRST + SEEDS))).transpose()
    B = rows[:len(FIRST)]
    assert B.dimensions() == (29, 37) and B.rank() == 29
    for p, target in zip(SEEDS, rows[len(FIRST):].rows(), strict=True):
        v = B.solve_left(target)
        d = v.denominator()
        assert d % 2 == 1 and (d*v).change_ring(ZZ) * B == d*target
        print(f"{p} in the 2-local span of 29 first-bit-one rows, denominator {d}")


if __name__ == "__main__":
    main()
