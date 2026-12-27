"""Finite controls for CODE_THETA.md. Run from the repository root with sage -python."""
from itertools import combinations
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

from sage.all import EllipticCurve, ZZ
from check_code_l_values import apply, codes
from check_selmer_cuts import kernel, span

REPLAY = Path(__file__).resolve().parents[2] / "arithmetic/hecke-slice-profiles/replay"
sys.path.insert(0, str(REPLAY))
from check_prime_spin import forms


def direct_counts(targets):
    """Count lattice vectors at the requested norms without Hecke recursion."""
    data = forms()
    assert len(set(targets)) == len(targets)
    assert all(0 < n <= 10**12 and ZZ(-n).kronecker(431) == -1 for n in targets)
    lines = [str(len(data)), *(" ".join(map(str, row)) for row in data)]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "theta"
        subprocess.run(["g++", "-std=c++17", "-O3", REPLAY / "prime_spin_theta.cpp",
                        "-o", exe], check=True)
        output = subprocess.check_output(
            [exe], text=True, input="\n".join(lines + list(map(str, targets))) + "\n")
    pairs = [tuple(map(int, row.split())) for row in output.splitlines()]
    assert [n for n, _ in pairs] == targets
    return dict(pairs)


def recover(m, weight):
    """Read only singleton and distinct pair weights, without pivot labels."""
    singles = [weight(1 << i) for i in range(m)]
    checks = []
    for i, size in enumerate(singles):
        if size == 1:
            row = 1 << i
            for j, other in enumerate(singles):
                if i != j:
                    distance = weight((1 << i) | (1 << j))
                    assert distance in (other - 1, other + 1)
                    if distance == other - 1:
                        row |= 1 << j
            if row not in checks:
                checks.append(row)
    return span(kernel(checks, m))


def sample():
    E = EllipticCurve([1, -1, 1, -9, -8])
    primes = (3, 5)
    labels = (29, 97, 53)
    assert [E.ap(p) for p in (23, *primes, *labels)] == [1, 3, -3, -7, -5, -13]
    assert all(ZZ(q).is_prime() and q % 4 == 1 for q in labels)
    assert [ZZ(-23).kronecker(p) for p in primes] == [1, -1]
    checks = [sum((ZZ(q).kronecker(p) == -1) << j for j, q in enumerate(labels))
              for p in primes]
    assert checks == [5, 6]
    base = [23 * prod(q for j, q in enumerate(labels) if mask >> j & 1)
            for mask in range(8)]
    vertices = [17, 7, 37, 89, 101]
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in vertices)
    pairs = [p*q for p, q in combinations(vertices, 2)]
    values = direct_counts(pairs + [d * k**2 for k in (1, 3, 5, 15) for d in base])
    expected = {7*17: -2, 7*37: -2, 7*89: -6, 7*101: 8}
    assert {n: values[n] for n in pairs if values[n]} == expected
    bits = lambda p, q: values[p*q] % 4 == 2
    assert [bits(17, q) for q in vertices[1:]] == [1, 0, 0, 0]
    assert [bits(7, q) for q in vertices[2:]] == [1, 1, 0]
    print("Pair products:", [(n, values[n]) for n in pairs])
    weights = []
    for mask, d in enumerate(base):
        assert values[d] % 2 == 1
        for k in (3, 5, 15):
            predicted = values[d] * prod(E.ap(p) - ZZ(-d).kronecker(p)
                                         for p in primes if k % p == 0)
            assert values[d*k*k] == predicted
        c = values[225*d]
        assert c
        weights.append(ZZ(c).valuation(2) - 2)
        assert weights[-1] == apply(checks, mask).bit_count()
        print(mask, d, values[d], values[9*d], values[25*d], c, weights[-1])
    assert [x for x, w in enumerate(weights) if w == 0] == [0, 7]
    assert recover(3, weights.__getitem__) == {0, 7}
    # Reversing the character sign at 3 changes the empty reading.
    assert values[9*23] != values[23] * (E.ap(3) + ZZ(-23).kronecker(3))


def all_small_checks():
    count = 0
    for m in range(7):
        for rows, _ in codes(m):
            weights = [apply(rows, x).bit_count() for x in range(1 << m)]
            assert recover(m, weights.__getitem__) == {x for x, w in enumerate(weights) if w == 0}
            count += 1
    assert count == 3290
    print(count, "binary check spaces through length six")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sample()
    all_small_checks()
