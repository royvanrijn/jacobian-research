"""Recompute the signed coefficients in the four-factor tables with sage -python."""
from itertools import product
from math import isqrt
from pathlib import Path
import argparse
import csv
import subprocess
import sys
import tempfile


def counts(indices):
    root = next(p for p in Path(__file__).resolve().parents
                if (p / "unpublished/universal-binary-codes/verify.py").is_file())
    sys.path.insert(0, str(root / "unpublished/universal-binary-codes"))
    from verify import forms
    src = root / "research/arithmetic/hecke-slice-profiles/replay/prime_spin_theta.cpp"
    ternary = forms()
    text = [str(len(ternary))] + [' '.join(map(str, f)) for f in ternary]
    ns = sorted(indices)
    assert max(ns) <= 10**12
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'counts'
        subprocess.run(['g++', '-O3', '-std=c++17', str(src), '-o', str(exe)], check=True)
        run = subprocess.run([str(exe)], input='\n'.join(text+list(map(str, ns)))+'\n',
                             text=True, capture_output=True, check=True)
    data = dict(tuple(map(int, row.split())) for row in run.stdout.splitlines())
    assert sorted(data) == ns
    return data


def check(output):
    p, q = 13, 73
    left, right = (137, 269, 101, 17), (7, 79, 43, 67)
    signed = ((-24, 24, 40, -8), (-24, -8, 36, -44),
              (-24, -68, -88, 68), (-24, 12, -20, 8))
    pure_left, pure_right = (137, 181, 37, 257), (127, 359, 239, 31)
    targets = {3*p*q, left[0]*right[0]}
    for L, R in ((left, right), (pure_left, pure_right)):
        assert len(set((p, q)+L+R)) == 10
        for r in (p, q)+L+R:
            assert r % 4 == (3 if r in R else 1) and pow(r, 215, 431) == 430
            assert r > 3 and all(r % t for t in range(2, isqrt(r)+1))
        targets.update(3*t*u for t in (p, q) for u in L)
        targets.update(t*v for t in (p, q) for v in R)
    targets.update(p*q*u*v for u in left for v in right)
    targets.update(p*q*u*v for i, u in enumerate(pure_left)
                   for j, v in enumerate(pure_right) if (i ^ j) in (1, 2))
    c = counts(targets)
    assert c[3*p*q] == 0 and c[left[0]*right[0]] == 2
    for L, R in ((left, right), (pure_left, pure_right)):
        for labels, factor in ((L, 3), (R, 1)):
            for i, u in enumerate(labels):
                assert [c[factor*t*u] % 4 for t in (p, q)] == [i & 2, 2*(i & 1)]
    for i, j in product(range(4), repeat=2):
        b = ((i >> 1) & j) ^ ((j >> 1) & i)
        n = p*q*left[i]*right[j]
        assert c[n] == signed[i][j] and c[n] % (16 >> b) == 8 >> b
    seen = set()
    for x, y, z in product(range(2), repeat=3):
        i = 2*z + (z ^ y)
        j = 2*(z ^ x) + (z ^ x ^ y ^ 1)
        n = p*q*pure_left[i]*pure_right[j]
        assert abs(c[n]) == 8 >> ((x & y) ^ z)
        seen.add(n)
    assert len(seen) == 8
    print(len(c), "exact signed counts through index", max(c))
    print("All 16 binary matrices and all 8 affine product triples verified")


    # Apply the universal grid to the original optimal layouts. Recover
    # every bit from the signed counts before comparing with the binary code.
    from check_five_factor_codes import layout, word
    rows = []
    for mode in range(3):
        W = [word(x, mode) for x in range(64)]
        _, readings, matrices, expected = layout(W, mode)
        patterns = []
        for mask, M in enumerate(matrices):
            pattern = 0
            for pos, (I, J) in enumerate(readings):
                if len(I) == 1:
                    i, j = 2, M[I[0]][J[0]]
                else:
                    i, j = [2*M[I[0]][k] + M[I[1]][k] for k in J]
                n = p*q*left[i]*right[j]
                bit = (c[n] // 4) % 2
                pattern |= (1-bit) << pos
                rows.append([mode, mask, pos, p, q, left[i], right[j], -n, c[n], bit, 1-bit])
            assert pattern ^ expected[mask] == (1 << 22)-1
            patterns.append(pattern)
        assert min((a ^ b).bit_count() for x, a in enumerate(patterns) for b in patterns[:x]) == 10
    assert len(rows) == 4224
    if output:
        with output.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["code", "input_mask", "position", "p", "q", "left", "right",
                             "discriminant", "coefficient", "bit", "group_subscript"])
            writer.writerows(rows)
    print("4224 entries and all three group-pattern distances verified")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="write the 4224 entries to a fresh path")
    check(parser.parse_args().csv)
