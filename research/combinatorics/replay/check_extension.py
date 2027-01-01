"""Test the affine extension of f_2, and the stronger covering obstruction.

Use ordinary Python 3.10+ for the certificate. Add --sat with z3-solver
4.15.3.0 to build and check the whole Boolean formula.
"""
import argparse
from functools import reduce
from itertools import combinations

from check_five_factor_codes import coefficients, planes, word


def covering(W, deep):
    # The independent check includes odd words as well as even words.
    assert min((u ^ deep).bit_count() for u in W) == 8
    for v in range(1 << 22):
        if all((u ^ v).bit_count() >= 9 for u in W):
            raise ValueError(f"Uncovered word {v}")


def sat(W):
    import z3 as z

    # L_j = constant + a linear combination of a basis of the allowed slopes.
    # For rank two, any two distinct nonzero rows of the polar plane suffice.
    spaces = planes(coefficients(W))
    assert sorted(map(len, spaces)) == [0] * 4 + [3] * 18
    masks = [(64,) + (g[:2] if g else (1, 2, 4, 8, 16, 32)) for g in spaces]
    a = [[z.Bool(f"a{j}_{m}") for m in row] for j, row in enumerate(masks)]
    assert sum(map(len, a)) == 82
    # y[x] is the first 22 bits of the word with t=1.
    Y = [[z.Bool(f"y{x}_{j}") for j in range(22)] for x in range(64)]

    def flip(bit, sign):
        return z.Not(bit) if sign else bit

    cross, within, parity, encoding = [], [], [], []
    for x, y in enumerate(Y):
        for j, bit in enumerate(y):
            terms = [v for v, m in zip(a[j], masks[j]) if ((x | 64) & m).bit_count() % 2]
            encoding.append(bit == flip(reduce(z.Xor, terms), W[x] >> j & 1))
        parity.append(reduce(z.Xor, y))  # odd before the final 1
        for w in W:
            cross.append(z.AtLeast(*(flip(bit, w >> j & 1) for j, bit in enumerate(y)), 9))
        for v in Y[:x]:
            within.append(z.AtLeast(*(z.Xor(i, j) for i, j in zip(v, y)), 10))
    assert list(map(len, (encoding, parity, cross, within))) == [1408, 64, 4096, 2016]

    # The first 64 cross constraints alone exclude y[0]. A satisfiable
    # threshold-eight control checks the bit and threshold conventions.
    s = z.SolverFor("QF_FD")
    for w in W:
        s.add(z.AtLeast(*(flip(bit, w >> j & 1) for j, bit in enumerate(Y[0])), 8))
    assert s.check() == z.sat
    u = sum(1 << j for j, bit in enumerate(Y[0]) if z.is_true(s.model()[bit]))
    assert min((u ^ w).bit_count() for w in W) == 8

    s = z.SolverFor("QF_FD")
    s.add(*cross[:64])
    assert s.check() == z.unsat
    s.add(*encoding, *parity, *cross[64:], *within)
    assert s.check() == z.unsat
    print("Z3", z.get_version_string(), "threshold-eight control SAT, cross subset and full formula UNSAT")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sat", action="store_true")
    args = parser.parse_args()
    for i, witness in enumerate((1469, 1469, 7339)):
        W = [word(x, i) for x in range(64)]
        assert all(w < 1 << 22 and w.bit_count() % 2 == 0 for w in W)
        assert min((u ^ v).bit_count() for u, v in combinations(W, 2)) == 10
        covering(W, witness)
        print(f"C{i} covering radius 8, witness {witness}")
    if args.sat:
        sat(W)
