#!/usr/bin/env python3
"""Check band encoding, the leading field and the Case 1 descent input."""

import argparse
from hashlib import sha256
import pickle
from pathlib import Path
import re
import sys


class DataOnlyUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"Object loading is disabled: {module}.{name}")

    def persistent_load(self, pid):
        raise pickle.UnpicklingError("Persistent object loading is disabled")


def checkpoint(path):
    with path.open("rb") as stream:
        return DataOnlyUnpickler(stream).load()


def polygon_points(vertices):
    def on_left(a, b, point):
        i, j = point
        return (b[0] - a[0]) * (j - a[1]) >= (b[1] - a[1]) * (i - a[0])

    sides = tuple(zip(vertices, vertices[1:] + vertices[:1]))
    return {
        (i, j)
        for i in range(max(x for x, _ in vertices) + 1)
        for j in range(max(y for _, y in vertices) + 1)
        if all(on_left(a, b, (i, j)) for a, b in sides)
    }


def check_supports():
    p = [(0, 0), (1, 0), (8, 14), (8, 16)]
    q = [(0, 0), (2, 1), (12, 21), (12, 24)]
    for large, counts in [(True, (61, 125, 302)), (False, (25, 47, 92))]:
        points_p = polygon_points(p + ([(0, 8)] if large else []))
        points_q = polygon_points(q + ([(0, 12)] if large else []))
        bands_p = {(i, 2 * i - j) for i, j in points_p}
        bands_q = {(i, 2 * i - j) for i, j in points_q}
        assert bands_p == {
            (i, e) for e in range(-8 if large else 0, 3)
            for i in range(int(e > 0), 9 + min(e, 0))
        }
        assert bands_q == {
            (i, e) for e in range(-12 if large else 0, 4)
            for i in range(max(0, min(e, 2)), 13 + min(e, 0))
        }
        bracket = {
            (a + b - 1, i + j - 1)
            for a, i in bands_p for b, j in bands_q if a * j != i * b
        }
        assert (2, 4) in bracket
        assert (len(points_p), len(points_q), len(bracket)) == counts


def check_field_and_branches(exact_replay, regenerated):
    sys.path.insert(0, str(exact_replay.resolve()))
    import exact_core as ec
    import sympy as sp

    assert ec.MOD.degree() == 35
    assert ec.Dvec[12] and ec.Dvec[2]
    lexical = sp.Poly(ec.Hprim, ec.U, domain=sp.QQ)
    assert lexical.is_irreducible
    for residue in ec.res:
        numerator, denominator = sp.cancel(residue.subs(ec.LEX)).as_numer_denom()
        assert sp.rem(numerator, lexical.as_expr(), ec.U) == 0
        assert sp.gcd(denominator, lexical.as_expr()) == 1

    archived_path = exact_replay / "case1_checkpoint.pkl"
    assert sha256(archived_path.read_bytes()).hexdigest() == (
        "2dcf13d924530cdc9a8728e943efdc73d003ce1c187d5cec273f6f701e0240ba"
    )
    archived = checkpoint(archived_path)
    assert archived == checkpoint(regenerated)
    assert archived["labels"] == [0, 0, -1, -1, -2, -2, -2, -2, -3, -3, -3, -3, -3]
    assert archived["np"] == 6

    from flint import fmpq, fmpq_poly

    equations = [
        ec.PP({tuple(m): ec.K(fmpq_poly([fmpq(n, d) for n, d in c])) for m, c in q})
        for q in archived["all_comp"]
    ]

    def coefficient(polynomial, monomial):
        return polynomial.d.get(monomial, ec.K(0))

    def specialize(polynomial, variable, value):
        out = ec.PP()
        for monomial, factor in polynomial.d.items():
            exponent = monomial[variable]
            key = monomial[:variable] + (0,) + monomial[variable + 1:]
            out += ec.PP({key: factor * value**exponent})
        return out

    factor_lines = (exact_replay / "factor_q0_exact_clean.out").read_text().splitlines()
    roots = []
    s = sp.Symbol("s")
    for line in factor_lines[:2]:
        expression = line.split("=", 1)[1]
        expression = re.sub(r"u(\d+)", r"u**\1", expression)
        expression = re.sub(r"(\d)u", r"\1*u", expression)
        roots.append(ec.eval_u(s - sp.sympify(expression, locals={"s": s, "u": ec.U})))
    assert roots[0] and roots[1] and roots[0] != roots[1]
    variable = ec.PP.var(1)
    split = (variable - roots[0]) * (variable - roots[1])
    s_fourth = (0, 4, 0, 0, 0, 0)
    assert any(
        coefficient(q, s_fourth) and not (q - split * split * coefficient(q, s_fourth))
        for q in equations
    )

    for root in roots:
        red = [specialize(q, 1, root) for q in equations]
        pivot = next(m for m in red[2].d if m[3] == 1)
        reduced = red[6] - red[2] * (coefficient(red[6], pivot) / red[2].d[pivot])
        square = coefficient(reduced, (2, 0, 0, 0, 0, 0))
        assert square
        affine = ec.PP.const(coefficient(reduced, (1, 0, 0, 0, 0, 0)))
        affine += ec.PP.var(2) * coefficient(reduced, (1, 0, 1, 0, 0, 0))
        affine += ec.PP.var(4) * coefficient(reduced, (1, 0, 0, 0, 1, 0))
        linear = ec.PP.var(0) + affine * (2 * square).inv()
        assert not (reduced - linear * linear * square)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exact_replay", type=Path, help="directory from the Helali v1.0.1 archive")
    parser.add_argument("regenerated", type=Path, help="checkpoint regenerated from empty initial data")
    args = parser.parse_args()
    check_supports()
    check_field_and_branches(args.exact_replay, args.regenerated)
    print("BANDS, LEADING FIELD, REGENERATED CHECKPOINT AND BOTH BRANCH REDUCTIONS VERIFIED")


if __name__ == "__main__":
    main()
