#!/usr/bin/env python3
"""Exact checks for the tight ideals of the level-3431 table over every finite field of characteristic 2.

Usage: python3 check_tight_3431.py

Uses only the Python standard library, the functions of check_slice_profiles.py and the JSON files in
data/.  Every check is an exact computation over F_2 on the decoded multiplication table of level 3431.
It verifies the hypotheses of the theorem "Tight ideals at level 3431" in
../HECKE_TIGHT_IDEALS_3431.md and the split 7 + 48 + 32 of the 87 tight ideals over F_2 that the
theorem predicts.  The count over F_q for q > 2 follows from the written proof; it is not enumerated here.
"""
import os
import random
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_slice_profiles as C  # noqa: E402

failures = []


def report(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def main():
    decoded = C.load("decoded_gf2_lexdesc.json")
    tables = {(r["Level"], r["Dim"], r["file"]): r for r in decoded}
    certs = {(c["level"], c["dim"], c["source_file"]): c
             for c in C.load("singular_factor_certificates.json")["certificates"]}
    [key] = [k for k in certs if k[0] == 3431]
    cert, M, n = certs[key], tables[key]["M"], key[1]
    rng = random.Random(4481)                      # the seed of section 7 of check_slice_profiles.py
    T = cert["ideal_dim"]
    J, comp = C.forced_core(M, T, [int(cert["functional_hex"], 16)] + [rng.getrandbits(n) for _ in range(400)])
    y, d = len(comp), T - len(J)
    pr = [[C.mul(M, a, b) for b in comp] for a in comp]
    family = C.isotropic_subspaces(pr, d, n, 300000)
    report("level 3431: dim V = 10, d = 5 and 87 tight ideals over F_2",
           (y, d) == (10, 5) and family is not None and len(family) == 87, f"{y} {d} {family and len(family)}")

    found = C.operator_algebra(M, comp)
    G0, basis = found
    I = [1 << j for j in range(y)]
    flat = lambda op: sum(col << (j * y) for j, col in enumerate(op))
    unflat = lambda f: [f >> (j * y) & ((1 << y) - 1) for j in range(y)]
    comp_ = C.compose

    def nilpotent(op):
        p = op
        for _ in range(4):
            p = comp_(p, p)
        return not any(p)

    elements = [unflat(C.combine([flat(op) for op in basis], c)) for c in range(1 << len(basis))]
    rad = [unflat(f) for f in C.echelon([flat(op) for op in elements if nilpotent(op)])]
    rad2 = C.echelon([flat(comp_(p, q)) for p in rad for q in rad])
    # an element a of the radical outside rad^2 with a^3 != 0, and b, c completing a basis of rad modulo rad^2
    a = next(op for op in rad if not C.in_span(rad2, flat(op)) and any(comp_(op, comp_(op, op))))
    a2, a3 = comp_(a, a), comp_(a, comp_(a, a))
    a4 = comp_(a, a3)
    span_a = C.echelon([flat(a), flat(a2), flat(a3)])
    bc = [op for op in rad if not C.in_span(span_a, flat(op))]
    b, c = None, None
    for p in bc:
        for q in bc:
            if C.rank([flat(a), flat(a2), flat(a3), flat(p), flat(q)]) == 5:
                b, c = p, q
                break
        if b:
            break
    ok_alg = (b is not None and len(basis) == 6 and not any(a4)
              and all(not any(comp_(p, q)) for p, q in [(a, b), (a, c), (b, b), (b, c), (c, c)])
              and all(comp_(p, q) == comp_(q, p) for p in (a, b, c) for q in (a, b, c))
              and C.rank([flat(op) for op in (I, a, a2, a3, b, c)]) == 6)
    report("the slice operators on V generate B = F_2[a,b,c]/(ab, ac, b^2, bc, c^2, a^4) of dimension 6, "
           "with basis 1, a, a^2, a^3, b, c", ok_alg)

    w = lambda x, z: C.parity(C.combine(G0, x) & z)
    alternating = all(w(C.combine(op, x), x) == 0 for op in (I, a, a2, a3, b, c) for x in range(1 << y))
    selfadj = all(w(C.combine(op, 1 << i), 1 << j) == w(1 << i, C.combine(op, 1 << j))
                  for op in (a, b, c) for i in range(y) for j in range(y))
    report("w0 is nondegenerate, a, b, c are self-adjoint and w0(Cx, x) = 0 for C in the basis of B",
           C.rank(G0) == y and alternating and selfadj)

    ker = lambda op: C.kernel_of(I, op)
    report("a has Jordan type (4, 4, 1, 1): ranks of a, a^2, a^3 are 6, 4, 2 and a^4 = 0",
           [C.rank(op) for op in (a, a2, a3)] == [6, 4, 2] and not any(a4))
    aV = C.echelon(a)
    JV = C.echelon(a + b + c)
    Sigma = C.echelon(C.intersect(C.echelon(ker(a)), C.intersect(C.echelon(ker(b)), C.echelon(ker(c)), y), y))
    same = lambda A, B: C.reduced_echelon(A) == C.reduced_echelon(B)
    report("JV has dimension 7, the socle Sigma = {x : Jx = 0} has dimension 3 and equals a^3 V + bV + cV, "
           "and aV meets Sigma in a^3 V",
           len(JV) == 7 and len(Sigma) == 3 and same(a3 + b + c, Sigma)
           and same(C.intersect(aV, Sigma, y), a3),
           f"{len(JV)} {len(Sigma)} {len(C.intersect(aV, Sigma, y))}")
    U = C.complement(JV, I)
    maps = [sum(C.combine(op, u) << (k * y) for k, u in enumerate(U)) for op in (a3, b, c)]
    forms = [[[w(C.combine(op, u), v) for v in U] for u in U] for op in (a3, b, c)]
    flat_forms = [sum(F[i][j] << (3 * i + j) for i in range(3) for j in range(3)) for F in forms]
    report("a^3, b, c induce three linearly independent alternating forms w0(Tx, y) on U = V/JV, so every "
           "alternating form on U_K is one of them", C.rank(maps) == 3 and C.rank(flat_forms) == 3)

    # the Hecke action: the image of the maximal ideal of the table in End V
    coordinates = C.quotient_coordinates(J, comp)
    hecke = C.echelon([flat([coordinates(C.mul(M, 1 << i, v)) for v in comp]) for i in range(1, n)])
    socle_B = C.echelon([flat(a3), flat(b), flat(c)])
    report("the maximal ideal of the table acts on V through a plane inside the socle span(a^3, b, c) of B that "
           "does not contain a^3", len(hecke) == 2 and all(C.in_span(socle_B, f) for f in hecke)
           and not C.in_span(hecke, flat(a3)))

    # the line l_a of U killed by a^3, and the predicted split
    ell = [u for u in (C.combine(U, k) for k in range(1, 8)) if not C.combine(a3, u)]
    modJV = C.quotient_coordinates(JV, U)
    strata = Counter()
    for W in family:
        image = C.echelon([modJV(x) for x in W if modJV(x)])
        if not image:
            strata["in JV"] += 1
        elif len(image) == 1 and len(ell) == 1 and image == C.echelon([modJV(ell[0])]):
            strata["image l_a"] += 1
        elif len(image) == 1:
            strata["image another line"] += 1
        else:
            strata["image of dimension >= 2"] += 1
    report("of the 87 tight ideals over F_2, q^2+q+1 = 7 lie in JV, q^4+2q^3 = 32 have image the line l_a "
           "killed by a^3, and (q^2+q) q^3 = 48 have image another line; at q = 2 the formula "
           "q^5+2q^4+2q^3+q^2+q+1 gives 87",
           len(ell) == 1 and strata == Counter({"in JV": 7, "image l_a": 32, "image another line": 48}),
           str(dict(strata)))
    cyclic = sum(1 for W in family if (lambda image: len(image) == 1 and image != C.echelon([modJV(ell[0])]))(
        C.echelon([modJV(x) for x in W if modJV(x)])) and any(
        C.rank([x, C.combine(a, x), C.combine(a2, x), C.combine(a3, x), C.combine(b, x), C.combine(c, x)]) == 5
        and C.rank(list(W) + [x, C.combine(a, x), C.combine(a2, x), C.combine(b, x), C.combine(c, x)]) == 5
        for x in W))
    report("each of the 48 tight ideals with image a line other than l_a is the cyclic submodule Bx of any of "
           "its elements outside JV", cyclic == 48, str(cyclic))

    print()
    print("ALL PASS" if not failures else "FAILED: " + "; ".join(failures))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
