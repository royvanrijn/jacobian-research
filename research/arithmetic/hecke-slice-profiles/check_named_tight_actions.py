#!/usr/bin/env python3
"""Hecke operators on the tight-ideal quotients V at levels 1055, 3639 and 3431.

Usage: python3 check_named_tight_actions.py

Uses only the Python standard library, the functions of check_slice_profiles.py and the retained
named-operator tables data/named/named_{1055,3639,3431}.json, whose basis contains T_l - eps_l for the
listed primes l.  For the deficient block at each level it recomputes the forced core, V and the
number of tight ideals over F_2, and then the action on V of each named T_l - eps_l.

For a good odd prime l (l not dividing N = q1 q2) write t(l) for the residual trace bit, so t = 1
exactly when Frob_l has order 3 in the dihedral image, s(l) = (-N/l), so s = -1 exactly when Frob_l
is a transposition, and g(l) = (l/q1) for the least prime q1 | N, a genus character of Q(sqrt(-N)).
The checks are statements about the listed primes only.
"""
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_slice_profiles as C  # noqa: E402

failures = []


def report(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""), flush=True)
    if not ok:
        failures.append(name)


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def quotient(level, ideal_dim):
    with open(os.path.join(HERE, "data", "named", f"named_{level}.json"), encoding="utf-8") as handle:
        nm = json.load(handle)
    blk = max(nm["blocks"], key=lambda b: b["algebra_dim"])
    M, n = blk["M"], blk["algebra_dim"]
    rng = random.Random(7)
    J, comp = C.forced_core(M, ideal_dim, [rng.getrandbits(n) for _ in range(4000)])
    y, d = len(comp), ideal_dim - len(J)
    family = C.isotropic_subspaces([[C.mul(M, a, b) for b in comp] for a in comp], d, n, 300000)
    coordinates = C.quotient_coordinates(J, comp)
    ops = {p: [coordinates(C.mul(M, mask, v)) for v in comp] for p, mask in zip(nm["primes"], blk["named"])}
    trace = dict(zip(nm["primes"], blk["eigen"]))
    return nm, blk, y, d, family, ops, trace


def flat(op, y):
    return sum(col << (j * y) for j, col in enumerate(op))


def main():
    certs = {c["level"]: c for c in C.load("singular_factor_certificates.json")["certificates"]}
    expected = {1055: (24, 6, 3, 15, 3), 3639: (28, 8, 4, 31, 4), 3431: (24, 10, 5, 87, None)}
    for level, (dim, y0, d0, count, k) in expected.items():
        nm, blk, y, d, family, ops, trace = quotient(level, certs[level]["ideal_dim"])
        ok = (blk["algebra_dim"] == dim == certs[level]["dim"] and (y, d) == (y0, d0) and family is not None
              and len(family) == count and all(None not in op for op in ops.values()))
        report(f"level {level}: the named block has dimension {dim}, dim V = {y0}, d = {d0} and {count} tight ideals",
               ok, f"{blk['algebra_dim']} {y} {d} {family and len(family)}")
        if not ok:
            continue
        N = level
        q1 = min(nm["level_primes"])
        good = [p for p in nm["primes"] if p > 2 and N % p]
        image = C.echelon([flat(op, y) for op in ops.values() if any(op)])
        if k is not None:
            # V is free of rank 2 over F_2[h]/(h^k): find h among the named operators, then read the
            # coefficient of h of each T_l - eps_l modulo the square of the image of the radical
            gens = [p for p, op in ops.items() if C.rank(op) == y - 2]
            sq = C.echelon([flat(C.compose(ops[p], ops[q]), y) for p in ops for q in ops])
            lead = {p: int(not C.in_span(sq, flat(ops[p], y))) if any(ops[p]) else 0 for p in good}
            rule = {p: int(trace[p] == 1 and leg(p, q1) == -1) for p in good}
            report(f"level {level}: the image of the radical in End V is F_2[h]/(h^{k}), and for the good odd primes "
                   f"{good[0]}..{good[-1]} the coefficient of h in T_l - eps_l is 1 exactly when Frob_l has order 3 "
                   f"and (l/{q1}) = -1",
                   len(image) == k - 1 and lead == rule and bool(gens),
                   f"h-primes {[p for p in good if lead[p]]}")
            report(f"level {level}: U_q acts as zero on V for q | N",
                   all(not any(ops[q]) for q in nm["level_primes"]))
        else:
            plane = image
            coord = {p: (C.coords(plane, flat(ops[p], y)) if any(ops[p]) else 0) for p in nm["primes"]}
            one = [p for p in good if trace[p] == 1 and leg(p, q1) == -1]
            ok = len(plane) == 2
            vec_one = {coord[p] for p in one}
            vec_two = {coord[p] for p in good if leg(-N, p) == -1}
            rest = [p for p in good if p not in one and leg(-N, p) != -1]
            ok = (ok and len(vec_one) == 1 and len(vec_two) == 1 and vec_one != vec_two and 0 not in vec_one | vec_two
                  and all(coord[p] == 0 for p in rest)
                  and all(not any(C.compose(ops[p], ops[q])) for p in ops for q in ops))
            report(f"level {level}: the radical acts on V through a plane of square-zero operators; for the good odd "
                   f"primes {good[0]}..{good[-1]}, T_l - eps_l is one fixed nonzero vector when Frob_l has order 3 and "
                   f"(l/{q1}) = -1, a second independent vector when Frob_l is a transposition, and zero otherwise",
                   ok, f"order-3 genus-odd {one}; transpositions {[p for p in good if leg(-N, p) == -1]}; zero {rest}")
            report(f"level {level}: U_47 and U_73 act as the first vector, T_2 as the second",
                   all(coord[q] in vec_one for q in nm["level_primes"]) and coord[2] in vec_two)
    print()
    print("ALL PASS" if not failures else "FAILED: " + "; ".join(failures))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
