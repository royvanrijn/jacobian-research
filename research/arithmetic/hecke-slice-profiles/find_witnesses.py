#!/usr/bin/env python3
"""Search for the explicit witnesses in data/witnesses.json.

Usage: python3 find_witnesses.py

The witnesses are verified by check_slice_profiles.py, which does not trust this search:
  presentations         generators a, b, c, d of a table satisfying the relations of the presentation A, B or C;
  tight_family_models   at level 39023 elements a, b of the maximal ideal, elements e, f, g of X and a
                        functional that exhibit V as the module A + A^* with its hyperbolic form; at level
                        37087 three functionals whose slices w0, w1, w_E give the operators T and E; at level
                        36191 four functionals whose slices give the operators Z, S, T, and elements e, f, g
                        of X that exhibit (1+E)V as a hyperbolic module.
Only the Python standard library is used.  The search is deterministic.
"""
import json
import os
import random

import check_slice_profiles as C


def find_generators(M, products):
    """The first a, b, c, d, in the order of GL_4(F_2) used by the checker, that satisfy the presentation."""
    inv = C.structure(M)
    V, seen = [], list(inv["m2"])
    for i in range(1, len(M)):
        if C.rank(seen + [1 << i]) > len(seen):
            V.append(1 << i)
            seen.append(1 << i)
    for g in C.GL4:
        gens = [C.combine(V, x) for x in g]
        if C.presentation_map(M, gens, products) is not None:
            return gens
    raise SystemExit("no generators found")


def tagged_basis(vectors, tags):
    """Pairs (vector, tag) forming a basis of the span, each tag the combination that produces the vector."""
    piv = {}
    for v, tag in zip(vectors, tags):
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v, tag = v ^ piv[h][0], tag ^ piv[h][1]
            else:
                piv[h] = (v, tag)
                break
    return [piv[h] for h in sorted(piv, reverse=True)]


def members(basis):
    """All nonzero combinations of a tagged basis."""
    out = []
    for c in range(1, 1 << len(basis)):
        v = tag = 0
        for k, (bv, bt) in enumerate(basis):
            if c >> k & 1:
                v, tag = v ^ bv, tag ^ bt
        out.append((v, tag))
    return out


def tagged_forms(M, comp):
    y, n = len(comp), len(M)
    pr = [[C.mul(M, a, b) for b in comp] for a in comp]
    flats = [sum(sum((pr[i][j] >> bit & 1) << j for j in range(y)) << (i * y) for i in range(y)) for bit in range(n)]
    return tagged_basis(flats, [1 << bit for bit in range(n)])


def find_hyperbolic(M, J, comp):
    n, y = len(M), len(comp)
    coordinates = C.quotient_coordinates(J, comp)
    unflat = lambda f: [f >> (j * y) & ((1 << y) - 1) for j in range(y)]
    flat = lambda op: sum(col << (j * y) for j, col in enumerate(op))
    ops = [[coordinates(C.mul(M, 1 << i, v)) for v in comp] for i in range(1, n)]
    image = members(tagged_basis([flat(op) for op in ops], [1 << i for i in range(1, n)]))
    forms = [(f, lam) for f, lam in members(tagged_forms(M, comp)) if C.rank(unflat(f)) == y]
    ap = C.combine
    for fa, ma in image:
        a = unflat(fa)
        a2 = C.compose(a, a)
        if not any(a2):
            continue
        for fb, mb in image:
            b = unflat(fb)
            if any(C.compose(b, b)) or any(C.compose(a, b)) or fb == flat(a2):
                continue
            for _, lam in forms:
                G0 = C.gram(M, comp, lam)
                pair = lambda u, v: C.parity(ap(G0, u) & v)
                for e in range(1, 1 << y):
                    if C.rank([ap(a2, e), ap(b, e)]) < 2:
                        continue
                    for f in range(1, 1 << y):
                        z = ap(a2, f)
                        if ap(b, f) or not z or not pair(e, z) or pair(e, f) or pair(e, ap(a, f)):
                            continue
                        for g in range(1, 1 << y):
                            if ap(a, g) or ap(b, g) != z or pair(e, g) or pair(f, g):
                                continue
                            w = {"a": ma, "b": mb, "e": ap(comp, e), "f": ap(comp, f), "g": ap(comp, g),
                                 "functional": lam}
                            if C.hyperbolic_model(M, J, comp, w):
                                return w
    raise SystemExit("no hyperbolic model found")


def find_split(M, J, comp):
    forms = members(tagged_forms(M, comp))
    for _, lam0 in forms:
        if C.rank(C.gram(M, comp, lam0)) != len(comp):
            continue
        for _, lam1 in forms:
            for _, lame in forms:
                w = {"functional0": lam0, "functional1": lam1, "functional_idempotent": lame}
                if C.split_model(M, J, comp, w):
                    return w
    raise SystemExit("no split model found")


def find_f4_split(M, J, comp):
    y = len(comp)
    forms = members(tagged_forms(M, comp))
    ap = C.combine
    for _, lam0 in forms:
        G0 = C.gram(M, comp, lam0)
        if C.rank(G0) != y:
            continue
        ops = [(C.form_operator(G0, C.gram(M, comp, lam)), lam) for _, lam in forms]
        cubes = [(op, lam) for op, lam in ops if C.rank(op) == 4 and C.compose(op, C.compose(op, op)) != op]
        nil = [(op, lam) for op, lam in ops if C.rank(op) == 2 and not any(C.compose(op, op))]
        for Z, lamz in cubes:
            E = C.compose(Z, C.compose(Z, Z))
            E1 = [col ^ (1 << j) for j, col in enumerate(E)]
            V2 = C.echelon(list(E1))
            for S, lams in nil:
                for T, lamt in nil:
                    if lams == lamt:
                        continue
                    w = {"functional0": lam0, "functional_z": lamz, "functional_s": lams, "functional_t": lamt}
                    vectors = [ap(V2, c) for c in range(1, 1 << len(V2))]
                    for e in vectors:
                        if C.rank([ap(S, e), ap(T, e)]) < 2:
                            continue
                        for f in vectors:
                            z = ap(S, f)
                            if not z or ap(T, f) or not C.parity(ap(G0, e) & z):
                                continue
                            for g in vectors:
                                if ap(S, g) or ap(T, g) != z:
                                    continue
                                w.update({"e": ap(comp, e), "f": ap(comp, f), "g": ap(comp, g)})
                                if C.f4_split_model(M, J, comp, w):
                                    return w
    raise SystemExit("no F_4 split model found")


def main():
    decoded = C.load("decoded_gf2_lexdesc.json")
    by_level = {}
    for r in decoded:
        by_level.setdefault(r["Level"], []).append(r)
    out = {"presentations": [], "tight_family_models": {}}

    def add(source, file, lv, kind, M):
        out["presentations"].append({"source": source, "file": file, "level": lv, "presentation": kind,
                                     "generators": find_generators(M, C.PRESENTATIONS[kind])})

    kinds = {4481: "A", 27673: "A", 11321: "B", 2071: "C", 4087: "C", 4415: "C", 25409: "C"}
    for lv in sorted(kinds):
        rec = [r for r in by_level[lv] if r["hilb"] == [1, 4, 3]]
        assert len(rec) == 1
        add("decoded", "decoded_gf2_lexdesc.json", lv, kinds[lv], rec[0]["M"])
    for lv, name in ((4481, "ms_4481_lattice.json"), (11321, "msB_11321.json")):
        blocks = [b for b in C.load("modular_symbols", name) if b.get("hilbert") == [1, 4, 3]]
        assert len(blocks) == 1
        add("originating", name, lv, kinds[lv], blocks[0]["M"])
    for lv in (4481, 11321):
        name = f"ms_replay_{lv}.json"
        blocks = [b for b in C.load("replay", name)["blocks"] if b.get("hilbert") == [1, 4, 3]]
        assert len(blocks) == 1
        add("replay", name, lv, kinds[lv], blocks[0]["M"])

    certs = {c["level"]: c for c in C.load("singular_factor_certificates.json")["certificates"]}
    core = {x["Level"]: x["common_intersection"] for x in C.load("forced_core.json")}
    rng = random.Random(39023)
    for lv, search in ((36191, find_f4_split), (37087, find_split), (39023, find_hyperbolic)):
        (rec,) = by_level[lv]
        M, n, c = rec["M"], rec["Dim"], certs[lv]
        J, comp = C.forced_core(M, c["ideal_dim"], [int(c["functional_hex"], 16)] + [rng.getrandbits(n) for _ in range(400)])
        assert len(J) == core[lv]
        out["tight_family_models"][str(lv)] = search(M, J, comp)

    path = os.path.join(C.DATA, "witnesses.json")
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(out, handle, indent=1)
        handle.write("\n")
    print("wrote", path, "with", len(out["presentations"]), "presentations and", len(out["tight_family_models"]), "models")


if __name__ == "__main__":
    main()
