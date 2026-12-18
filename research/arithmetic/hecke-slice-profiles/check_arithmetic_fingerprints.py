#!/usr/bin/env python3
"""Arithmetic fingerprints of the mod-2 Hecke factors: recomputation of the recorded dataset and observations.

    check_arithmetic_fingerprints.py            recompute and compare with data/arithmetic_fingerprint.json
    check_arithmetic_fingerprints.py --write    rewrite data/arithmetic_fingerprint.json

Inputs, all under data/: decoded_gf2_lexdesc.json and singular_factor_certificates.json (the 153 database tables
and the 22 deficiency certificates), class_field_fingerprint.json and block_fields.json (PARI output, see
fingerprint/), the replayed blocks named/named_<N>.json with named operators T_2, T_p (p <= 37) and U_l (see
replay/), and the prediction files fresh_level_predictions.json and even_part_predictions.json.  Python 3.10 or
later; no other dependency.  The checks are finite computations on these files.  They do not prove the statements
for other levels.  A level of even_part_predictions.json that has been computed is compared with its prediction and
reported; a refuted prediction is not a failure of the checker.
"""
import collections
import itertools
import json
import pathlib
import random
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_slice_profiles import (combine, complement, coords, echelon, forced_core, gram_distribution,  # noqa: E402
                                  isotropic_subspaces, kernel_of, mul, parity, profile_from, quotient_coordinates, rank,
                                  slice_rank, structure)

DATA = HERE / "data"
STORED = DATA / "arithmetic_fingerprint.json"
SAMPLES = 3000
failures = []


def report(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        failures.append(text)


# ---------------------------------------------------------------- arithmetic

def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    return out + ([n] if n > 1 else [])


def kronecker(d, p):
    """(d/p) for a prime p and d = 1 mod 4."""
    if p == 2:
        return 1 if d % 8 == 1 else -1
    if d % p == 0:
        return 0
    return 1 if pow(d % p, (p - 1) // 2, p) == 1 else -1


def star(l):
    return l if l % 4 == 1 else -l


def twist_characters(ell):
    """The quadratic characters of conductor dividing N, other than 1: (subset mask, discriminant)."""
    out = []
    for mask in range(1, 1 << len(ell)):
        d = 1
        for i, l in enumerate(ell):
            if mask >> i & 1:
                d *= star(l)
        out.append((mask, d))
    return out


def predicted_odd_units(ell):
    """Pairs (d, p): chi_d(p) = -1 with p = 2 or p a prime of N not dividing d."""
    return [[d, p] for mask, d in twist_characters(ell) for p in [2] + [l for l in ell if d % l] if kronecker(d, p) == -1]


def roots_mod(poly, p):
    if not re.fullmatch(r"[0-9x^*+\- ]+", poly):
        raise SystemExit("unexpected polynomial")
    code = compile(poly.replace("^", "**"), "polynomial", "eval")
    return sum(1 for x in range(p) if eval(code, {"__builtins__": {}}, {"x": x}) % p == 0)


def selmer_summary(description):
    """Dimension and local behaviour of the Selmer group from its basis rows."""
    basis = description["selmer"]
    names = {(0, 0): "1", (0, 1): "5", (1, 0): "-1", (1, 1): "-5"}
    patterns = collections.Counter()
    for mask in range(1, 1 << len(basis)):
        chosen = [basis[i] for i in range(len(basis)) if mask >> i & 1]
        two = sorted(names[tuple(sum(row[0][j][b] for row in chosen) % 2 for b in range(2))] for j in range(len(basis[0][0])))
        negative = sum(sum(row[1][j] for row in chosen) % 2 for j in range(len(basis[0][1])))
        patterns[(tuple(two), negative)] += 1

    def log2(count):
        return (count + 1).bit_length() - 1
    unramified = sum(v for (two, neg), v in patterns.items() if all(t in ("1", "5") for t in two))
    split = sum(v for (two, neg), v in patterns.items() if all(t == "1" for t in two))
    positive = sum(v for (two, neg), v in patterns.items() if neg == 0)
    return {"dim": len(basis), "unramified_at_2": log2(unramified), "split_at_2": log2(split), "totally_positive": log2(positive),
            "patterns": sorted([list(two), neg, v] for (two, neg), v in patterns.items())}


# ---------------------------------------------------------------- algebra

def closure(M, gens):
    cur = echelon([1])
    while True:
        new = echelon(cur + [mul(M, a, g) for a in cur for g in gens])
        if len(new) == len(cur):
            return new
        cur = new


def sub_table(M, sub):
    """A subalgebra containing 1 as a table in the conventions of structure()."""
    basis = [1] + echelon([v & ~1 for v in sub if v & ~1])
    modulo = quotient_coordinates([], basis)
    return basis, modulo, [[modulo(mul(M, a, b)) for b in basis] for a in basis]


def inside(basis, vectors):
    r = rank(basis)
    return all(rank(basis + [v]) == r for v in vectors)


def socle_of(M):
    n = len(M)
    m = [1 << i for i in range(1, n)]
    return echelon(kernel_of(m, [sum(mul(M, a, b) << (k * n) for k, b in enumerate(m)) for a in m]))


def second_socle(M):
    """(s2, the largest rank of mu o phi over the nonzero functionals mu on the socle), with
    phi: Sigma_2/Sigma -> Hom(m/m^2, Sigma), Sigma_2 = {x in m : x m subset Sigma}."""
    s = structure(M)
    n = s["n"]
    m = [1 << i for i in range(1, n)]
    soc = socle_of(M)
    comp = complement(soc, [1 << i for i in range(n)])
    modulo = quotient_coordinates(soc, comp)
    soc2 = echelon(kernel_of(m, [sum(modulo(mul(M, a, b)) << (k * n) for k, b in enumerate(m)) for a in m]))
    extra = complement(soc, soc2)
    gens = complement(s["powers"][1], m)
    best = 0
    for mu in range(1, 1 << len(soc)):
        best = max(best, rank([sum(parity(coords(soc, mul(M, x, a)) & mu) << j for j, a in enumerate(gens)) for x in extra]))
    return len(extra), best


def derivations(M):
    """Basis of Der(R); a derivation is the list of its columns D(b_j)."""
    s = structure(M)
    n = s["n"]
    m = [1 << i for i in range(1, n)]
    gens = complement(s["powers"][1], m)
    nvar = n * (n - 1)
    images = [0] * nvar
    eq = 0
    for g in gens:
        gb = [mul(M, g, 1 << k) for k in range(n)]
        gl = [l for l in range(1, n) if g >> l & 1]
        for j in range(1, n):
            for l in range(1, n):
                if gb[j] >> l & 1:
                    for k in range(n):
                        images[(l - 1) * n + k] ^= 1 << (eq + k)
            for k2 in range(n):
                r = gb[k2]
                while r:
                    low = r & -r
                    images[(j - 1) * n + k2] ^= 1 << (eq + low.bit_length() - 1)
                    r ^= low
            for l in gl:
                for k2 in range(n):
                    r = M[j][k2]
                    while r:
                        low = r & -r
                        images[(l - 1) * n + k2] ^= 1 << (eq + low.bit_length() - 1)
                        r ^= low
            eq += n
    mask = (1 << n) - 1
    return [[0] + [(sol >> ((j - 1) * n)) & mask for j in range(1, n)] for sol in kernel_of([1 << v for v in range(nvar)], images)]


def is_derivation(M, D):
    n = len(M)
    return D[0] == 0 and all(combine(D, M[i][j]) == mul(M, 1 << i, D[j]) ^ mul(M, 1 << j, D[i])
                             for i in range(n) for j in range(i, n))


def add(P, Q):
    return [a ^ b for a, b in zip(P, Q)]


def constrained_derivation(basis, n, constraints):
    """(a derivation with D(t) = target for all constraints, or None; the dimension of the solution space)."""
    d = len(basis)
    images = [sum(combine(B, t) << (i * n) for i, (t, _) in enumerate(constraints)) for B in basis]
    images.append(sum(target << (i * n) for i, (_, target) in enumerate(constraints)))
    ker = kernel_of([1 << v for v in range(d + 1)], images)
    particular = [k for k in ker if k >> d & 1]
    if not particular:
        return None, 0
    D = [0] * n
    for i in range(d):
        if particular[0] >> i & 1:
            D = add(D, basis[i])
    return D, len(ker) - 1


def certify_grading(M, maps, generators, degrees):
    """A grading of the whole algebra by (Z/2)^k, checked without using that the k given linear maps are derivations.

    The part A_g is the common eigenspace of the maps for the eigenvalues given by the bits of g.  Checked: the parts
    have dimensions adding up to n and together span the algebra, so that a basis of homogeneous elements exists;
    1 lies in A_0; the product of every two elements of that basis lies in the part of the sum of their degrees;
    and the given generators lie in the parts of the given degrees and generate the algebra."""
    n = len(M)
    parts = []
    for g in range(1 << len(maps)):
        cur = [1 << i for i in range(n)]
        for i, D in enumerate(maps):
            cur = echelon(kernel_of(cur, [combine(D, v) ^ (v if g >> i & 1 else 0) for v in cur]))
        parts.append(cur)
    basis = [(g, v) for g, part in enumerate(parts) for v in part]
    spans = len(basis) == n and rank([v for _, v in basis]) == n
    return {"dims": [len(part) for part in parts], "homogeneous_basis": spans, "one_in_degree_0": inside(parts[0], [1]),
            "products_of_basis": spans and all(inside(parts[g ^ h], [mul(M, x, y)]) for g, x in basis for h, y in basis),
            "generators_homogeneous": all(inside(parts[g], [x]) for x, g in zip(generators, degrees)),
            "generators_generate": len(closure(M, generators)) == n}


def legendre(d, p):
    """(d/p) for an odd prime p and any integer d."""
    if d % p == 0:
        return 0
    return 1 if pow(d % p, (p - 1) // 2, p) == 1 else -1


def twist_derivation_exists(M, basis, ops, primes, character, skip=()):
    """Is there a derivation D with D(T_p) = T_p if character(p) = -1 and 0 if character(p) = 1, for the named
    primes p with character(p) != 0 outside skip?  For the algebra of dimension 1 the only derivation is 0."""
    n = len(M)
    constraints = [(ops[p], ops[p] if character(p) == -1 else 0) for p in primes if p not in skip and character(p)]
    if n == 1:
        return all(target == 0 for _, target in constraints)
    return constrained_derivation(basis, n, constraints)[0] is not None


def conductor(M, sub, y):
    """The largest ideal of sub[y] inside the subalgebra sub."""
    n = len(M)
    cur = list(sub)
    while True:
        comp = complement(cur, [1 << i for i in range(n)])
        modulo = quotient_coordinates(cur, comp)
        ker = echelon(kernel_of(cur, [modulo(mul(M, a, y)) for a in cur]))
        if len(ker) == len(cur):
            return ker
        cur = ker


def graded_free_witness(M, seed, trials=60):
    """A derivation D with D^2 = D whose even part A_0 = ker D has dimension n/2 and A_1 = a A_0 for some a, found
    by a seeded search; returns the socle dimension of A_0, or None if the search finds no such D.

    For 2^k >= n the power D^(2^k) of a derivation is a semisimple derivation, and the sum of its orbit under
    squaring is a derivation with D^2 = D."""
    n = len(M)
    if n % 2:
        return None
    basis = derivations(M)
    rng = random.Random(seed)
    for trial in range(trials):
        D = [0] * n
        for B in basis:
            if rng.getrandbits(1):
                D = add(D, B)
        q = 1
        while q < n:
            D = [combine(D, col) for col in D]
            q *= 2
        if not any(D):
            continue
        total, cur = [0] * n, D
        for _ in range(64):
            total = add(total, cur)
            cur = [combine(cur, col) for col in cur]
            if cur == D:
                break
        else:
            raise SystemExit("no period under squaring")
        if [combine(total, col) for col in total] != total or not is_derivation(M, total):
            raise SystemExit("the orbit sum is not a derivation with D^2 = D")
        odd = echelon(total)
        even = echelon(kernel_of([1 << i for i in range(n)], total))
        if 2 * len(even) == n and any(rank([mul(M, a, v) for v in even]) == len(odd) and inside(odd, [mul(M, a, v) for v in even]) for a in odd):
            return structure(sub_table(M, even)[2])["t"]
    return None


def sampled_max_rank(M, seed):
    rng = random.Random(seed)
    n = len(M)
    forms = [rng.getrandbits(n) for _ in range(SAMPLES)]
    best = max(forms, key=lambda lam: slice_rank(M, lam))
    return slice_rank(M, best), best, forms


def exact_top_rank(M, seed):
    """The largest slice rank over F_2, by the reduction formula over all functionals on m^2, and a reason why it
    is the largest over every extension field: it is the type bound, or a subspace I with all products zero and
    2(n - dim I) equal to it is exhibited ("square_zero").  The subspace is found with forced_core and
    isotropic_subspaces and then verified directly; None if no reason was found."""
    s = structure(M)
    n, t = s["n"], s["t"]
    profile = profile_from(n, s["e"], gram_distribution(M, s, 20))
    top = max(r for r, c in enumerate(profile) if c)
    out = {"max_rank": top, "type_bound": n - t + 1, "certified": None, "profile": profile}
    if top == n - t + 1:
        out["certified"] = "type_bound"
        return out
    if top % 2:
        return out
    rng = random.Random(seed)
    lams = []
    for _ in range(200000):
        lam = rng.getrandbits(n)
        if slice_rank(M, lam) == top:
            lams.append(lam)
            if len(lams) == 40:
                break
    size = n - top // 2
    J, comp = forced_core(M, size, lams)
    need = size - len(J)
    space = None
    if need == 0:
        space = J
    elif 0 < need <= len(comp):
        found = isotropic_subspaces([[mul(M, a, b) for b in comp] for a in comp], need, n, 200000)
        if found:
            space = J + [combine(comp, c) for c in found[0]]
    if space is not None and len(echelon(space)) == size and all(mul(M, a, b) == 0 for a in space for b in space):
        out.update({"certified": "square_zero", "square_zero_dim": size})
    return out


# ---------------------------------------------------------------- the database records

def database_records(tables, certs, fingerprint):
    by_level = collections.defaultdict(list)
    for f in fingerprint["fields"]:
        by_level[f["level"]].append(f)
    records = []
    grouped = collections.defaultdict(list)
    for r in tables:
        grouped[r["Level"]].append(r)
    for N in sorted(grouped):
        ell = prime_factors(N)
        fields = sorted(by_level.get(N, []), key=lambda f: len(f["cubic"]["selmer"]))
        rows = sorted(grouped[N], key=lambda r: structure(r["M"])["e"])
        for idx, r in enumerate(rows):
            M = r["M"]
            s = structure(M)
            n = s["n"]
            s2, best = second_socle(M)
            cert = certs.get(N) if len(rows) == 1 else None
            delta = 2 * cert["ideal_dim"] - n - 2 if cert else 0
            f = fields[idx] if idx < len(fields) else None
            rec = {"level": N, "factorisation": ell, "n": n, "e": s["e"], "socle": s["t"], "hilbert": s["hilb"],
                   "second_socle": s2, "first_order_rank": best, "deficit": delta,
                   "odd_units": predicted_odd_units(ell) if len(ell) > 1 else []}
            if delta:
                rec["graded_free_even_socle"] = graded_free_witness(M, N)
            if f:
                rec.update({"disc": f["disc"], "polynomial": f["polynomial"],
                            "class_group_quadratic": f["quadratic"]["class_group"], "class_group_cubic": f["cubic"]["class_group"],
                            "selmer_quadratic": selmer_summary(f["quadratic"]), "selmer_cubic": selmer_summary(f["cubic"])})
            records.append(rec)
    return records, by_level


def check_database(tables, certs, fingerprint, records, by_level):
    report(all(f[k]["certified"] == 1 for f in fingerprint["fields"] for k in ("quadratic", "cubic")),
           f"all {len(fingerprint['fields'])} quadratic and cubic class groups in the fingerprint are certified by bnfcertify")
    db = collections.Counter(r["Level"] for r in tables)
    lo, hi = fingerprint["range"]
    prime_db = {N: c for N, c in db.items() if len(prime_factors(N)) == 1}
    comp_db = {N: c for N, c in db.items() if len(prime_factors(N)) > 1}
    cand = collections.Counter(f["level"] for f in fingerprint["fields"])
    prime_cand = {N: c for N, c in cand.items() if len(prime_factors(N)) == 1}
    comp_cand = {N: c for N, c in cand.items() if len(prime_factors(N)) > 1}
    top = max(comp_db)
    report(lo <= min(db) and max(prime_db) <= hi and prime_db == prime_cand,
           f"prime levels: the {len(prime_db)} database levels ({sum(prime_db.values())} records) are exactly the prime N in [{lo}, {hi}] with a "
           "cubic field of discriminant N or -N, = 1 mod 8, in which 2 splits completely, one record per field")
    report(comp_db == {N: c for N, c in comp_cand.items() if N <= top},
           f"composite levels: the {len(comp_db)} database levels are exactly the squarefree composite N <= {top} with such a field; "
           f"{len(comp_cand) - len(comp_db)} further composite levels up to {hi} have one")
    report(all(d not in cand for N in comp_db for d in range(3, N) if N % d == 0),
           "no proper divisor of a composite database level carries such a cubic field, so the residual representation has conductor N")
    law = all(sorted(len(prime_factors(N)) + len(f["cubic"]["selmer"]) for f in by_level[N])
              == sorted(r["e"] for r in records if r["level"] == N) for N in db)
    report(law, "embedding dimension: e = omega(N) + dim Sel_2(K3) on all 153 records (as multisets at level 28279)")
    report(all(r["socle"] == 3 for r in records), "all 153 database tables have socle dimension 3")
    count = collections.Counter((r["deficit"] > 0, r["second_socle"] > r["e"], r["first_order_rank"] == r["second_socle"]) for r in records)
    report(count == {(False, False, True): 131, (True, False, False): 9, (True, True, False): 13},
           "second-socle criterion over F_2: mu o phi is injective for some mu at exactly the 131 tables that attain the type bound; "
           "13 of the 22 deficient tables have dim Sigma_2/Sigma > e")
    triples = collections.Counter((r["e"], r["second_socle"], r["deficit"]) for r in records)
    expected = {(3, 0, 0): 36, (3, 2, 0): 44, (4, 4, 0): 51, (4, 4, 2): 9, (4, 5, 2): 5, (4, 5, 4): 1, (5, 7, 2): 3, (5, 7, 4): 3, (5, 7, 6): 1}
    report(triples == expected, f"(e, dim Sigma_2/Sigma, deficit) takes the values {sorted(expected.items())}")
    report(all(r["deficit"] == 0 for r in records if r["e"] == 3) and all(r["deficit"] > 0 for r in records if r["e"] == 5)
           and collections.Counter(r["e"] for r in records) == {3: 80, 4: 66, 5: 7},
           "the 80 tables with e = 3 attain the type bound and the 7 tables with e = 5 do not; the other 66 have e = 4")
    prime = [r for r in records if len(r["factorisation"]) == 1]
    table = collections.defaultdict(collections.Counter)
    for r in prime:
        sel = r["selmer_cubic"]
        table[("D > 0" if r["disc"] > 0 else "D < 0", sel["dim"], sel["unramified_at_2"], sel["split_at_2"])][r["deficit"]] += 1
    print("     prime levels, (sign of D, dim Sel_2(K3), log2 #unramified at 2, log2 #split at 2) -> {deficit: records}:")
    for key in sorted(table):
        print("       ", key, dict(sorted(table[key].items())))
    split = sorted(r["level"] for r in prime if r["selmer_cubic"]["split_at_2"] > 0)
    report(split == [25409, 32009, 37087] and all(r["deficit"] > 0 for r in prime if r["level"] in split),
           "prime levels: Sel_2(K3) has a nonzero class that is a square at all three primes above 2 exactly at 25409, 32009 and 37087, all deficient")
    deficient = [r for r in records if r["deficit"]]
    graded = sorted(r["level"] for r in deficient if r["graded_free_even_socle"])
    report(len(deficient) == 22 and graded == sorted([25409, 32009] + [r["level"] for r in records if len(r["factorisation"]) > 1])
           and all(r["graded_free_even_socle"] in (None, 3) for r in deficient),
           "a seeded search finds a grading with A = A_0 + a A_0 free of rank two over A_0, dim soc A_0 = 3, at 15 of the 22 deficient tables: "
           "the 13 composite levels, 25409 and 32009")
    comp = [r for r in records if len(r["factorisation"]) > 1]
    report(all(r["deficit"] > 0 and r["odd_units"] for r in comp),
           f"all {len(comp)} composite database levels are deficient and each has a character chi_d, d | N, with chi_d(p) = -1 for p = 2 or p | N/d")
    rng = random.Random(1)
    ok = True
    for r in tables:
        M = r["M"]
        s = structure(M)
        n = s["n"]
        soc = socle_of(M)
        m = [1 << i for i in range(1, n)]
        comp_s = complement(soc, [1 << i for i in range(n)])
        modulo = quotient_coordinates(soc, comp_s)
        extra = complement(soc, echelon(kernel_of(m, [sum(modulo(mul(M, a, b)) << (k * n) for k, b in enumerate(m)) for a in m])))
        gens = complement(s["powers"][1], m)
        for _ in range(20):
            lam = rng.getrandbits(n)
            mu = sum(parity(v & lam) << i for i, v in enumerate(soc))
            kernel = len(extra) - rank([sum(parity(coords(soc, mul(M, x, a)) & mu) << j for j, a in enumerate(gens)) for x in extra])
            ok = ok and slice_rank(M, lam) <= n - s["t"] + 1 - kernel
    report(ok, "rank B_lambda <= n - t + 1 - dim ker(mu o phi) on 20 random forms of each table")


# ---------------------------------------------------------------- replayed blocks

def residual_eigenvalues(poly, N, primes):
    return [1 if p == 2 or N % p == 0 else (1 if roots_mod(poly, p) == 0 else 0) for p in primes]


def analyse_block(N, ell, primes, block, deficit_known):
    M = block["M"]
    s = structure(M)
    n, t = s["n"], s["t"]
    ops = {p: x ^ e for p, x, e in zip(primes, block["named"], block["eigen"])}
    anemic = [p for p in primes if p != 2 and N % p]
    out = {"level": N, "factorisation": ell, "n": n, "e": s["e"], "socle": t, "hilbert": s["hilb"]}
    # the anemic subalgebra and the weight-one dimension
    Tp = closure(M, [ops[p] for p in anemic])
    w = n - len(Tp)
    _, _, table = sub_table(M, Tp)
    sp = structure(table)
    c = conductor(M, Tp, ops[2])
    out.update({"generated_by_named": len(closure(M, list(ops.values()))) == n, "weight_one_dimension": w,
                "anemic": {"dim": len(Tp), "e": sp["e"], "socle": sp["t"], "hilbert": sp["hilb"]},
                "conductor_dim": len(c), "level_operators_in_anemic": all(inside(Tp, [ops[l]]) for l in ell),
                "level_operators": {str(l): {"square_zero": mul(M, ops[l] ^ 1, ops[l] ^ 1) == 0,
                                             "ideal_dim": rank([mul(M, ops[l] ^ 1, 1 << i) for i in range(n)])} for l in ell}})
    # twist gradings
    basis = derivations(M)
    out["derivation_dim"] = len(basis)
    chars = twist_characters(ell)
    D = {}
    twists = []
    for mask, d in chars:
        constraints = [(ops[p], ops[p] if kronecker(d, p) == -1 else 0) for p in primes if d % p]
        der, freedom = constrained_derivation(basis, n, constraints)
        entry = {"disc": d, "exists": der is not None, "unique": der is not None and freedom == 0}
        if der is not None:
            D[mask] = der
            entry["toral"] = [combine(der, col) for col in der] == der and is_derivation(M, der)
            entry["even_dim"] = n - rank(der)
            entry["degree_of_T2"] = 1 if kronecker(d, 2) == -1 else 0
            entry["ramified_level_operators"] = {str(l): (0 if combine(der, ops[l]) == 0 else 1 if combine(der, ops[l]) == ops[l] else None)
                                                 for l in ell if d % l == 0}
        twists.append(entry)
    out["twists"] = twists
    out["twists_additive"] = len(D) == len(chars) and all(add(D[a], D[b]) == D[a ^ b] for a in D for b in D if a != b)
    # the grading on the whole block by the dual of the characters, with T_2 and the T_p, p prime to 2N, as generators
    if len(D) == len(chars):
        outside = [p for p in primes if N % p]
        out["grading"] = certify_grading(M, [D[1 << i] for i in range(len(ell))], [ops[p] for p in outside],
                                         [sum((kronecker(star(l), p) == -1) << i for i, l in enumerate(ell)) for p in outside])
    # characters ramified at 2: discriminants -4 d*, 8 d*, -8 d* for d | N, with T_2 left free
    ramified_at_2 = [two * d for two in (-4, 8, -8) for d in [1] + [d for _, d in chars]]
    out["ramified_at_2"] = {"tested": len(ramified_at_2),
                            "exist": sorted(d for d in ramified_at_2
                                            if twist_derivation_exists(M, basis, ops, primes, lambda p, d=d: legendre(d, p), skip=(2,)))}
    # units of odd degree: characters chi_1..chi_r and units u_1..u_r, homogeneous for all of them, with an
    # invertible degree matrix.  A named operator is a unit exactly when its eigenvalue is 1.
    units = {p: ops[p] for p, ev in zip(primes, block["eigen"]) if ev}
    if any(p not in units for p in [2] + ell):
        raise SystemExit("T_2 and the U_l are expected to have eigenvalue 1")

    def degree(mask, p):
        img = combine(D[mask], units[p])
        return 0 if img == 0 else 1 if img == units[p] else None
    best = (0, [], [])
    for k in range(len(ell), 0, -1):
        for subset in itertools.combinations(sorted(D), k):
            if rank(list(subset)) < k:
                continue
            good = [p for p in units if all(degree(mask, p) is not None for mask in subset)]
            chosen, rows = [], []
            for p in good:
                vec = sum(degree(mask, p) << i for i, mask in enumerate(subset))
                if rank(rows + [vec]) > len(rows):
                    rows.append(vec)
                    chosen.append(p)
            if len(chosen) == k and k > best[0]:
                best = (k, list(subset), chosen)
        if best[0]:
            break
    r, subset, chosen = best
    type_bound = n - t + 1
    out["unit_rank"] = r
    # T_2 and the U_l of odd degree, and the other named units of odd degree, as pairs (discriminant, prime)
    out["odd_units"] = sorted([d, p] for mask, d in chars if mask in D for p in [2] + ell if d % p and degree(mask, p) == 1)
    out["odd_units_prime_to_level"] = sorted([d, p] for mask, d in chars if mask in D for p in units
                                             if p != 2 and N % p and degree(mask, p) == 1)
    out["units_follow_characters"] = all(degree(mask, p) == (1 if kronecker(d, p) == -1 else 0)
                                         for mask, d in chars if mask in D for p in units if d % p)
    even = [1 << i for i in range(n)]
    for mask in subset:
        even = echelon(kernel_of(even, [combine(D[mask], v) for v in even]))
    _, _, even_table = sub_table(M, even)
    se = structure(even_table)
    monomials = [1]
    for p in chosen:
        monomials += [mul(M, a, units[p]) for a in monomials]
    free = len(even) << r == n and rank([mul(M, a, v) for a in monomials for v in even]) == n
    exact = exact_top_rank(even_table, N)
    out.update({"unit_characters": [d for mask, d in chars if mask in subset], "units": chosen,
                "even_part": {"dim": len(even), "socle": se["t"], "e": se["e"], "hilbert": se["hilb"],
                              "second_socle": second_socle(even_table)[0], "derivation_dim": len(derivations(even_table)), **exact},
                "free_over_even_part": free})
    if r:
        out["unit_bound"] = n - (1 << r) * (se["t"] - 1)
    top, witness, forms = sampled_max_rank(M, N)
    out.update({"type_bound": type_bound, "sampled_max_rank": top})
    # By the proposition on free extensions the largest slice rank of the block is 2^r times that of the even part
    # when the block is free over it with the same socle dimension and the even part's value is certified.
    product = exact["max_rank"] << r if free and se["t"] == t and exact["certified"] else None
    out["even_part_product"] = product
    if deficit_known is not None:
        out["max_rank"] = type_bound - deficit_known
    else:
        out["max_rank"] = product
    # the named operators against the square-zero ideals of maximal dimension
    if out["max_rank"] is not None and out["max_rank"] < type_bound and out["max_rank"] == top:
        tight = n - top // 2
        J, comp = forced_core(M, tight, [witness] + forms[:400])
        X = echelon(J + comp)
        out["tight"] = {"dim": tight, "core_dim": len(J), "X_dim": len(X),
                        "in_X": {("T2" if p == 2 else f"U{p}"): inside(X, [units[p] ^ 1]) for p in [2] + ell},
                        "conductor_in_X": inside(X, c)}
    return out


def find_block(rec, target_eigen):
    hits = [b for b in rec["blocks"] if b["eigen"] == target_eigen]
    return hits[0] if len(hits) == 1 else None


def replayed_blocks(by_level, records):
    known = collections.defaultdict(list)
    for r in records:
        known[r["level"]].append(r)
    blocks = []
    for path in sorted((DATA / "named").glob("named_*.json"), key=lambda p: int(p.stem.split("_")[1])):
        rec = json.loads(path.read_text())
        N, primes, ell = rec["level"], rec["primes"], rec["level_primes"]
        for f in by_level.get(N, []):
            block = find_block(rec, residual_eigenvalues(f["polynomial"], N, primes))
            if block is None:
                blocks.append({"level": N, "disc": f["disc"], "found": False})
                continue
            in_db = N in known
            deficit = known[N][0]["deficit"] if in_db and len(known[N]) == 1 else None
            out = analyse_block(N, ell, primes, block, deficit)
            out.update({"disc": f["disc"], "found": True, "in_database": in_db, "primes": primes,
                        "selmer_dim": len(f["cubic"]["selmer"]),
                        "class_group_quadratic": f["quadratic"]["class_group"], "class_group_cubic": f["cubic"]["class_group"],
                        "matches_database": in_db and any(r["n"] == out["n"] and r["hilbert"] == out["hilbert"] for r in known[N])})
            blocks.append(out)
    return blocks


def check_even_part_7223(blocks, tables):
    """The even part at level 7223 against the database table at the prime level 32009."""
    a0 = next(b for b in blocks if b["level"] == 7223)["even_part"]
    M = next(r["M"] for r in tables if r["Level"] == 32009)
    s = structure(M)
    profile = profile_from(s["n"], s["e"], gram_distribution(M, s, 20))
    report(a0["hilbert"] == s["hilb"] == [1, 4, 5, 2] and a0["profile"] == profile and a0["second_socle"] == second_socle(M)[0] == 5
           and (a0["derivation_dim"], len(derivations(M))) == (35, 38),
           "the even part at level 7223 and the database table at level 32009 have Hilbert function (1,4,5,2), the same slice profile "
           "over F_2 and second socle of dimension 5, and derivation spaces of dimensions 35 and 38, so they are not isomorphic")


def two_part(cyc):
    out = 1
    for c in cyc:
        out *= c & -c
    return out


def check_replayed(blocks, records):
    report(all(b["found"] for b in blocks), f"each of the {len(blocks)} replayed levels has exactly one block whose eigenvalues "
           "are the traces of the S_3 representation of the cubic field (T_2 and U_l with eigenvalue 1)")
    blocks = [b for b in blocks if b["found"]]
    db = [b for b in blocks if b["in_database"]]
    fresh = [b for b in blocks if not b["in_database"]]
    report(all(b["matches_database"] for b in db), f"at the {len(db)} replayed database levels that block has the dimension and Hilbert function of the database table")
    report(all(b["generated_by_named"] for b in blocks), "the named operators generate every replayed block")
    report(all(b["level_operators_in_anemic"] and all(x["square_zero"] for x in b["level_operators"].values()) for b in blocks),
           "U_l lies in the algebra T' of the T_p (p odd, p not dividing N) and (U_l - 1)^2 = 0, at every replayed block")
    comp = [b for b in blocks if len(b["factorisation"]) > 1]
    report(all(2 * x["ideal_dim"] == b["n"] for b in comp for x in b["level_operators"].values()),
           f"at the {len(comp)} replayed composite levels the block is free over F_2[U_l] for each l | N")
    report(all(b["anemic"]["e"] == b["e"] - 1 and b["conductor_dim"] == b["n"] - 2 * b["weight_one_dimension"] for b in blocks),
           "T' has embedding dimension e - 1 and the conductor of T in T' has dimension n - 2w, at every replayed block")
    report(all(b["anemic"]["socle"] == 2 for b in db), f"T' has socle dimension 2 at the {len(db)} replayed database levels")
    print("     socle dimension of T' at the levels outside the database:", {b["level"]: b["anemic"]["socle"] for b in fresh})
    odd_cubic = [b for b in blocks if b["disc"] < 0 and two_part(b["class_group_cubic"]) == 1]
    report(all(b["weight_one_dimension"] == two_part(b["class_group_quadratic"]) for b in odd_cubic),
           f"w = dim T - dim T' is the order of the 2-Sylow subgroup of Cl(Q(sqrt D)) at the {len(odd_cubic)} replayed levels with D < 0 and Cl(K3) of odd order")
    print("     other replayed levels (level, D, w, Cl(k), Cl(K3)):",
          [(b["level"], b["disc"], b["weight_one_dimension"], b["class_group_quadratic"], b["class_group_cubic"]) for b in blocks if b not in odd_cubic])
    report(all(len(b["twists"]) == (1 << len(b["factorisation"])) - 1 and all(x["exists"] and x["unique"] and x["toral"] for x in b["twists"])
               and b["twists_additive"] for b in blocks),
           "twist gradings: for every chi_d, d | N, d > 1, there is exactly one derivation D with D(T_p) = [chi_d(p) = -1] T_p for all named "
           "primes p not dividing d (T_2 and U_l included); D^2 = D, and D for chi chi' is the sum, at every replayed block")
    report(all("grading" in b and all(v is True for k, v in b["grading"].items() if k != "dims") and sum(b["grading"]["dims"]) == b["n"]
               for b in blocks),
           "the grading by the dual of the characters chi_d, d | N, is certified on the entire block without using the derivation "
           "property: a basis of homogeneous elements, 1 in degree 0, all products of basis elements in the degree of the sum, and "
           "homogeneous generators T_2 and T_p (p <= 37 prime to N) in the degrees (chi_l(p))_l")
    report(all(b["ramified_at_2"]["exist"] == [] for b in blocks) and sum(b["ramified_at_2"]["tested"] for b in blocks) == 240,
           "for none of the 240 characters of discriminant -4d*, 8d* or -8d*, d | N, does a replayed block have a derivation with "
           "D(T_p) = [chi(p) = -1] T_p for the named odd primes p prime to d, T_2 left free")
    special = {b["level"]: [l for x in b["twists"] for l, v in x["ramified_level_operators"].items() if v is not None and len(prime_factors(abs(x["disc"]))) == 1]
               for b in blocks}
    print("     levels where U_l is homogeneous for the character ramified only at l:", {N: v for N, v in special.items() if v})
    prime = [b for b in blocks if len(b["factorisation"]) == 1]
    report(all(b["units_follow_characters"] for b in blocks),
           "a named operator with eigenvalue 1 has odd degree for chi_d, d prime to it, exactly when chi_d of it is -1")
    report(all(sorted(b["odd_units"]) == sorted(predicted_odd_units(b["factorisation"])) for b in comp),
           "T_2 or U_l has odd degree for chi_d, d prime to it, exactly when chi_d(2) = -1 or chi_d(l) = -1")
    report(all(b["odd_units_prime_to_level"] and b["unit_rank"] == len(b["factorisation"]) - 1 for b in comp)
           and all(b["unit_rank"] == 0 and not b["odd_units"] and not b["odd_units_prime_to_level"] for b in prime),
           f"at each of the {len(comp)} replayed composite levels some T_p with p <= 37 prime to 2N is a unit of odd degree, and the "
           f"degrees of the named units have rank omega(N) - 1; at the {len(prime)} prime levels no named unit has odd degree")
    report(all(b["free_over_even_part"] and b["even_part"]["socle"] == b["socle"] and b["even_part"]["dim"] << b["unit_rank"] == b["n"]
               for b in blocks),
           "every replayed block is free of rank 2^r over its even part A_0, r = omega(N) - 1, and A_0 has socle dimension 3")
    report(all(b["even_part"]["certified"] for b in blocks),
           "the largest slice rank of A_0 over F_2, found by exhaustion, is its type bound or is capped by a square-zero subspace, "
           "so it is the largest over every extension field")
    report(all(b["max_rank"] == b["even_part_product"] == b["sampled_max_rank"] for b in db),
           f"at the {len(db)} replayed database levels the largest slice rank of the table is 2^r times that of A_0, and a sampled form attains it")
    report(all(b["max_rank"] == b["sampled_max_rank"] for b in fresh),
           "at the levels outside the database a sampled form attains 2^r times the largest slice rank of A_0")
    short = {b["level"]: b["even_part"]["type_bound"] - b["even_part"]["max_rank"] for b in comp
             if b["even_part"]["max_rank"] < b["even_part"]["type_bound"]}
    report(short == {7223: 2} and all(b["max_rank"] == b["unit_bound"] for b in comp if b["level"] not in short),
           "A_0 attains its type bound at every replayed composite level except 7223, where it falls short by 2; elsewhere the "
           "bound n - 2^r (t - 1) is the largest slice rank of the block")
    report({b["level"]: b["type_bound"] - b["max_rank"] for b in comp if b["type_bound"] - b["max_rank"] != 2} == {3471: 6, 7223: 6},
           "deficits at the replayed composite levels: 6 at 3471 and at 7223, and 2 at the other fifteen")
    quiet = sorted(b["level"] for b in comp if not b["odd_units"])
    report(quiet == [7223], "7223 is the only replayed composite level at which T_2 and every U_l have even degree for all characters prime to them")
    tight = [b for b in db if "tight" in b]
    report(all(not any(b["tight"]["in_X"].values()) for b in tight if len(b["factorisation"]) > 1),
           "at the replayed composite database levels neither T_2 - 1 nor any U_l - 1 lies in X, hence in no square-zero ideal of maximal dimension")
    for b in fresh:
        print(f"     fresh level {b['level']}: n={b['n']}, e={b['e']}, socle {b['socle']}, Hilbert {b['hilbert']}, w={b['weight_one_dimension']}, "
              f"unit rank {b['unit_rank']}, type bound {b['type_bound']}, unit bound {b.get('unit_bound')}, largest rank {b['max_rank']}, "
              f"A_0: dimension {b['even_part']['dim']}, largest rank {b['even_part']['max_rank']} of {b['even_part']['type_bound']} "
              f"({b['even_part']['certified']})")
    return fresh


def check_predictions(fresh, by_level):
    predictions = json.loads((DATA / "fresh_level_predictions.json").read_text())["predictions"]
    outcomes = []
    done = {b["level"]: b for b in fresh}
    for p in predictions:
        N = p["level"]
        ell = prime_factors(N)
        f = by_level[N][0]
        consistent = (p["factorisation"] == ell and p["disc"] == f["disc"] and p["selmer_dim"] == len(f["cubic"]["selmer"])
                      and p["embedding_dimension"] == len(ell) + p["selmer_dim"]
                      and sorted(map(tuple, ([u["character"], u["operator"]] for u in p["odd_units"])))
                      == sorted(map(tuple, (u for u in predicted_odd_units(ell) if len(prime_factors(abs(u[0]))) == 1)))
                      and p["deficient"] == bool(p["odd_units"]))
        report(consistent, f"the prediction for level {N} is the one the stated rules give from the class-field fingerprint")
        if N not in done:
            outcomes.append({"level": N, "computed": False})
            continue
        b = done[N]
        deficient = None if b["max_rank"] is None else b["max_rank"] < b["type_bound"]
        # U_l of odd degree and U_l^2 = 1 give A = A_0 tensor F_2[x]/(x^2) with x = U_l - 1
        split = sorted({p for d, p in b["odd_units"] if p != 2 and b["level_operators"][str(p)]["square_zero"]})
        result = {"level": N, "computed": True,
                  "embedding_dimension": [p["embedding_dimension"], b["e"]], "socle": [p["socle"], b["socle"]],
                  "deficient": [p["deficient"], deficient],
                  "max_rank": b["max_rank"], "type_bound": b["type_bound"]}
        if "weight_one_dimension" in p:
            result["weight_one_dimension"] = [p["weight_one_dimension"], b["weight_one_dimension"]]
        if "tensor_split_by" in p:
            result["tensor_split_by"] = [p["tensor_split_by"], sorted(split)]
        result["twist_gradings"] = all(x["exists"] and x["unique"] and x["toral"] for x in b["twists"])
        result["confirmed"] = sorted(k for k, v in result.items() if isinstance(v, list) and len(v) == 2 and v[0] == v[1])
        result["refuted"] = sorted(k for k, v in result.items() if isinstance(v, list) and len(v) == 2 and v[1] is not None and v[0] != v[1]
                                   and k in ("embedding_dimension", "socle", "deficient", "weight_one_dimension", "tensor_split_by"))
        result["undetermined"] = sorted(k for k, v in result.items() if isinstance(v, list) and len(v) == 2 and v[1] is None)
        outcomes.append(result)
        print(f"     level {N}: confirmed {result['confirmed']}, refuted {result['refuted']}, twist gradings {result['twist_gradings']}")
    return outcomes


def stored_block_twists():
    """Every block of every stored level against the cubic fields of data/block_fields.json.

    A block whose T_p, p prime to 2N, all have eigenvalue 0 is recorded as reducible.  Any other block is matched to
    the fields of the list at its level by those eigenvalues, and the divisors d > 1 of N for which a derivation
    with D(T_p) = [chi_d(p) = -1] T_p for the named p prime to d exists are recorded."""
    listed = json.loads((DATA / "block_fields.json").read_text())
    out = []
    for path in sorted((DATA / "named").glob("named_*.json"), key=lambda p: int(p.stem.split("_")[1])):
        rec = json.loads(path.read_text())
        N, primes, ell = rec["level"], rec["primes"], rec["level_primes"]
        if N not in listed["levels"]:
            continue
        good = [i for i, p in enumerate(primes) if p != 2 and N % p]
        candidates = [f for f in listed["fields"] if f["level"] == N]
        for block in rec["blocks"]:
            M = block["M"]
            n = len(M)
            ops = {p: x ^ e for p, x, e in zip(primes, block["named"], block["eigen"])}
            basis = derivations(M) if n > 1 else []
            exists = sorted(d for _, d in twist_characters(ell)
                            if twist_derivation_exists(M, basis, ops, primes, lambda p, d=d: kronecker(d, p)))
            entry = {"level": N, "n": n, "socle": structure(M)["t"], "eigenvalue_of_T2": block["eigen"][0],
                     "reducible": not any(block["eigen"][i] for i in good), "derivations_exist": exists}
            if not entry["reducible"]:
                hits = [f["disc"] for f in candidates
                        if all(block["eigen"][i] == (1 if roots_mod(f["polynomial"], primes[i]) == 0 else 0) for i in good)]
                entry["field_discriminants"] = hits
                if len(hits) == 1:
                    odd = abs(hits[0])
                    while odd % 2 == 0:
                        odd //= 2
                    entry["odd_conductor"] = odd
                    entry["predicted"] = sorted(d for _, d in twist_characters(ell) if odd % abs(d) == 0)
            out.append(entry)
    return out


def check_conductor_law(entries):
    irreducible = [x for x in entries if not x["reducible"]]
    matched = [x for x in irreducible if len(x["field_discriminants"]) == 1]
    partial = [x for x in matched if x["odd_conductor"] != x["level"]]
    report(len(matched) == len(irreducible),
           f"each of the {len(irreducible)} stored blocks with a unit T_p, p prime to 2N, has the eigenvalues of exactly one cubic field "
           "of data/block_fields.json")
    report(all(x["derivations_exist"] == x["predicted"] for x in matched),
           f"conductor law on the {len(matched)} matched blocks: the derivation for chi_d exists exactly when d divides the odd part of "
           f"the discriminant of the field; at {len(partial)} of them that odd part is a proper divisor of N")
    print("     blocks whose field is unramified at a prime of N (level, n, odd conductor, d with a derivation):",
          [(x["level"], x["n"], x["odd_conductor"], x["derivations_exist"]) for x in partial])
    print("     reducible blocks (level, n, d with a derivation):",
          [(x["level"], x["n"], x["derivations_exist"]) for x in entries if x["reducible"]])


def check_even_part_predictions(blocks, by_level):
    """Outcomes for data/even_part_predictions.json.  A refuted prediction is reported and is not a failure of the
    checker; an inconsistency between the file and the class-field list is."""
    predictions = json.loads((DATA / "even_part_predictions.json").read_text())["predictions"]
    consistent = True
    for p in predictions:
        f = by_level[p["level"]][0]
        ell = prime_factors(p["level"])
        consistent = consistent and (len(by_level[p["level"]]) == 1 and p["factorisation"] == ell and p["disc"] == f["disc"]
                                     and p["selmer_dim"] == len(f["cubic"]["selmer"])
                                     and p["embedding_dimension"] == p["even_part_embedding_dimension"] == len(ell) + p["selmer_dim"]
                                     and not predicted_odd_units(ell)
                                     and p.get("confounded_by_embedding_dimension_5", False) == (p["embedding_dimension"] == 5)
                                     and ("weight_one_dimension" in p) == (two_part(f["cubic"]["class_group"]) == 1)
                                     and p.get("weight_one_dimension", two_part(f["quadratic"]["class_group"]))
                                     == two_part(f["quadratic"]["class_group"]))
    report(consistent, f"the {len(predictions)} predictions of even_part_predictions.json are the ones its rules give from the class-field list")
    done = {b["level"]: b for b in blocks}
    outcomes = []
    for p in predictions:
        N = p["level"]
        if N not in done:
            outcomes.append({"level": N, "computed": False})
            continue
        b = done[N]
        if not b["found"]:
            outcomes.append({"level": N, "computed": True, "found": False})
            continue
        a0 = b["even_part"]
        delta0 = a0["type_bound"] - a0["max_rank"]
        result = {"level": N, "computed": True, "found": True,
                  "embedding_dimension": [p["embedding_dimension"], b["e"]], "socle": [p["socle"], b["socle"]],
                  "even_part_embedding_dimension": [p["even_part_embedding_dimension"], a0["e"]],
                  "even_part_socle": [p["even_part_socle"], a0["socle"]],
                  "even_part_deficient": [p["even_part_deficient"], delta0 > 0],
                  "twist_gradings": [True, all(x["exists"] and x["unique"] and x["toral"] for x in b["twists"]) and b["twists_additive"]],
                  "even_operators": [True, not b["odd_units"]],
                  "even_part": {"dim": a0["dim"], "hilbert": a0["hilbert"], "max_rank": a0["max_rank"], "type_bound": a0["type_bound"],
                                "deficit": delta0, "certified": a0["certified"]},
                  "n": b["n"], "hilbert": b["hilbert"], "type_bound": b["type_bound"], "max_rank": b["max_rank"],
                  "sampled_max_rank": b["sampled_max_rank"]}
        if "weight_one_dimension" in p:
            result["weight_one_dimension"] = [p["weight_one_dimension"], b["weight_one_dimension"]]
        if b["max_rank"] is not None:
            result["block_deficit_at_least"] = [p["block_deficit_at_least"], b["type_bound"] - b["max_rank"]]
        pairs = {k: v for k, v in result.items() if isinstance(v, list) and len(v) == 2 and k not in ("hilbert", "block_deficit_at_least")}
        result["confirmed"] = sorted(k for k, v in pairs.items() if v[0] == v[1])
        result["refuted"] = sorted(k for k, v in pairs.items() if v[0] != v[1])
        if "block_deficit_at_least" in result:
            (result["confirmed"] if result["block_deficit_at_least"][1] >= result["block_deficit_at_least"][0] else result["refuted"]).append(
                "block_deficit_at_least")
        outcomes.append(result)
        print(f"     level {N}: A_0 of dimension {a0['dim']}, Hilbert function {a0['hilbert']}, largest slice rank {a0['max_rank']} of "
              f"{a0['type_bound']} ({a0['certified']}); confirmed {result['confirmed']}, refuted {result['refuted']}")
    print(f"     {sum(1 for o in outcomes if o['computed'])} of the {len(predictions)} levels of even_part_predictions.json are computed")
    return outcomes


def main(argv):
    tables = json.loads((DATA / "decoded_gf2_lexdesc.json").read_text())
    certs = {c["level"]: c for c in json.loads((DATA / "singular_factor_certificates.json").read_text())["certificates"]}
    fingerprint = json.loads((DATA / "class_field_fingerprint.json").read_text())
    records, by_level = database_records(tables, certs, fingerprint)
    check_database(tables, certs, fingerprint, records, by_level)
    all_blocks = replayed_blocks(by_level, records)
    # the levels of the second prediction file are reported separately and do not enter the statements on the 21 levels
    second_round = {p["level"] for p in json.loads((DATA / "even_part_predictions.json").read_text())["predictions"]}
    blocks = [b for b in all_blocks if b["level"] not in second_round]
    fresh = check_replayed(blocks, records)
    check_even_part_7223(blocks, tables)
    outcomes = check_predictions(fresh, by_level)
    even_outcomes = check_even_part_predictions([b for b in all_blocks if b["level"] in second_round], by_level)
    stored = stored_block_twists()
    check_conductor_law(stored)
    lo, hi = fingerprint["range"]
    top = max(r["level"] for r in records if len(r["factorisation"]) > 1)
    candidates = [{"level": f["level"], "disc": f["disc"], "factorisation": prime_factors(f["level"]),
                   "predicted_e": len(prime_factors(f["level"])) + len(f["cubic"]["selmer"]),
                   "odd_units": predicted_odd_units(prime_factors(f["level"]))}
                  for f in fingerprint["fields"] if len(prime_factors(f["level"])) > 1 and f["level"] > top]
    dataset = {"description": "Recomputed by check_arithmetic_fingerprints.py --write; see HECKE_SLICE_PROFILES.md for the meaning of the fields.",
               "records": records, "replayed_blocks": all_blocks, "fresh_level_outcomes": outcomes,
               "even_part_prediction_outcomes": even_outcomes, "stored_block_twists": stored,
               "composite_candidates_beyond_database": candidates}
    text = json.dumps(dataset, separators=(",", ":"), sort_keys=True).replace('},{"', '},\n{"') + "\n"
    if "--write" in argv:
        STORED.write_text(text)
        print(f"wrote {STORED.name}")
    else:
        report(STORED.exists() and STORED.read_text() == text, "the recomputed dataset equals data/arithmetic_fingerprint.json")
    without = [c["level"] for c in candidates if not c["odd_units"]]
    report(len(candidates) == 269 and without == [7223, 13823, 14351, 19847, 21623, 21959, 24727, 26207, 26231, 26519, 26791, 32543, 34207, 34559]
           and all(len(c["factorisation"]) == 2 and c["disc"] < 0 for c in candidates if not c["odd_units"]),
           f"of the 269 composite levels of the list beyond the database up to {hi}, chi_d(2) = 1 and chi_d(l) = 1 for all d | N and l | N/d, "
           f"so that T_2 and the U_l are expected to have even degree, at 14 levels, all with two primes and D < 0: {without}")
    composite = [f for f in fingerprint["fields"] if len(prime_factors(f["level"])) > 1]
    report(len(composite) == 282 and not any(selmer_summary(f["cubic"])["split_at_2"] for f in composite),
           "at none of the 282 composite levels of the list does Sel_2(K3) contain a nonzero class that is a square at the three primes "
           "above 2, so that condition does not account for the deficient even part at level 7223")
    two = [f for f in fingerprint["fields"] if len(prime_factors(f["level"])) == 2 and f["disc"] < 0]
    symbols = [all(kronecker(star(l), m) == 1 for l in prime_factors(f["level"]) for m in prime_factors(f["level"]) if l != m) for f in two]
    report(all(any(c % 4 == 0 for c in f["quadratic"]["class_group"]) == s for f, s in zip(two, symbols)),
           f"at the {len(two)} fields of the list with two primes and D < 0, Cl(Q(sqrt D)) has an element of order 4 exactly when "
           "chi_l(l') = chi_l'(l) = 1 (Redei's criterion on this list)")
    print("ALL PASS" if not failures else f"{len(failures)} FAILED")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
