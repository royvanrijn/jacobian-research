#!/usr/bin/env python3
"""Arithmetic fingerprints of the mod-2 Hecke factors: recomputation of the recorded dataset and observations.

    check_arithmetic_fingerprints.py            recompute and compare with data/arithmetic_fingerprint.json
    check_arithmetic_fingerprints.py --write    rewrite data/arithmetic_fingerprint.json

Inputs, all under data/: decoded_gf2_lexdesc.json and singular_factor_certificates.json (the 153 database tables
and the 22 deficiency certificates), class_field_fingerprint.json, block_fields.json, cotangent_symbols.json,
dihedral_quotient.json and nebentypus_congruence.json (PARI output, see fingerprint/), the replayed blocks named/named_<N>.json with named
operators T_2, T_p (p <= 37) and U_l (see replay/), and the prediction files fresh_level_predictions.json and even_part_predictions.json.  Python 3.10 or
later; no other dependency.  The checks are finite computations on these files.  They do not prove the statements
for other levels.  A level of even_part_predictions.json that has been computed is compared with its prediction and
reported; a refuted prediction is not a failure of the checker.
"""
import collections
import functools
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


def square_relations(M, sub, elements):
    """The c in F_2^k for which sum c_i elements[i] lies in the square of the maximal ideal of the local subalgebra
    spanned by sub.  The elements are expected to lie in that maximal ideal."""
    m = echelon([v & ~1 for v in sub if v & ~1])
    m2 = echelon([mul(M, a, b) for a in m for b in m])
    ker = kernel_of([0] * len(m2) + [1 << i for i in range(len(elements))], m2 + list(elements))
    return echelon([c for c in ker if c])


def annihilator(M, sub):
    n = len(M)
    whole = [1 << i for i in range(n)]
    if not sub:
        return whole
    return echelon(kernel_of(whole, [sum(mul(M, v, s) << (k * n) for k, s in enumerate(sub)) for v in whole]))


def meet(a, b):
    """The intersection of the spans of a and b."""
    if not a or not b:
        return []
    both = list(a) + list(b)
    relations = kernel_of([1 << i for i in range(len(both))], both)
    return echelon([x for x in (combine(list(a), c & ((1 << len(a)) - 1)) for c in relations) if x])


def level_operator_ideal(M, u, basis):
    """For u = U_l - 1 in the local algebra with table M: is Ann(u) = (u); the ideal m^2 ^ Ann(m u), its dimension and
    whether all products in it vanish; and whether some derivation D has D(u) = 1.  If A = C[u]/(u^2) for a
    subalgebra C, then d/du is such a derivation.  basis is a basis of the derivations of M."""
    n = len(M)
    m = [1 << i for i in range(1, n)]
    principal = echelon([mul(M, u, 1 << i) for i in range(n)])
    ideal = meet(echelon([mul(M, a, b) for a in m for b in m]), annihilator(M, echelon([mul(M, u, a) for a in m])))
    return {"square_zero_generator": mul(M, u, u) == 0, "principal_dim": len(principal),
            "self_annihilating": same_span(principal, annihilator(M, principal)),
            "dim": len(ideal), "square_zero": all(mul(M, a, b) == 0 for a in ideal for b in ideal),
            "derivation_to_1": n > 1 and constrained_derivation(basis, n, [(u, 1)])[0] is not None}


def even_part_witnesses(M, ops, ell, D, seed):
    """For a level with two primes and each of the two characters chi of prime conductor: the even part A_chi, its
    largest slice rank, its second socle Sigma_2, and for each prime l with u = U_l - 1 in A_chi the ideals
    I = m^2 ^ Ann(m u), which is the kernel of x -> u x modulo the socle on m^2, and I + Sigma_2."""
    n = len(M)
    out = []
    for i, l0 in enumerate(ell):
        if 1 << i not in D:
            continue
        even = echelon(kernel_of([1 << j for j in range(n)], [combine(D[1 << i], 1 << j) for j in range(n)]))
        _, coordinates, T = sub_table(M, even)
        k = len(T)
        s = structure(T)
        m = [1 << j for j in range(1, k)]
        soc = socle_of(T)
        modulo = quotient_coordinates(soc, complement(soc, [1 << j for j in range(k)]))
        sigma2 = echelon(kernel_of(m, [sum(modulo(mul(T, x, a)) << (j * k) for j, a in enumerate(m)) for x in m]))
        m2 = echelon([mul(T, a, b) for a in m for b in m])
        top = exact_top_rank(T, seed)
        entry = {"disc": star(l0), "dim": k, "e": s["e"], "socle": s["t"], "max_rank": top["max_rank"], "type_bound": top["type_bound"],
                 "certified": top["certified"], "second_socle_dim": len(sigma2),
                 "second_socle_squares_zero": all(mul(T, x, x) == 0 for x in sigma2), "ideals": {}}
        for l in ell:
            if not inside(even, [ops[l] ^ 1]):
                continue
            u = coordinates(ops[l] ^ 1)
            ideal = meet(m2, annihilator(T, echelon([mul(T, u, a) for a in m])))
            kernel = echelon(kernel_of(m2, [modulo(mul(T, u, x)) for x in m2]))
            larger = echelon(ideal + sigma2)
            principal = echelon([mul(T, u, 1 << j) for j in range(k)])
            in_principal = len(meet(sigma2, principal))
            entry["ideals"][str(l)] = {"dim": len(ideal), "is_kernel": same_span(ideal, kernel),
                                       "square_zero": all(mul(T, a, b) == 0 for a in ideal for b in ideal),
                                       "with_second_socle_dim": len(larger),
                                       "with_second_socle_square_zero": all(mul(T, a, b) == 0 for a in larger for b in larger),
                                       "principal_is_annihilator": same_span(principal, annihilator(T, [u])),
                                       "second_socle_quotient_contributions": [in_principal - len(soc), len(sigma2) - in_principal]}
        out.append(entry)
    return out


def same_span(a, b):
    return rank(a) == rank(b) == rank(list(a) + list(b))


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
    # cotangent spaces: the relations among the classes of T_p - a_p, p prime to 2N, and of U_l - 1, modulo the
    # square of the maximal ideal of the anemic subalgebra and of the block, and whether T_2 - 1 is a further generator
    rows = anemic + [l for l in ell if inside(Tp, [ops[l]])]
    classes = [ops[p] ^ e for p, e in zip(primes, block["eigen"]) if p in rows]
    rows = [p for p in primes if p in rows]
    whole = [1 << i for i in range(n)]
    out["cotangent"] = {"rows": rows, "anemic": square_relations(M, Tp, classes), "block": square_relations(M, whole, classes),
                        "with_T2": square_relations(M, whole, classes + [ops[2] ^ 1])}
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
    _, even_coordinates, even_table = sub_table(M, even)
    se = structure(even_table)
    even_derivations = derivations(even_table)
    # the ideal m^2 ^ Ann(m (U_l - 1)) in the block and, for the U_l in the even part, in the even part
    out["level_operator_ideal"] = {
        "block": {str(l): level_operator_ideal(M, ops[l] ^ 1, basis) for l in ell},
        "even_part": {str(l): level_operator_ideal(even_table, even_coordinates(ops[l] ^ 1), even_derivations)
                      for l in ell if inside(even, [ops[l] ^ 1])}}
    if len(ell) == 2 and len(D) == len(chars):
        out["even_part_witnesses"] = even_part_witnesses(M, ops, ell, D, N)
    monomials = [1]
    for p in chosen:
        monomials += [mul(M, a, units[p]) for a in monomials]
    free = len(even) << r == n and rank([mul(M, a, v) for a in monomials for v in even]) == n
    exact = exact_top_rank(even_table, N)
    out.update({"unit_characters": [d for mask, d in chars if mask in subset], "units": chosen,
                "even_part": {"dim": len(even), "socle": se["t"], "e": se["e"], "hilbert": se["hilb"],
                              "second_socle": second_socle(even_table)[0], "derivation_dim": len(even_derivations), **exact},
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


def check_cotangent_symbols(blocks, later=False):
    """The cotangent space of the anemic subalgebra against the residue symbols of fingerprint/cotangent_symbols.gp.

    For a block with field F the note proves, from quoted facts, that a combination of the T_p - a_p and U_l - 1 lies in
    the square of the maximal ideal of the anemic subalgebra whenever the same combination of the rows of residue
    symbols vanishes.  Where the anemic subalgebra has embedding dimension e - 1 the two spaces of relations are then
    equal.  Returns one record per block."""
    data = json.loads((DATA / "cotangent_symbols.json").read_text())
    fields = {(f["level"], f["disc"]): f for f in data["fields"]}
    records = []
    for b in blocks:
        f = fields.get((b["level"], b["disc"]))
        if f is None or not b["found"]:
            records.append({"level": b["level"], "disc": b["disc"], "computed": False})
            continue
        symbols = {p: bits for p, _, bits in f["rows"]}
        symbols.update({l: bits for l, bits in f["level_rows"]})
        rows = b["cotangent"]["rows"]
        P = [sum(bit << i for i, bit in enumerate(symbols[p])) for p in rows]
        relations = echelon([c for c in kernel_of([1 << i for i in range(len(rows))], P) if c])
        split = [p for p, t, _ in f["rows"] if t == 1]
        records.append({"level": b["level"], "disc": b["disc"], "computed": True, "rows": len(rows),
                        "all_rows": sorted(rows) == sorted(symbols), "symbol_rank": rank(P),
                        "generators": f["generators"], "e": b["e"], "anemic_e": b["anemic"]["e"],
                        "local": f["even_at_2"] == 1 and not any(f["disc_row"]) and f["generators"] == f["selmer_dim"] + len(b["factorisation"]),
                        "contained_anemic": rank(b["cotangent"]["anemic"] + relations) == rank(b["cotangent"]["anemic"]),
                        "equal_anemic": same_span(relations, b["cotangent"]["anemic"]),
                        "equal_block": same_span(relations, b["cotangent"]["block"]),
                        "T2_new": all(c >> len(rows) == 0 for c in b["cotangent"]["with_T2"]),
                        "split_primes": split})
    done = [r for r in records if r["computed"]]
    if later and not records:
        return records
    which = ("blocks at " + ", ".join(str(r["level"]) for r in records) + " (second prediction file)") if later else f"{len(records)} blocks"
    report(len(done) == len(records) and all(r["local"] and r["all_rows"] for r in done),
           f"cotangent_symbols.json has the field of each of the {which}; its generators of X have even valuation at "
           "the primes above 2, their number is omega(N) + dim Sel_2(K3), and D has trivial symbols")
    report(all(r["contained_anemic"] for r in done),
           "upper bound, as proved: every relation among the rows of residue symbols is a relation among the classes of the "
           "T_p - a_p and U_l - 1 modulo the square of the maximal ideal of the anemic subalgebra")
    report(all(r["equal_anemic"] and r["equal_block"] and r["symbol_rank"] == r["anemic_e"] == r["e"] - 1 == r["generators"] - 1 for r in done),
           f"at all {len(done)} blocks the two spaces of relations are equal, also modulo the square of the maximal ideal of the block, "
           "and the symbols at the primes p <= 37 and at the primes of N have rank e - 1 = dim X - 1")
    report(all(r["T2_new"] for r in done),
           "T_2 - 1 is not a combination of those classes modulo the square of the maximal ideal of the block")
    print("     rows per block:", sorted({r["rows"] for r in done}), "; primes p <= 37 that split completely in K3, with T_p in the "
          "square of the maximal ideal (level, primes):", [(r["level"], r["split_primes"]) for r in done if r["split_primes"]])
    return records


def check_split_primes():
    """The operator T_p at a prime p that splits completely in K3, against the residue symbols at the three primes
    above p.  The note proves, from quoted facts, that T_p = l_1 l_2 + l_2 l_3 + l_3 l_1 modulo the cube of the maximal
    ideal, where l_i is the class in m/m^2 that the residue symbol at the i-th prime above p defines: if that symbol
    is the sum of the rows of some named primes q, then l_i is the sum of the T_q - a_q."""
    data = json.loads((DATA / "cotangent_symbols.json").read_text())
    results = []
    for f in data["fields"]:
        if not f["split_rows"]:
            continue
        N = f["level"]
        rec = json.loads((DATA / "named" / f"named_{N}.json").read_text())
        primes = rec["primes"]
        block = find_block(rec, residual_eigenvalues(f["polynomial"], N, primes))
        if block is None:
            results.append({"level": N, "found": False})
            continue
        M, n = block["M"], len(block["M"])
        nil = {p: x for p, x in zip(primes, block["named"])}
        nil[2] = None
        bits = lambda v: sum(b << i for i, b in enumerate(v))
        symbols = {p: bits(v) for p, t, v in f["rows"] if t != 1}
        symbols.update({l: bits(v) for l, v in f["level_rows"]})
        named = [p for p in primes if p in symbols]
        m = [1 << i for i in range(1, n)]
        m2 = echelon([mul(M, a, b) for a in m for b in m])
        m3 = echelon([mul(M, a, b) for a in m2 for b in m])
        for p, triples, disc in f["split_rows"]:
            classes = []
            for v in triples:
                # the symbol as a sum of rows: a relation among the rows and the symbol with coefficient 1 on the symbol
                ker = kernel_of([1 << i for i in range(len(named) + 1)], [symbols[q] for q in named] + [bits(v)])
                hit = [c for c in ker if c >> len(named) & 1]
                if not hit:
                    classes = None
                    break
                x = 0
                for i, q in enumerate(named):
                    if hit[0] >> i & 1:
                        x ^= nil[q]
                classes.append(x)
            entry = {"level": N, "found": True, "p": p, "disc_symbols_zero": not any(disc), "in_row_span": classes is not None,
                     "triples": triples}
            if classes is not None:
                a, b, c = classes
                predicted = mul(M, a, b) ^ mul(M, b, c) ^ mul(M, c, a)
                entry.update({"T_p_in_m2": inside(m2, [nil[p]]), "T_p_in_m3": inside(m3, [nil[p]]),
                              "predicted_in_m3": inside(m3, [predicted]), "agrees": inside(m3, [nil[p] ^ predicted]),
                              "m2_dim": len(m2), "m3_dim": len(m3)})
            results.append(entry)
    done = [r for r in results if r["found"]]
    report(len(done) == len(results) and all(r["disc_symbols_zero"] and r["in_row_span"] for r in done),
           f"cotangent_symbols.json has {len(done)} pairs (level, p) with p <= 37 split completely in K3; D has trivial symbols at "
           "the primes above p, and each of the three symbols is a sum of rows of named primes")
    agree = [r for r in done if r.get("agrees")]
    print(f"     T_p = l_1 l_2 + l_2 l_3 + l_3 l_1 modulo m^3 holds at {len(agree)} of {len(done)} pairs; "
          "(level, p, agrees, T_p in m^3, predicted in m^3, dim m^2/m^3):",
          [(r["level"], r["p"], r.get("agrees"), r.get("T_p_in_m3"), r.get("predicted_in_m3"), r.get("m2_dim", 0) - r.get("m3_dim", 0)) for r in done])
    return results


def local_relation_forms(f):
    """The quadratic relations of data/pilot/local_relations_prediction.json for one field of cotangent_symbols.json,
    from the field alone.  Coordinates: variable 0 is t = T_2 - 1 and variable i >= 1 is the class of the i-th prime of
    'basis', a set of primes whose rows of symbols are a basis of the rows.  A linear form is a bit mask of variables
    and a quadratic form a frozenset of pairs (i, j), i <= j.  Returns None if a functional is not a sum of rows."""
    bits = lambda v: sum(b << i for i, b in enumerate(v))
    rows = [(p, bits(v)) for p, t, v in f["rows"] if t != 1] + [(l, bits(v)) for l, v in f["level_rows"]]
    basis = []
    for p, v in rows:
        if rank([w for _, w in basis] + [v]) > len(basis):
            basis.append((p, v))

    def form(v):
        ker = kernel_of([1 << i for i in range(len(basis) + 1)], [w for _, w in basis] + [bits(v)])
        hit = [c for c in ker if c >> len(basis) & 1]
        return None if not hit else (hit[0] & ((1 << len(basis)) - 1)) << 1

    def times(a, b):
        out = set()
        for i in range(len(basis) + 1):
            for j in range(len(basis) + 1):
                if a >> i & 1 and b >> j & 1:
                    out ^= {(min(i, j), max(i, j))}
        return frozenset(out)

    e2 = lambda a: times(a[0], a[1]) ^ times(a[1], a[2]) ^ times(a[2], a[0])
    eps = [form(e) for e, g in f["two_adic"]]
    gam = [form(g) for e, g in f["two_adic"]]
    level = [form(v) for l, v in f["level_rows"]]
    signs = [form(s) for s in f["real_signs"]] if f["disc"] > 0 else []
    if any(x is None for x in eps + gam + level + signs):
        return None
    t = 1
    rel = {"inertia_at_2": e2(eps), "frobenius_at_2": e2(gam) ^ times(t, t)}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        rel[f"mixed_at_2_{i + 1}{j + 1}"] = times(eps[i], gam[j]) ^ times(eps[j], gam[i]) ^ times(t, eps[i] ^ eps[j])
    rel["mixed_at_2_last"] = times(eps[0], gam[1]) ^ times(eps[0], gam[2]) ^ times(eps[2], gam[1]) ^ times(t, eps[2])
    for (l, _), u in zip(f["level_rows"], level):
        rel[f"level_{l}"] = times(u, u)
    if signs:
        rel["infinity"] = e2(signs)
    return {"basis": [p for p, _ in basis], "relations": rel, "eps": eps, "gam": gam, "signs": signs, "level": level}


def form_rank(forms, nvars):
    index = {(i, j): k for k, (i, j) in enumerate((i, j) for i in range(nvars) for j in range(i, nvars))}
    return rank([sum(1 << index[m] for m in q) for q in forms])


def check_local_relations():
    """The relations of data/pilot/local_relations_prediction.json against the stored blocks, modulo the cube of the
    maximal ideal.  The relations are formed from cotangent_symbols.json alone and then evaluated in the block."""
    data = json.loads((DATA / "cotangent_symbols.json").read_text())
    results = []
    for f in data["fields"]:
        N = f["level"]
        rec = json.loads((DATA / "named" / f"named_{N}.json").read_text())
        primes = rec["primes"]
        block = find_block(rec, residual_eigenvalues(f["polynomial"], N, primes))
        forms = local_relation_forms(f)
        if block is None or forms is None:
            results.append({"level": N, "disc": f["disc"], "computed": False})
            continue
        M, n = block["M"], len(block["M"])
        nil = dict(zip(primes, block["named"]))
        lifts = [nil[2]] + [nil[p] for p in forms["basis"]]
        m = [1 << i for i in range(1, n)]
        m2 = echelon([mul(M, a, b) for a in m for b in m])
        m3 = echelon([mul(M, a, b) for a in m2 for b in m])
        value = lambda q: functools.reduce(lambda x, y: x ^ y, (mul(M, lifts[i], lifts[j]) for i, j in q), 0)
        nvars = len(lifts)
        generate = rank(m2 + lifts) == n - 1
        holds = {name: inside(m3, [value(q)]) for name, q in forms["relations"].items()}
        nonzero = sorted(name for name, q in forms["relations"].items() if q)
        results.append({"level": N, "disc": f["disc"], "computed": True, "variables": nvars, "generate": generate,
                        "holds": holds, "nonzero_forms": nonzero, "span": form_rank(forms["relations"].values(), nvars),
                        "relations_of_block": nvars * (nvars + 1) // 2 - (len(m2) - len(m3)),
                        "m2_dim": len(m2) - len(m3), "cube_zero": not m3})
    done = [r for r in results if r["computed"]]
    report(len(done) == len(results) and all(r["generate"] for r in done),
           f"local relations: at {len(done)} fields every functional at 2, at the level and at the real places is a sum of rows "
           "of named primes, and T_2 - 1 with a basis of those rows generates the maximal ideal of the block")
    bad = [(r["level"], name) for r in done for name, ok in r["holds"].items() if not ok]
    report(not bad, f"local relations, as predicted: every relation at 2, at the primes of N and at infinity holds modulo the "
           f"cube of the maximal ideal at the {len(done)} blocks; failures: {bad}")
    print("     (level, span of the predicted relations, relations of the block in degree 2):",
          [(r["level"], r["span"], r["relations_of_block"]) for r in done])
    return results


def solve_in(basis, v):
    """Bit mask of a combination of the basis vectors equal to v, or None."""
    ker = kernel_of([1 << i for i in range(len(basis) + 1)], list(basis) + [v])
    hit = [c for c in ker if c >> len(basis) & 1]
    return (hit[0] & ((1 << len(basis)) - 1)) if hit else None


def gram_determinant_type(gram, k):
    """gram[i][j] is a linear form (bit mask) in k variables.  The determinant over F_2 as a polynomial, classified:
    'zero', 'fourth power of a line', 'squares of two lines', or 'other', with the lines."""
    line = lambda a: {(i,): 1 for i in range(k) if a >> i & 1}

    def times(p, q):
        out = {}
        for x in p:
            for y in q:
                key = tuple(sorted(x + y))
                out[key] = out.get(key, 0) ^ 1
        return {key: 1 for key, c in out.items() if c}

    def add(p, q):
        return {key: 1 for key in set(p) ^ set(q)}

    n, det = len(gram), {}
    for perm in itertools.permutations(range(n)):
        term = {(): 1}
        for i in range(n):
            term = times(term, line(gram[i][perm[i]]))
        det = add(det, term)
    if not det:
        return ["zero"]
    lines = range(1, 1 << k)
    for a in lines:
        sq = times(line(a), line(a))
        if times(sq, sq) == det:
            return ["fourth power of a line", a]
    for a, b in itertools.combinations(lines, 2):
        prod = times(line(a), line(b))
        if times(prod, prod) == det:
            return ["squares of two lines", a, b]
    return ["other"]


def table_gram_type(M):
    """Hilbert function and the type of the Gram determinant of a local algebra with residue field F_2 and m^3 = 0."""
    n = len(M)
    power = lambda x, r: functools.reduce(lambda y, _: mul(M, y, y), range(r), x)
    unit = next(1 << i for i in range(n) if power(1 << i, n.bit_length()))
    one = power(unit, n.bit_length())
    m = echelon([(1 << i) ^ (one if power(1 << i, n.bit_length()) else 0) for i in range(n)])
    m2 = echelon([mul(M, a, b) for a in m for b in m])
    m3 = echelon([mul(M, a, b) for a in m2 for b in m])
    gens = []
    for a in m:
        if rank(m2 + gens + [a]) > len(m2) + len(gens):
            gens.append(a)
    if m3 or len(m) != n - 1:
        return {"hilbert": [1, len(gens), len(m2) - len(m3)], "cube_zero": not m3}
    gram = [[solve_in(m2, mul(M, a, b)) for b in gens] for a in gens]
    return {"hilbert": [1, len(gens), len(m2)], "cube_zero": True, "gram": gram_determinant_type(gram, len(m2)), "_gens": gens}


def isomorphic_to_table(forms, M, gens):
    """Whether some linear substitution of the generators sends every predicted relation to zero in the table.  With
    equal dimensions and m^3 = 0 on both sides this is an isomorphism of the predicted algebra with the table."""
    nvars = len(forms["basis"]) + 1
    if nvars != len(gens):
        return False
    combos = [functools.reduce(lambda x, y: x ^ y, (g for i, g in enumerate(gens) if c >> i & 1), 0) for c in range(1 << nvars)]
    rels = [q for q in forms["relations"].values() if q]
    for choice in itertools.product(range(1, 1 << nvars), repeat=nvars):
        if rank(list(choice)) < nvars:
            continue
        img = [combos[c] for c in choice]
        if all(functools.reduce(lambda x, y: x ^ y, (mul(M, img[i], img[j]) for i, j in q), 0) == 0 for q in rels):
            return True
    return False


def predicted_algebra(forms):
    """The quotient of the polynomial ring by the predicted relations, in degrees 2 and 3, and its Gram determinant."""
    nvars = len(forms["basis"]) + 1
    mono = [(i, j) for i in range(nvars) for j in range(i, nvars)]
    index = {mm: k for k, mm in enumerate(mono)}
    vec = lambda q: sum(1 << index[mm] for mm in q)
    rel = echelon([vec(q) for q in forms["relations"].values() if q])
    lead = [r.bit_length() - 1 for r in rel]
    free = [k for k in range(len(mono)) if k not in lead]

    def normal(v):
        changed = True
        while changed:
            changed = False
            for r, l in zip(rel, lead):
                if v >> l & 1:
                    v ^= r
                    changed = True
        return sum(1 << a for a, k in enumerate(free) if v >> k & 1)

    cubic = [tuple(sorted(c)) for c in itertools.combinations_with_replacement(range(nvars), 3)]
    cindex = {c: k for k, c in enumerate(cubic)}
    ideal3 = []
    for q in forms["relations"].values():
        for x in range(nvars):
            v = 0
            for i, j in q:
                v ^= 1 << cindex[tuple(sorted((i, j, x)))]
            ideal3.append(v)
    gram = [[normal(1 << index[(min(i, j), max(i, j))]) for j in range(nvars)] for i in range(nvars)]
    out = {"variables": ["T_2 - 1"] + [f"class of the prime {p}" for p in forms["basis"]],
           "relation_span": len(rel), "degree_2_dim": len(free), "cubes_in_ideal": rank(ideal3), "cubes": len(cubic),
           "products": {f"{i}*{j}": normal(1 << index[(i, j)]) for i, j in mono}}
    if len(free) <= 4:
        out["gram"] = gram_determinant_type(gram, len(free))
    return out


def check_pilot(tables):
    """The pilot of the note: the factors at 4481 and 11321 from the two cubic fields.  The relations are formed from
    the symbols alone; the tables enter only in the last comparison.  Also the outcome of the prediction for T_71."""
    out = {}
    # the prediction for T_53, T_71, T_131 at 4481
    pred = json.loads((DATA / "pilot" / "split_prime_prediction_4481.json").read_text())["predictions"]
    f = json.loads((DATA / "pilot" / "symbols_4481.json").read_text())["fields"][0]
    rec = json.loads((DATA / "pilot" / "named_4481.json").read_text())
    primes = rec["primes"]
    block = find_block(rec, residual_eigenvalues(f["polynomial"], 4481, primes))
    M, nil = block["M"], dict(zip(primes, block["named"]))
    bits = lambda v: sum(b << i for i, b in enumerate(v))
    old = [p for p in primes if p <= 37 or p == 4481]
    rows = [(p, bits(v)) for p, t, v in f["rows"] if t != 1 and p in old] + [(l, bits(v)) for l, v in f["level_rows"]]
    square = mul(M, nil[2], nil[2])
    split = {}
    for p, triples, _ in f["split_rows"]:
        if p not in nil or p in old:
            continue
        cls = []
        for v in triples:
            c = solve_in([w for _, w in rows], bits(v))
            cls.append(functools.reduce(lambda x, y: x ^ y, (nil[q] for i, (q, _) in enumerate(rows) if c >> i & 1), 0))
        formula = mul(M, cls[0], cls[1]) ^ mul(M, cls[1], cls[2]) ^ mul(M, cls[2], cls[0])
        recorded = square if pred[str(p)]["value"] == "(T_2 - 1)^2" else 0
        split[p] = {"equals_formula": nil[p] == formula, "equals_recorded_value": nil[p] == recorded, "nonzero": bool(nil[p])}
    out["split_primes_4481"] = split
    report(sorted(split) == [53, 71, 131] and bool(square) and len(M) == 8,
           "pilot: data/pilot/named_4481.json has T_53, T_71 and T_131 in the factor of dimension 8 at 4481")
    print("     prediction for T_71 (with T_53 and T_131), written before the operators were computed:",
          "confirmed" if all(s["equals_formula"] and s["equals_recorded_value"] for s in split.values()) else "REFUTED", split)
    # the two algebras from the fields
    fields = {4481: next(g for g in json.loads((DATA / "cotangent_symbols.json").read_text())["fields"] if g["level"] == 4481),
              11321: json.loads((DATA / "pilot" / "symbols_11321.json").read_text())["fields"][0]}
    for N, g in fields.items():
        forms = local_relation_forms(g)
        predicted = predicted_algebra(forms)
        actual = [(table_gram_type(r["M"]), r["M"]) for r in tables if r["Level"] == N]
        actual = [a for a in actual if a[0]["hilbert"] == [1, 4, 3]]
        report(len(actual) == 1 and actual[0][0]["cube_zero"], f"pilot: the database has one factor with Hilbert function (1,4,3) at {N}")
        table_M, actual = actual[0][1], [actual[0][0]]
        gens = actual[0].pop("_gens")
        complete = predicted["degree_2_dim"] == 3 and predicted["cubes_in_ideal"] == predicted["cubes"]
        iso = complete and isomorphic_to_table(forms, table_M, gens)
        out[str(N)] = {"polynomial": g["polynomial"], "predicted": predicted, "table": actual, "isomorphic": iso}
        same = complete and predicted["gram"][0] == actual[0]["gram"][0] and iso
        print(f"     level {N}: the predicted algebra is isomorphic to the table: {iso}")
        print(f"     level {N}, from {g['polynomial']} alone: {predicted['relation_span']} relations among the 10 products of "
              f"{len(predicted['variables'])} generators, degree 2 of dimension {predicted['degree_2_dim']}, "
              f"{predicted['cubes_in_ideal']} of {predicted['cubes']} cubic monomials in the ideal, Gram determinant: "
              f"{predicted.get('gram')}; table: {actual[0]['gram']};", "AGREE" if same else "DIFFER")
    return out


def check_dihedral_quotient(by_level, second_round):
    """The homomorphism from the factor onto D[Y]/(Y^2 + t_2 Y + 1) of the proposition on the dihedral quotient.

    D is the ring of invariants in F_4[P], P the 2-Sylow subgroup of Cl(Q(sqrt D)), D < 0.  An element of F_4[P] is a
    bit mask over the pairs (group element, 1 or zeta); an element of the target is a pair (a, b) for a + b Y.  The
    subalgebra of (block) x (target) generated by the pairs (T_p, t_p) and (T_2, Y) is the graph of a homomorphism
    exactly when it has the dimension of the block.  Returns one record per field of dihedral_quotient.json."""
    data = json.loads((DATA / "dihedral_quotient.json").read_text())
    records = []
    for f in data["fields"]:
        N = f["level"]
        rec = json.loads((DATA / "named" / f"named_{N}.json").read_text())
        primes, ell = rec["primes"], rec["level_primes"]
        block = find_block(rec, residual_eigenvalues(f["polynomial"], N, primes))
        if block is None or [g["polynomial"] for g in by_level.get(N, [])] != [f["polynomial"]]:
            records.append({"level": N, "found": False})
            continue
        M, n = block["M"], len(block["M"])
        two = f["two_part"]
        elements = list(itertools.product(*[range(c) for c in two]))
        index = {g: i for i, g in enumerate(elements)}
        h2 = len(elements)

        def group(g, h, sign=1):
            return tuple((a + sign * b) % c for a, b, c in zip(g, h, two))

        def monomial(g, a):   # zeta^a [g] as a mask; zeta^2 = zeta + 1
            i = 2 * index[tuple(g)]
            return (1 << i, 1 << (i + 1), 3 << i)[a % 3]

        def times(x, y):
            out = 0
            for i in range(2 * h2):
                if x >> i & 1:
                    for j in range(2 * h2):
                        if y >> j & 1:
                            out ^= monomial(group(elements[i // 2], elements[j // 2]), (i & 1) + (j & 1))
            return out

        zero = tuple(0 for _ in two)
        t, valid = {}, True
        for p, kind, a, v in f["rows"]:
            if kind == 0:
                t[p] = 0
            elif kind == 2 or p == 2:
                valid = valid and a == 0
                t[p] = monomial(v, 0) if kind == 2 else monomial(v, 0) ^ monomial(group(zero, v, -1), 0)
            else:
                t[p] = monomial(v, a) ^ monomial(group(zero, v, -1), -a)
        width = 2 * h2

        def pack(x, a, b):
            return x | a << n | b << (n + width)

        def product(u, g):
            x, a, b = u & ((1 << n) - 1), u >> n & ((1 << width) - 1), u >> (n + width)
            y, c, d = g
            bd = times(b, d)
            return pack(mul(M, x, y), times(a, c) ^ bd, times(a, d) ^ times(b, c) ^ times(bd, t[2]))

        ops = {p: x ^ e for p, x, e in zip(primes, block["named"], block["eigen"])}
        gens = [(ops[p], t[p], 0) for p in primes if p != 2] + [(ops[2], 0, 1)]
        cur = echelon([pack(1, monomial(zero, 0), 0)])
        while True:
            new = echelon(cur + [product(u, g) for u in cur for g in gens])
            if len(new) == len(cur):
                break
            cur = new
        anemic = [pack(1, monomial(zero, 0), 0)]
        odd = [g for p, g in zip([p for p in primes if p != 2], gens) if N % p]
        while True:
            new = echelon(anemic + [product(u, g) for u in anemic for g in odd])
            if len(new) == len(anemic):
                break
            anemic = new
        kernel = echelon([u & ((1 << n) - 1) for u in kernel_of(cur, [u >> n for u in cur])])
        records.append({"level": N, "found": True, "valid": valid and sorted(t) == sorted(primes), "n": n, "h2": h2,
                        "kernel_dim": len(kernel), "kernel_square_zero": all(mul(M, a, b) == 0 for a in kernel for b in kernel),
                        "kernel_meet_annihilator_dim": len(meet(kernel, annihilator(M, kernel))),
                        "class_group": f["class_group"], "graph_dim": len(cur), "image_dim": rank([u >> n for u in cur]),
                        "anemic_image_dim": rank([u >> n for u in anemic]),
                        "anemic_dim": rank([u & ((1 << n) - 1) for u in anemic])})
    found = len([r for r in records if r["found"]]) == len(records)
    for later in (False, True):
        done = [r for r in records if r["found"] and (r["level"] in second_round) == later]
        if not done:
            continue
        which = "levels " + ", ".join(str(r["level"]) for r in done) + " of the second prediction file" if later else \
            f"the {len(done)} levels with D < 0 among the 21"
        report(found and all(r["valid"] for r in done),
               f"dihedral_quotient.json covers {which}; psi is trivial on the primes above 2 and N")
        report(all(r["graph_dim"] == r["n"] and r["image_dim"] == 2 * r["h2"] for r in done),
               "dihedral quotient: at each of these levels T_p -> t_p, U_l -> t_l, T_2 -> Y is a homomorphism from the block onto an "
               "algebra of dimension 2 h_2, for the named operators")
        report(all(r["anemic_image_dim"] == r["h2"] for r in done),
               "and the subalgebra generated by the T_p with p <= 37 prime to 2N maps onto an algebra of dimension h_2")
        print("     (level, n, dim T', h_2):", [(r["level"], r["n"], r["anemic_dim"], r["h2"]) for r in done])
    return records


def check_level_operator_ideal(blocks, dihedral):
    """The ideal m^2 ^ Ann(m (U_l - 1)) as a certificate for the largest slice rank, at the composite levels.

    A subspace I on which all products vanish bounds every slice rank by 2(n - dim I)."""
    composite = [b for b in blocks if b["found"] and len(b["factorisation"]) > 1]
    report(all(x["square_zero_generator"] and x["self_annihilating"] and 2 * x["principal_dim"] == b["n"]
               for b in composite for x in b["level_operator_ideal"]["block"].values()),
           f"at the {len(composite)} blocks at composite levels, (U_l - 1)^2 = 0 and the annihilator of U_l - 1 is the ideal it generates, "
           "of dimension n/2, for every prime l of the level")
    deficient = [b for b in composite if b["even_part"]["max_rank"] < b["even_part"]["type_bound"]]

    def certifies(x, algebra_dim, top):
        return x["square_zero"] and 2 * (algebra_dim - x["dim"]) == top
    even_hits = sorted(b["level"] for b in deficient
                       if any(certifies(x, b["even_part"]["dim"], b["even_part"]["max_rank"]) for x in b["level_operator_ideal"]["even_part"].values()))
    report([b["level"] for b in deficient] == [7223, 13823, 14351] and even_hits == [13823, 14351],
           "the even part is deficient at 7223, 13823 and 14351 only; in the even part the ideal m^2 ^ Ann(m (U_l - 1)) has all products "
           "zero and the dimension that gives the largest slice rank at 13823 and 14351, and not at 7223")
    report(not any(x["derivation_to_1"] for b in deficient for part in b["level_operator_ideal"].values() for x in part.values()),
           "at these three levels no derivation of the block or of the even part sends U_l - 1 to 1, so neither is C[u]/(u^2) "
           "with u = U_l - 1 for a subalgebra C")
    block_hits = sorted(b["level"] for b in composite if b["max_rank"] is not None
                        and any(certifies(x, b["n"], b["max_rank"]) for x in b["level_operator_ideal"]["block"].values()))
    print(f"     in the whole block the same ideal gives the largest slice rank at {len(block_hits)} of the {len(composite)} composite levels:", block_hits)
    print("     even part (level, l, dim A_0, dim of the ideal, products zero, largest slice rank, type bound):",
          [(b["level"], int(l), b["even_part"]["dim"], x["dim"], x["square_zero"], b["even_part"]["max_rank"], b["even_part"]["type_bound"])
           for b in composite for l, x in b["level_operator_ideal"]["even_part"].items()])
    # both even parts at the levels with two primes: the second socle, and the ideal I + Sigma_2
    parts = [(b["level"], w) for b in composite for w in b.get("even_part_witnesses", [])]
    low = [(N, w) for N, w in parts if w["max_rank"] < w["type_bound"]]
    report(sorted({N for N, _ in low}) == [7223, 13823, 14351] and all(sum(1 for M, _ in low if M == N) == 2 for N, _ in low)
           and all(w["type_bound"] - w["max_rank"] == 2 and w["certified"] == "square_zero" for _, w in low),
           f"of the {len(parts)} even parts for a character of prime conductor at the {len({N for N, _ in parts})} levels with two primes, "
           "the deficient ones are the two at each of 7223, 13823 and 14351, all with deficit 2")
    report(all((w["second_socle_dim"] - w["socle"] > w["e"]) == (w["max_rank"] < w["type_bound"]) for _, w in parts),
           "second socle criterion: dim Sigma_2/Sigma exceeds the embedding dimension exactly for the deficient ones")
    offsets = sorted(w["second_socle_dim"] - w["socle"] - w["e"] for _, w in parts)
    report(offsets == [-3] * 6 + [-1] * 4 + [0] * 20 + [1] * 4 + [2] * 2,
           "second socle dimension minus embedding dimension: -3 at 6 even parts, -1 at 4, 0 at 20, 1 at 4 and 2 at 2")
    quotient_rows = [(N, x) for N, w in parts for x in w["ideals"].values()]
    quotient_pairs = {}
    for N, x in quotient_rows:
        quotient_pairs.setdefault(N if N in {7223, 13823, 14351} else 0, set()).add(
            tuple(x["second_socle_quotient_contributions"]))
    report(len(quotient_rows) == 28 and all(x["principal_is_annihilator"] for _, x in quotient_rows)
           and quotient_pairs == {0: {(1, 3), (2, 2)}, 7223: {(2, 3)}, 13823: {(4, 3)}, 14351: {(3, 2)}},
           "second socle via the quotient by U_l - 1: (2, 3), (4, 3), (3, 2) at 7223, 13823, 14351; (1, 3) or (2, 2) in eligible controls")
    report(all(w["ideals"] and all(x["is_kernel"] and x["with_second_socle_square_zero"]
                                   and 2 * (w["dim"] - x["with_second_socle_dim"]) == w["max_rank"] for x in w["ideals"].values()) for _, w in low),
           "in each of these six even parts, for every prime l with U_l - 1 in it, I + Sigma_2 has all products zero and the dimension "
           "that gives the largest slice rank, where I = m^2 ^ Ann(m (U_l - 1)) is the kernel of x -> (U_l - 1) x modulo the socle on m^2")
    high = [(N, w, x) for N, w in parts if w["max_rank"] == w["type_bound"] for x in w["ideals"].values()]
    print("     I + Sigma_2 in the even parts that attain the type bound (level, character, has all products zero, bound it gives, type bound):",
          [(N, w["disc"], x["with_second_socle_square_zero"], 2 * (w["dim"] - x["with_second_socle_dim"]), w["type_bound"]) for N, w, x in high])
    print("     deficient even parts (level, character, dim, dim Sigma_2, e, dims of I, dims of I + Sigma_2, largest slice rank):",
          [(N, w["disc"], w["dim"], w["second_socle_dim"], w["e"], [x["dim"] for x in w["ideals"].values()],
            [x["with_second_socle_dim"] for x in w["ideals"].values()], w["max_rank"]) for N, w in low])
    by_level = {r["level"]: r for r in dihedral if r["found"]}
    rows = [(b["level"], b["n"], by_level[b["level"]]["kernel_dim"], by_level[b["level"]]["kernel_meet_annihilator_dim"], b["n"] - b["max_rank"] // 2)
            for b in deficient if b["level"] in by_level]
    report(len(rows) == len(deficient) and not any(by_level[b["level"]]["kernel_square_zero"] for b in deficient)
           and all(core < tight for _, _, _, core, tight in rows),
           "at these three levels the kernel K of the dihedral quotient is not an ideal with all products zero, and K ^ Ann(K) is "
           "smaller than the subspaces that give the largest slice rank of the block")
    print("     (level, n, dim K, dim K ^ Ann(K), dimension needed):", rows)


def check_second_socle_prediction(blocks):
    """The two predictions of data/second_socle_prediction.json for one level.  A refuted prediction is reported and is
    not a failure of the checker.  Returns the outcome record."""
    data = json.loads((DATA / "second_socle_prediction.json").read_text())
    N = data["level"]
    remaining = [p["level"] for p in json.loads((DATA / "even_part_predictions.json").read_text())["predictions"]]
    measured = {b["level"] for b in blocks}
    report(sorted(data["predictions"]) == ["exact_certificate", "second_socle_exceeds_e"] and N in remaining
           and (N in measured or N == min(x for x in remaining if x not in measured)),
           f"second_socle_prediction.json makes two predictions for level {N}, a level of even_part_predictions.json; "
           "it is the smallest of those not computed, or it is computed")
    hit = [b for b in blocks if b["level"] == N and b["found"]]
    if not hit:
        print(f"     level {N} is not computed; no outcome")
        return {"level": N, "computed": False}
    parts = hit[0].get("even_part_witnesses", [])
    first = len(parts) == 2 and all(w["second_socle_dim"] - w["socle"] > w["e"] for w in parts)
    second = len(parts) == 2 and all(w["ideals"] and w["max_rank"] == w["dim"] - 4
                                     and all(x["with_second_socle_square_zero"] and 2 * x["with_second_socle_dim"] == w["dim"] + 4
                                             for x in w["ideals"].values()) for w in parts)
    print(f"     level {N}: second_socle_exceeds_e {'confirmed' if first else 'refuted'}, exact_certificate {'confirmed' if second else 'refuted'}; one holdout")
    return {"level": N, "computed": True, "second_socle_exceeds_e": first, "exact_certificate": second}


def check_nebentypus_congruence():
    """Consistency of data/nebentypus_congruence.json (PARI output) with the hypothesis of the theorem on twist
    gradings for even characters.  Nothing is recomputed here; the file compares semisimplifications at small levels."""
    data = json.loads((DATA / "nebentypus_congruence.json").read_text())
    pairs = data["pairs"]

    def etale(N, d):
        return d % 8 == 1 or any(l % 4 == 3 for l in prime_factors(N))

    report(all(p["level"] % p["d"] == 0 and p["d"] % 4 == 1 and p["etale"] == int(etale(p["level"], p["d"])) for p in pairs),
           f"nebentypus_congruence.json: {len(pairs)} pairs (N, d) with d | N, d = 1 mod 4, and the recorded hypothesis is the stated one")
    report(all(p["agree"] == p["etale"] for p in pairs) and all(p["dim_character"] == p["dim_trivial"] + 1 for p in pairs if not p["etale"]),
           f"RECORDED from PARI: at the {sum(p['etale'] for p in pairs)} pairs with the hypothesis, S_2(N, chi_d) is smaller by 1 and the "
           "characteristic polynomials of T_p, p <= 23, agree modulo 2 up to the factor x - 1 - p; at the others it is larger by 1")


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
    cotangent = check_cotangent_symbols(blocks)
    cotangent += check_cotangent_symbols([b for b in all_blocks if b["level"] in second_round], later=True)
    split = check_split_primes()
    local = check_local_relations()
    pilot = check_pilot(tables)
    dihedral = check_dihedral_quotient(by_level, second_round)
    check_level_operator_ideal(all_blocks, dihedral)
    socle_outcome = check_second_socle_prediction(all_blocks)
    check_nebentypus_congruence()
    lo, hi = fingerprint["range"]
    top = max(r["level"] for r in records if len(r["factorisation"]) > 1)
    candidates = [{"level": f["level"], "disc": f["disc"], "factorisation": prime_factors(f["level"]),
                   "predicted_e": len(prime_factors(f["level"])) + len(f["cubic"]["selmer"]),
                   "odd_units": predicted_odd_units(prime_factors(f["level"]))}
                  for f in fingerprint["fields"] if len(prime_factors(f["level"])) > 1 and f["level"] > top]
    dataset = {"description": "Recomputed by check_arithmetic_fingerprints.py --write; see HECKE_SLICE_PROFILES.md for the meaning of the fields.",
               "records": records, "replayed_blocks": all_blocks, "fresh_level_outcomes": outcomes,
               "even_part_prediction_outcomes": even_outcomes, "stored_block_twists": stored, "cotangent_symbols": cotangent,
               "dihedral_quotient": dihedral, "second_socle_prediction_outcome": socle_outcome, "split_primes": split, "local_relations": local, "pilot": pilot,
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
