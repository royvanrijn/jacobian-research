#!/usr/bin/env python3
"""Rebuild named blocks from retained matrices and compare in fixed field coordinates.

Run with Python 3.12 and PARI/GP 2.15.4. The only new level is 5447.
The prime-level replays already contain the twelve labelled prime matrices.
"""
import argparse
import gzip
import itertools
import json
import os
from pathlib import Path
import subprocess

from named_tables import tables
from check_slice_profiles import (kernel_of, mul, quotient_coordinates, rank,
                                  reduced_echelon, structure)


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
PAIRS = list(itertools.combinations_with_replacement(range(4), 2))
TRIPLES = list(itertools.combinations_with_replacement(range(4), 3))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def mask(bits):
    return sum(bit << i for i, bit in enumerate(bits))


def quadratic(left, right):
    """Product of two linear forms, as a bit mask on PAIRS."""
    out = 0
    for k, (i, j) in enumerate(PAIRS):
        coeff = (left >> i) & (right >> j) & 1
        if i != j:
            coeff ^= (left >> j) & (right >> i) & 1
        out |= coeff << k
    return out


def local_kernel(eps, gamma, level_classes, signs):
    """Use the four matrix entries directly, independently of their scalar expansion."""
    def matrix(v):
        x, y, z = v
        return [[z, x ^ z], [y ^ z, z]]

    def determinant(v):
        x, y, z = v
        return quadratic(x, y) ^ quadratic(x, z) ^ quadratic(y, z)

    t = 1
    rows = [determinant(eps), determinant(gamma) ^ quadratic(t, t)]
    inertia, frobenius = matrix(eps), matrix(gamma)
    for i, j in itertools.product(range(2), repeat=2):
        entry = quadratic(t, inertia[i][j])
        for k in range(2):
            entry ^= quadratic(inertia[i][k], frobenius[k][j])
        rows.append(entry)
    rows.extend(quadratic(u, u) for u in level_classes)
    if signs:
        rows.append(determinant(signs))
    return reduced_echelon(rows)


def cubic_rank(relations):
    multiples = []
    for relation in relations:
        for variable in range(4):
            row = 0
            for k, pair in enumerate(PAIRS):
                if relation >> k & 1:
                    triple = tuple(sorted((*pair, variable)))
                    row ^= 1 << TRIPLES.index(triple)
            multiples.append(row)
    return rank(multiples)


def read_fields():
    output = subprocess.check_output(
        ["gp", "-q", str(ROOT / "fingerprint/cotangent_symbols.gp")],
        env=dict(os.environ, BLOCK_LEVELS="[5447,4481,11321]", SYMBOL_BOUND="37"),
        stdin=subprocess.DEVNULL, text=True)
    fields = json.loads(output)["fields"]
    require([f["level"] for f in fields] == [5447, 4481, 11321], "unexpected fields")
    return fields


def local_data(field):
    # All three fields have trivial class group. Compute the local values of
    # the basis (-1, fundamental units, level primes) in the GP row order.
    program = """
    {
      B = bnfinit(P, 1);
      if(!bnfcertify(B) || B.no != 1 || B.index != 2, error("field check"));
      U = concat(concat([-1], lift(B.fu)), factor(abs(B.disc))[,1]~);
      if(B.disc == -5447 && U != [-1,409585*x^2+835233*x-4099317,13,419], error("basis"));
      R = polrootspadic(P, 2, 60);
      V = vector(3, j, vector(#U, i, lift(subst(U[i], x, R[j])) % 8));
      S = polrootsreal(P);
      W = vector(#S, j, vector(#U, i, subst(U[i], x, S[j]) < 0));
      print([B.disc, V, W]);
    }
    """
    polynomials = {5447: "x^3 - x^2 - 14*x + 40", 4481: "x^3 - 17*x - 8", 11321: "x^3 - 29*x - 44"}
    polynomial = polynomials[field["level"]]
    require(field["polynomial"] == polynomial, "field polynomial")
    output = subprocess.check_output(["gp", "-q"], input=f"P={polynomial};\n" + program, text=True)
    disc, residues, signs = json.loads(output)
    require(disc == field["disc"] and all(u % 2 for row in residues for u in row), "local units")
    eps = [mask([u % 4 == 3 for u in row]) for row in residues]
    gamma = [mask([u in (3, 5) for u in row]) for row in residues]
    return eps, gamma, [mask(row) for row in signs] if disc > 0 else []


def verify_prediction(field, rows, eps, gamma, level_classes, relations):
    prediction = json.loads((DATA / "pilot/prediction_5447.json").read_text())
    variables = prediction["variables"]
    require(variables == list("tabc") and prediction["operators"] ==
            ["T_2 - 1", "T_3 - 1", "T_5", "T_11 - 1"], "operator labels")
    require((prediction["level"], prediction["discriminant"], prediction["polynomial"]) ==
            (5447, field["disc"], field["polynomial"]), "prediction field")
    require(prediction["field_basis"] == ["-1", "409585*x^2 + 835233*x - 4099317", "13", "419"], "field basis")

    def linear(expr):
        terms = expr.split("+")
        require(len(terms) == len(set(terms)) and set(terms) <= set(variables), "linear form")
        return sum(1 << variables.index(x) for x in terms)

    def relation(expr):
        return sum(1 << PAIRS.index((variables.index(x), variables.index(y)))
                   for x, y in expr.split("+"))

    first = prediction["first_order"]
    require([mask(r) for r in first["basis_rows"]] == rows, "residue basis")
    require([linear(x) for x in first["epsilon"]] == eps and
            [linear(x) for x in first["gamma"]] == gamma, "local coordinates")
    require([linear(first[f"U_{p} - 1"]) for p in (13, 419)] == level_classes, "level coordinates")
    predicted = [relation(q) for q in prediction["quadratic_kernel_basis"]]
    free = [relation(q) for q in prediction["quadratic_quotient_basis"]]
    require(reduced_echelon(predicted) == relations and len(predicted) == len(relations), "field kernel")
    require(len(free) == 10 - len(relations) and rank(free + relations) == 10, "quotient basis")
    require(prediction["hilbert_function_mod_m3"] == [1, 4, len(free)], "truncated dimensions")
    cubic = cubic_rank(relations)
    require(cubic == prediction["quadratic_ideal_degree_three_rank"] and
            len(TRIPLES) == prediction["cubic_monomials"] and
            (cubic == len(TRIPLES)) == prediction["quadratic_relations_kill_degree_three"], "cubic prediction")


def grading(table, operators, degrees, dimensions):
    """Span even and odd words separately. Check that the sum is direct and exhaustive."""
    parts = [[1], []]
    pending = [(0, 1)]
    while pending:
        i, x = pending.pop()
        for g, j in zip(operators, degrees, strict=True):
            part = parts[i ^ j]
            y = mul(table, x, g)
            if rank(part + [y]) > len(part):
                part.append(y)
                pending.append((i ^ j, y))
    require(list(map(len, parts)) == dimensions and
            sum(dimensions) == rank(parts[0] + parts[1]) == len(table), "twist grading")


def field_input_5447():
    """Class coordinates modulo four, independent of generator and choice of split prime."""
    program = """
    {
      B=bnfinit(x^2-x+1362,1);
      pp=[2,3,5,11,13,419];
      vv=vector(#pp,i,my(P=idealprimedec(B,pp[i])[1]);
        [P.e,P.f,gcd(4,bnfisprincipal(B,P,1)[1][1])]);
      print([bnfcertify(B),B.disc,B.cyc,vv]);
    }
    """
    result = json.loads(subprocess.check_output(["gp", "-q"], input=program, text=True))
    require(result == [1, -5447, [60], [[1, 1, 1], [1, 1, 4], [1, 2, 4],
                                        [1, 1, 1], [2, 1, 2], [2, 1, 2]]], "dihedral input")


def presentation_5447():
    """Normal products from the post-test presentation, without loading a Hecke table."""
    field_input_5447()
    words = (["w" * i for i in range(6)] +
             [u + tail for u in ("a", "b", "ab") for tail in ("", "w")] +
             ["E" + "w" * i for i in range(4)])

    def normal(word):
        i, j, k, degree_e = (word.count(var) for var in "abwE")
        if degree_e == 2:
            # E^2 = w^4 + (w^2+w^3) E
            return normal("w" * (k + 4)) ^ normal("E" + "w" * (k + 2)) ^ normal("E" + "w" * (k + 3))
        if degree_e and (i or j):
            return 0
        k += 4 * (i // 2 + j // 2)
        i, j = i % 2, j % 2
        if k >= 6 or (degree_e and k >= 4) or ((i or j) and k >= 2):
            return 0
        return 1 << words.index("a" * i + "b" * j + "E" * degree_e + "w" * k)

    model = [[normal(x + y) for y in words] for x in words]
    inv = structure(model)
    require(inv and inv["hilb"] == [1, 4, 5, 3, 2, 1] and inv["t"] == 3, "presentation")
    # B is the span of the twelve words without E. Since the full ring is
    # B[E], its conductor in B is the kernel of B -> P/B, x |-> E x.
    require(all(model[i][j] < 1 << 12 for i in range(12) for j in range(12)), "odd subalgebra")
    products = [x >> 12 for x in model[words.index("E")][:12]]
    conductor = kernel_of([1 << i for i in range(12)], products)
    ideal = model[words.index("a")] + model[words.index("b")]
    require(rank(ideal) == rank(conductor) == rank(ideal + conductor) == 8, "conductor (a,b)")
    print("PASS 5447 model: associative, dimension 16, Hilbert [1, 4, 5, 3, 2, 1], socle 3")
    return words, model


def compare_presentation(table, lifts, nil):
    words, model = presentation_5447()
    t, a, b, c = lifts
    w = a ^ c ^ mul(table, a, c)  # T_3 T_11 - 1
    generators = {"w": w, "a": a, "b": b, "E": t ^ w}
    basis = []
    for word in words:
        x = 1
        for letter in word:
            x = mul(table, x, generators[letter])
        basis.append(x)
    require(rank(basis) == len(table) == len(words), "presentation basis")
    coordinates = quotient_coordinates([], basis)
    require([[coordinates(mul(table, x, y)) for y in basis] for x in basis] == model,
            "presentation products")
    require(all(coordinates(x) < 1 << 12 for p, x in nil.items() if p != 2), "odd operators in B")
    print("PASS 5447 full presentation: all 256 ordered basis products in fixed coordinates")


def check_twists(table, operators):
    """Finite control for every retained prime away from each character's conductor."""
    primes = list(operators)
    program = f"pp={primes}; print(vector(3,i,vector(#pp,j,kronecker([-5447,13,-419][i],pp[j]))));\n"
    signs = json.loads(subprocess.check_output(["gp", "-q"], input=program, text=True))
    for row, dims in zip(signs, ([12, 4], [8, 8], [8, 8]), strict=True):
        ops = [operators[p] for p, sign in zip(primes, row, strict=True) if sign]
        grading(table, ops, [int(sign < 0) for sign in row if sign], dims)
    print("PASS 5447 three gradings on all retained operators away from the respective conductors")


def after_test(table, invariant, lifts, nil, eigen):
    """Observations and presentation checks outside the original prediction."""
    compare_presentation(table, lifts, nil)
    t, a, b, c = lifts
    d = t ^ c
    m2, m3, m4 = invariant["powers"][1:4]
    require(invariant["hilb"] == [1, 4, 5, 3, 2, 1] and invariant["t"] == 3, "observed block")
    require(all(mul(table, nil[p], nil[p]) == 0 for p in (13, 419)), "level involutions")
    check_twists(table, {p: v ^ eigen[p] for p, v in nil.items()})
    tt, ab = mul(table, t, t), mul(table, a, b)
    require(rank(m3 + [ab]) == len(m3) + 1 and rank(m2 + [d]) == len(m2) + 1, "initial classes")
    require(mul(table, tt, a) == mul(table, tt, b) == 0, "observed cubic vanishings")
    cubic = [mul(table, tt, t), mul(table, tt, d), mul(table, t, ab)]
    require(rank(m4 + cubic) == len(m4) + 3 == len(m3), "observed cubic basis")
    # The quadratic initial forms need not be exact on the named lifts.
    require(mul(table, a, a) == mul(table, b, b) == mul(table, tt, tt) != 0, "fourth-order correction")
    require(rank(m4 + [mul(table, d, d) ^ cubic[1]]) == len(m4), "Frobenius correction")
    print("PASS 5447 cubic basis and fourth-order corrections")


def check(field, raw_path=None):
    level = field["level"]
    basis = {5447: [3, 5, 11], 4481: [7, 3, 17], 11321: [7, 11, 23]}[level]
    rows = {p: mask(bits) for p, _, bits in field["rows"]}
    rows.update({p: mask(bits) for p, bits in field["level_rows"]})
    basis_rows = [rows[p] for p in basis]
    require(rank(basis_rows) == 3 and field["generators"] == 4 and field["even_at_2"]
            and not any(field["disc_row"]), "first order")
    coordinates = quotient_coordinates([], basis_rows)

    def translate(values):
        return [coordinates(v) << 1 for v in values]  # reserve bit zero for t

    eps, gamma, signs = map(translate, local_data(field))
    level_primes = [p for p, _ in field["level_rows"]]
    level_classes = translate([rows[p] for p in level_primes])
    relations = local_kernel(eps, gamma, level_classes, signs)
    if level == 5447:
        verify_prediction(field, basis_rows, eps, gamma, level_classes, relations)
        path = DATA / "pilot/hecke_named_5447.json.gz"
    else:
        require(len(relations) == 7 and cubic_rank(relations) == 20, "prime-level model")
        path = DATA / "replay" / f"hecke_mod2_{level}.json.gz"

    with gzip.open(path, "rt") as handle:
        record = json.load(handle)
    if level == 5447 and raw_path is not None:
        raw = json.loads(raw_path.read_text())
        raw["columns_hex"] = [[format(x, "x") for x in col] for col in raw.pop("columns")]
        require(raw == record, "fresh GP matrix record")
        print("PASS 5447 fresh GP metadata and all matrix columns")
    primes = PRIMES + ([419] if level == 5447 else [])
    require(record["level"] == level and record["primes"] == primes and
            record["index_valuation"] < record["precision"], "matrix metadata")
    require(record.setdefault("level_primes", level_primes) == level_primes, "level primes")
    rebuilt = tables(record)
    eigen = {2: 1, **{p: 1 for p in level_primes}}
    eigen.update({p: int(kind == 3) for p, kind, _ in field["rows"]})
    target = [eigen[p] for p in primes]
    require([eigen[p] for p in basis] == {5447: [1, 0, 1], 4481: [1, 0, 0],
                                        11321: [1, 0, 0]}[level], "residual shifts")
    block, = [b for b in rebuilt["blocks"] if b["eigen"] == target]
    require(rebuilt["commute"] and block["block_dim"] == block["algebra_dim"] and block["cyclic"], "block")
    table = block["M"]
    invariant = structure(table)
    m2, m3 = invariant["powers"][1:3]
    nil = dict(zip(primes, block["named"]))
    lifts = [nil[p] for p in [2] + basis]
    require(invariant["e"] == 4 and rank(m2 + lifts) == len(table) - 1, "cotangent basis")
    actual = quotient_coordinates(m2, lifts)
    for p in primes[1:]:
        require(actual(nil[p]) == coordinates(rows[p]) << 1, f"first order at {p}")

    products = [mul(table, lifts[i], lifts[j]) for i, j in PAIRS]
    # A combination of the ten products belongs to m^3 exactly when adding
    # some combination of a basis of m^3 gives zero.
    tags = [1 << i for i in range(10)] + [0] * len(m3)
    kernel = reduced_echelon(kernel_of(tags, products + m3))
    require(kernel == relations, f"quadratic kernel mismatch at {level}: {kernel} vs {relations}")
    require(invariant["hilb"][:3] == [1, 4, 10 - len(relations)], "Hilbert function")
    if level != 5447:
        require(not m3 and len(table) == 8, "prime-level full algebra")
        # Order tt, ta, tb, tc, aa, ab, ac, bb, bc, cc (p,q,r in place of a,b,c at 11321).
        if level == 4481:
            P, Q, R = products[0], products[2], products[5]
            expected = [P, 0, Q, 0, P, R, R, 0, P, P]
        else:
            P, Q, R = products[0], products[2], products[3]
            expected = [P, P, Q, R, 0, Q ^ R, Q ^ R, 0, P, 0]
        require(rank([P, Q, R]) == 3 and products == expected, "named multiplication")
    print(f"PASS {level}: named cotangent basis, {len(primes)-1} odd coordinates, "
          f"{len(kernel)} relations, cubic rank {cubic_rank(relations)}/20, "
          f"observed Hilbert function {invariant['hilb']}, dimension {len(table)}")
    if level == 5447:
        after_test(table, invariant, lifts, nil, eigen)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--model-only", action="store_true", help="build the 5447 presentation without matrices")
    mode.add_argument("--raw-5447", type=Path, help="also compare GP's uncompressed named_5447.json")
    args = parser.parse_args()
    if args.model_only:
        presentation_5447()
    else:
        for field in read_fields():
            check(field, args.raw_5447)
