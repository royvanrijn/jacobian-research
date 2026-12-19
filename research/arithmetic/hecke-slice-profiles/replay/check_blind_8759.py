#!/usr/bin/env python3
"""Replay the frozen 8759 presentation. Python 3.12 and PARI/GP 2.15.4.

--model-only stops after the field and quotient computations.
--short runs a separate four-operator comparison on integral path symbols.
--raw also compares the matrices with a fresh named_8759.json.
"""
import argparse
import gzip
import hashlib
from itertools import combinations_with_replacement
import json
import os
from pathlib import Path
import subprocess

from check_reconstruction import (DATA, PAIRS, PRIMES, ROOT, cubic_rank, grading,
                                  local_kernel, mask, quadratic, require)
from check_slice_profiles import (combine, compose, echelon, kernel_of, mul, quotient_coordinates,
                                  rank, reduced_echelon, structure)
from ms_tables import power_kernel, rational_blocks, restrict
from named_tables import block_record, tables


PILOT = DATA / "pilot"
PRIME_LIST = PRIMES + [461]
FROZEN = "7cc166844b5f76c612eb75a07ec0be21afa767fbe64536db6f9d12181167b81c"
SOCLE = ["wwwww", "abw", "Ewww"]


def field_input(pred):
    output = subprocess.check_output(
        ["gp", "-q", str(ROOT / "fingerprint/cotangent_symbols.gp")],
        env=dict(os.environ, BLOCK_LEVELS="[8759]", SYMBOL_BOUND="37"),
        stdin=subprocess.DEVNULL, text=True)
    field, = json.loads(output)["fields"]
    require(field["level"] == pred["level"] == 8759 and
            field["disc"] == pred["discriminant"] == -8759 and
            field["polynomial"] == pred["polynomial"] == "x^3 - x^2 + 18*x + 16", "field")
    program = """
    {
      P=x^3-x^2+18*x+16; B=bnfinit(P,1);
      if(!bnfcertify(B) || B.disc!=-8759 || B.index!=2 || B.no!=1, error("cubic field"));
      if(lift(B.fu)!=[1689519*x^2-429767*x-1490841], error("unit"));
      U=concat(concat([-1],lift(B.fu)),[19,461]);
      R=polrootspadic(P,2,60);
      V=vector(3,j,vector(#U,i,lift(subst(U[i],x,R[j]))%8));
      K=bnfinit(x^2-x+2190,1); pp=[2,7,13,19,23,461];
      vv=vector(#pp,i,my(Q=idealprimedec(K,pp[i])[1]);
        [Q.e,Q.f,4/gcd(4,bnfisprincipal(K,Q,0)[1])]);
      pr=concat(primes(12),[461]);
      signs=vector(3,i,vector(#pr,j,kronecker([-8759,461,-19][i],pr[j])));
      print([V,bnfcertify(K),K.disc,K.cyc,vv,signs]);
    }
    """
    residues, cert, disc, cyc, orders, signs = json.loads(
        subprocess.check_output(["gp", "-q"], input=program, text=True))
    require(cert and disc == -8759 and cyc == [pred["class_group"]["cyclic_order"]]
            and cyc[0] % 8 == 4, "quadratic field")
    require(orders == [[1, 1, 4], [1, 2, 1], [1, 1, 4], [2, 1, 2], [1, 1, 2], [2, 1, 2]]
            and {str(p): v[2] for p, v in zip([2, 7, 13, 19, 23, 461], orders, strict=True)
                 if p != 7} == pred["class_group"]["orders_in_2_part"], "class orders")
    require(all(x % 2 for row in residues for x in row) and field["even_at_2"]
            and field["generators"] == 4 and not any(field["disc_row"]), "Selmer input")
    rows = {p: mask(bits) for p, _, bits in field["rows"]}
    rows.update({p: mask(bits) for p, bits in field["level_rows"]})
    eigen = {2: 1, 19: 1, 461: 1, **{p: int(k == 3) for p, k, _ in field["rows"]}}
    require([eigen[p] for p in (13, 23, 7)] == [1, 1, 0] and
            [signs[1][PRIME_LIST.index(p)] for p in (2, 13, 23, 7)] == [-1, -1, 1, -1],
            "residual traces and twist degrees")
    first = pred["first_order"]
    basis = [rows[p] for p in (13, 23, 7)]
    require(rank(basis) == 3 and basis == list(map(mask, first["basis_rows_w_a_b"])), "row basis")
    coords = quotient_coordinates([], basis)
    # Use t,w,a,b for local_kernel, so the bit masks for w,a,b,E=t+w are 2,4,8,3.
    linear = dict(w=2, a=4, b=8, E=3)
    eps = [coords(mask([u % 4 == 3 for u in row])) << 1 for row in residues]
    gamma = [coords(mask([u in (3, 5) for u in row])) << 1 for row in residues]
    levels = [coords(rows[p]) << 1 for p in (19, 461)]
    require(eps == [sum(linear[x] for x in term.split("+")) for term in first["epsilon"]]
            and gamma == [linear[x] for x in first["gamma"]]
            and levels == [linear[first[f"U_{p} + 1"]] for p in (19, 461)], "local inputs")
    kernel = local_kernel(eps, gamma, levels, [])
    predicted = [quadratic(linear[x], linear[y]) for x, y in pred["quadratic_kernel_basis"]]
    require(kernel == reduced_echelon(predicted) and len(kernel) == 5 and cubic_rank(kernel) == 15,
            "quadratic predictions")
    triples = {"".join(sorted(x)) for x in combinations_with_replacement("wabE", 3)}
    for quad in pred["quadratic_kernel_basis"]:
        triples -= {"".join(sorted(quad + x)) for x in "wabE"}
    require(not pred["quadratic_relations_kill_degree_three"] and
            triples == {"".join(sorted(x)) for x in pred["formal_cubics_surviving"]}, "formal cubics")
    print("PASS 8759 fields, class orders, five independent quadrics and five formal cubics")
    return eigen, signs, {p: coords(row) for p, row in rows.items()}


def model(pred):
    """Eliminate multiples of the frozen polynomials through degree six over F_2."""
    variables = pred["variables"]
    require(variables == list("wabE") and pred["operators"] ==
            ["T_13 + 1", "T_23 + T_13^2", "T_7", "T_2 + T_13"], "operator labels")
    words = ["".join(w) for degree in range(7)
             for w in combinations_with_replacement(sorted(variables), degree)]
    tags = {w: 1 << i for i, w in enumerate(words)}

    def tag(w):
        return tags.get("".join(sorted(w)), 0)

    ideal = []
    for relation in pred["relations"]:
        for multiplier in words:
            row = 0
            for term in relation.split("+"):
                row ^= tag(multiplier + term)
            ideal.append(row)
    basis = [w.replace("1", "") for w in pred["basis"]]
    lifts = [tag(w) for w in basis]
    require(len(words) - rank(ideal) == pred["dimension"] == len(basis) == 16 and
            rank(ideal + lifts) == len(words), "frozen basis in polynomial quotient")
    coord = quotient_coordinates(ideal, lifts)
    require(all(coord(tag(w)) == 0 for w in words if len(w) == 6), "degree six")
    table = [[coord(tag(x + y)) for y in basis] for x in basis]
    inv = structure(table)
    require(inv and inv["hilb"] == pred["hilbert_function"] and
            inv["t"] == pred["socle_dimension"] == len(SOCLE), "polynomial model")
    require(all(not any(table[basis.index(w)][1:]) for w in SOCLE), "socle representatives")
    lost = table[basis.index("wwww")]
    require(rank(lost) == 2 and rank(lost + inv["powers"][3]) == len(inv["powers"][3]),
            "proper quotient with the same layers through degree three")
    print(f"PASS 8759 model: dimension {len(basis)}, Hilbert {inv['hilb']}, socle {SOCLE}")
    return table


def direct_witness(record, target):
    """Test independence on the selected subspace before constructing a multiplication table."""
    g = record["cusp_dim"]
    mats = {p: [int(x, 16) for x in cols] for p, cols in
            zip(PRIME_LIST, record["columns_hex"], strict=True)}
    space, = [v for eig, v in rational_blocks(list(mats.values()), g) if list(eig) == target]

    def w(x):
        return x ^ combine(mats[13], x)

    def a(x):
        return combine(mats[23], x) ^ combine(mats[13], combine(mats[13], x))

    def images(x):
        wx = w(x)
        cube = w(w(wx))
        return w(w(cube)), a(combine(mats[7], wx)), combine(mats[2], cube) ^ combine(mats[13], cube)

    # It suffices to find one vector where the three values are independent.
    require(any(rank(images(x)) == 3 for x in space), "direct socle witness")
    print("PASS 8759: w^5, abw and Ew^3 independent on a common vector in the residual space")


def short_test(pred, expected, eigen):
    """Four Hecke operators on the path-integral lattice, without the cyclic lattice."""
    program = """
    default(parisize,400000000);
    default(parisizemax,8000000000);
    default(nbthreads,4);
    {
      M=msinit(8759,2,1); d=msdim(M); Id=matid(d);
      P=Mat(vector(d,j,Col(mseval(M,Id[,j]))));
      if(d!=772 || #mspathgens(M)[1]!=1541 || matsize(P)!=[1541,d], error("paths"));
      if(denominator(P)!=1 || matrank(Mod(P,2))!=d, error("path lattice"));
      Z=mseisenstein(M)[1]; pp=[23,2,7,13]; cols=List();
      for(i=1,#pp,
        C=mshecke(M,pp[i]);
        if(denominator(C)!=1, error("integrality"));
        if(i==1 && (#Z!=3 || C*Z!=24*Z), error("Eisenstein action"));
        C=C%2;
        listput(cols,vector(d,j,fromdigits(Vecrev(C[,j]),2))));
      print(Vec(cols));
    }
    """
    primes = [23, 2, 7, 13]
    columns = json.loads(subprocess.check_output(["gp", "-q"], input=program, text=True))
    mats = dict(zip(primes, columns, strict=True))
    space = echelon(power_kernel(mats[23], 1))
    require(len(space) == 16, "T_23 primary space")
    restrictions = {p: restrict(op, space) for p, op in mats.items()}
    nil = [[x ^ (eigen[p] << j) for j, x in enumerate(op)] for p, op in restrictions.items()]
    require(all(compose(A, B) == compose(B, A) for A in nil for B in nil), "commuting restrictions")
    require(all(len(power_kernel(A, 0)) == 16 for A in nil), "residual tuple")
    top = 16 - rank([x for op in nil for x in op])
    socle = 16 - rank([sum(A[j] << (16 * i) for i, A in enumerate(nil)) for j in range(16)])
    require(top == socle == 2, "path module top and socle")
    block = block_record(columns, [eigen[p] for p in primes], space)
    require(block["algebra_dim"] == 16, "dimension of four-operator image")
    print("PASS 8759 short test: T_23 isolates dimension 16, image 16, module top and socle both 2")
    check_products(pred, expected, block, primes, eigen)


def check_products(pred, expected, block, primes, eigen):
    table = block["M"]
    inv = structure(table)
    print(f"Observed 8759: dimension {len(table)}, Hilbert {inv['hilb']}, socle {inv['t']}")
    require(len(table) == pred["dimension"] and inv["hilb"] == pred["hilbert_function"]
            and inv["t"] == pred["socle_dimension"], "observed invariants")
    nil = dict(zip(primes, block["named"], strict=True))
    ops = {p: x ^ eigen[p] for p, x in nil.items()}
    w, b, E = nil[13], ops[7], ops[2] ^ ops[13]
    a = ops[23] ^ mul(table, ops[13], ops[13])
    gens = dict(w=w, a=a, b=b, E=E)

    def evaluate(word):
        x = 1
        for letter in word:
            if letter != "1":
                x = mul(table, x, gens[letter])
        return x

    basis = list(map(evaluate, pred["basis"]))
    require(rank(basis) == len(table), "full predicted basis")
    coord = quotient_coordinates([], basis)
    for relation in pred["relations"]:
        value = 0
        for term in relation.split("+"):
            value ^= evaluate(term)
        require(not value, f"relation {relation} failed")
    require([[coord(mul(table, x, y)) for y in basis] for x in basis] == expected, "basis products")
    print("PASS 8759: seven exact relations, rank 16 and all 256 ordered products")
    # Negative control outside the prediction. This lift has the same first-order row.
    wrong = nil[23]
    first = quotient_coordinates(inv["m2"], list(gens.values()))
    require(first(wrong) == first(a) and mul(table, wrong, wrong) == 0 and
            mul(table, wrong, evaluate("ww")) == evaluate("wwww") != 0 and
            mul(table, wrong, E) == evaluate("Eww") != 0, "uncorrected lift")
    print("PASS negative control: a'=T_23+1 fails a'^2=w^4, w^2 a'=0 and Ea'=0")
    return table, inv, nil, ops, gens, coord


def compare(pred, expected, eigen, signs, odd, raw_path):
    with gzip.open(PILOT / "hecke_named_8759.json.gz", "rt") as handle:
        record = json.load(handle)
    if raw_path:
        raw = json.loads(raw_path.read_text())
        raw["columns_hex"] = [[format(x, "x") for x in col] for col in raw.pop("columns")]
        require(raw == record, "fresh GP matrix record")
        print("PASS 8759 fresh GP metadata and all matrix columns")
    require(record["level"] == 8759 and record["primes"] == PRIME_LIST and
            record["level_primes"] == [19, 461] and record["bound"] == 1540 and
            record["cusp_dim"] == 769 and record["symbol_dim"] == 772 and
            record["seed"] == 1 and record["index_valuation"] < record["precision"] == 256,
            "matrix metadata")
    target = [eigen[p] for p in PRIME_LIST]
    direct_witness(record, target)
    rebuilt = tables(record)
    block, = [b for b in rebuilt["blocks"] if b["eigen"] == target]
    require(rebuilt["commute"] and block["block_dim"] == block["algebra_dim"] and
            block["cyclic"], "regular local block")
    table, inv, nil, ops, gens, coord = check_products(pred, expected, block, PRIME_LIST, eigen)
    m2, m3 = inv["powers"][1:3]
    lifts = list(gens.values())
    require(rank(m2 + lifts) == len(table) - 1, "cotangent basis")
    first = quotient_coordinates(m2, lifts)
    for p in PRIME_LIST[1:]:
        require(first(nil[p]) == odd[p] and coord(nil[p]) < 1 << 12, f"odd operator at {p}")
    require(all(mul(table, nil[p], nil[p]) == 0 for p in (19, 461)), "level relations")
    products = [mul(table, lifts[i], lifts[j]) for i, j in PAIRS]
    tags = [1 << i for i in range(len(PAIRS))] + [0] * len(m3)
    measured = reduced_echelon(kernel_of(tags, products + m3))
    predicted = [quadratic(1 << pred["variables"].index(x), 1 << pred["variables"].index(y))
                 for x, y in pred["quadratic_kernel_basis"]]
    require(measured == reduced_echelon(predicted), "quadratic kernel in w,a,b,E")
    for row, dims in zip(signs, ([12, 4], [8, 8], [8, 8]), strict=True):
        values = [ops[p] for p, sign in zip(PRIME_LIST, row, strict=True) if sign]
        grading(table, values, [int(sign < 0) for sign in row if sign], dims)
    print("PASS 8759: all twelve odd rows, quadratic kernel and three named twist gradings")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--model-only", action="store_true")
    mode.add_argument("--short", action="store_true")
    mode.add_argument("--raw", type=Path)
    args = parser.parse_args()
    data = (PILOT / "prediction_8759.json").read_bytes()
    require(hashlib.sha256(data).hexdigest() == FROZEN, "prediction differs from commit 1cff2e486")
    pred = json.loads(data)
    eigen, signs, odd = field_input(pred)
    expected = model(pred)
    if args.short:
        short_test(pred, expected, eigen)
    elif not args.model_only:
        compare(pred, expected, eigen, signs, odd, args.raw)


if __name__ == "__main__":
    main()
