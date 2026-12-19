#!/usr/bin/env python3
"""Replay the level 6167 prediction with Python 3.12 and PARI/GP 2.15.4.

--field-only builds the quotient without modular symbols.
The default also computes the path matrices from scratch.
"""
import argparse
import hashlib
import json
import os
import subprocess

from check_reconstruction import (DATA, PAIRS, PRIMES, ROOT, cubic_rank, local_kernel,
                                  mask, quadratic, require)
from check_slice_profiles import (brute_profile, compose, echelon, kernel_of, mul,
                                  quotient_coordinates, rank, reduced_echelon, structure)
from ms_tables import power_kernel, restrict
from named_tables import block_record

FROZEN = "7c64a03ec3bc281b8123b7ce385e76f5076f4c4987cfbcc7a9d7ac7cad0ed7ad"
LABELS = [2, 3, 5, 11]


def field_input(pred):
    output = subprocess.check_output(
        ["gp", "-q", str(ROOT / "fingerprint/cotangent_symbols.gp")],
        env=dict(os.environ, BLOCK_LEVELS="[6167]", SYMBOL_BOUND="37"),
        stdin=subprocess.DEVNULL, text=True)
    field, = json.loads(output)["fields"]
    require(field["level"] == pred["level"] == 6167 and
            field["disc"] == pred["discriminant"] == -6167 and
            field["polynomial"] == pred["polynomial"] == "x^3 - x^2 - 14*x - 32", "field")
    program = """
    {
      P=x^3-x^2-14*x-32; K=bnfinit(P,1);
      if(!bnfcertify(K) || K.disc!=-6167 || K.index!=2 || K.no!=1, error("cubic field"));
      if(lift(K.fu)!=[-2490445*x^2+6683763*x+29553045] || norm(K.fu[1])!=-1, error("unit"));
      U=[-1,lift(K.fu[1]),7,881]; R=polrootspadic(P,2,60);
      V=vector(3,j,vector(#U,i,lift(subst(U[i],x,R[j]))%8));
      print([V,vector(4,j,kronecker(881,[2,3,5,11][j])),kronecker(881,7)]);
    }
    """
    residues, signs, chi7 = json.loads(subprocess.check_output(["gp", "-q"], input=program, text=True))
    require(pred["field_basis"] == ["-1", "-2490445*x^2 + 6683763*x + 29553045", "7", "881"]
            and sorted(row[1] for row in residues) == [1, 3, 5] and field["even_at_2"]
            and field["generators"] == 4 and not any(field["disc_row"]), "Selmer and unit data")
    require(pred["genus_character"] == 881 and signs == pred["signs_at_2_3_5_11"]
            and chi7 == -1, "genus character")
    rows = {p: mask(bits) for p, _, bits in field["rows"]}
    rows.update({p: mask(bits) for p, bits in field["level_rows"]})
    eigen = {2: 1, 7: 1, 881: 1, **{p: int(k == 3) for p, k, _ in field["rows"]}}
    require(pred["variables"] == list("tabc") and pred["operators"] ==
            [f"T_{p}" + (" + 1" if eigen[p] else "") for p in LABELS], "operator labels")
    basis = [rows[p] for p in LABELS[1:]]
    require(rank(basis) == 3 and basis == list(map(mask, pred["basis_rows_a_b_c"])), "row basis")
    coord = quotient_coordinates([], basis)

    def convert(bits):
        return coord(mask(bits)) << 1  # bit zero is t

    def linear(expr):
        return sum(1 << pred["variables"].index(x) for x in expr.split("+")) if expr != "0" else 0

    residues.sort(key=lambda row: [5, 3, 1].index(row[1]))
    eps = [convert([z % 4 == 3 for z in row]) for row in residues]
    gamma = [convert([z in (3, 5) for z in row]) for row in residues]
    odd = {p: coord(row) << 1 for p, row in rows.items()}
    levels = [odd[p] for p in (7, 881)]
    require(eps == list(map(linear, pred["epsilon"])) and gamma == list(map(linear, pred["gamma"]))
            and levels == [linear(pred["level_rows"][str(p)]) for p in (7, 881)], "local inputs")
    kernel = local_kernel(eps, gamma, levels, [])
    expected = [quadratic(linear(x), linear(y)) for x, y in pred["relations"]]
    require(kernel == reduced_echelon(expected) and len(kernel) == len(expected) == 7, "quadrics")
    require(cubic_rank(kernel) == pred["cubic_multiple_rank"] == 20
            and pred["quadratic_relations_kill_degree_three"], "cubic prediction")
    print("PASS 6167 fields, unit residues 5,3,1, level classes a,a+b+c, seven quadrics, cubic rank 20")
    return eigen, odd, kernel


def model(pred, kernel):
    """Polynomial quotient in the committed basis. All degrees above two vanish."""
    words = [w.strip("1") for w in pred["basis"]]
    require(words[:5] == ["", "t", "a", "b", "c"] and len(words) == 8, "basis")

    def tag(w):
        i, j = sorted(pred["variables"].index(x) for x in w)
        return 1 << PAIRS.index((i, j))

    lifts = list(map(tag, words[5:]))
    require(rank(kernel + lifts) == len(PAIRS), "quadratic basis")
    coord = quotient_coordinates(kernel, lifts)

    def reduce(w):
        if len(w) < 2:
            return 1 << words.index(w)
        return coord(tag(w)) << 5 if len(w) == 2 else 0

    return [[reduce(x + y) for y in words] for x in words]


def check_invariants(label, pred, table):
    inv = structure(table)
    require(len(table) == pred["dimension"] and inv["hilb"] == pred["hilbert_function"]
            and inv["t"] == pred["socle_dimension"] and not inv["powers"][2], "invariants")
    # The 3 by 3 zero block proves polynomial vanishing even over extensions.
    require(all(table[i][j] == 0 for i in [1, 3, 4] for j in [1, 3, 4])
            and pred["determinant_polynomial"] == "0", "square-zero plane")
    ranks = [rank([mask([((table[i][j] >> 5) & mu).bit_count() % 2 for j in range(1, 5)])
                   for i in range(1, 5)]) for mu in range(1, 8)]
    profile = brute_profile(table)
    maximum = max(i for i, count in enumerate(profile) if count)
    bound = len(table) + 1 - inv["t"]
    require(ranks == pred["quadratic_slice_ranks_nonzero"] and
            profile == pred["full_slice_profile_by_rank"] and bound == pred["type_bound"] and
            maximum == pred["maximum_slice_rank"] and bound - maximum == pred["deficit"], "slices")
    print(f"{label}: dimension {len(table)}, Hilbert {inv['hilb']}, socle {inv['t']}, "
          f"slices {profile}, maximum {maximum}, deficit {bound-maximum}")


def symbols(eigen):
    program = """
    default(parisize,400000000);
    default(parisizemax,8000000000);
    default(nbthreads,4);
    {
      M=msinit(6167,2,1); d=msdim(M); Id=matid(d);
      P=Mat(vector(d,j,Col(mseval(M,Id[,j]))));
      if(d!=590 || #mspathgens(M)[1]!=1177 || matsize(P)!=[1177,d], error("paths"));
      if(denominator(P)!=1 || matrank(Mod(P,2))!=d, error("path lattice"));
      Z=mseisenstein(M)[1]; pp=primes(12); cols=List();
      for(i=1,#pp,
        C=mshecke(M,pp[i]);
        if(denominator(C)!=1, error("integrality"));
        if(pp[i]==3 && (#Z!=3 || C*Z!=4*Z), error("Eisenstein action"));
        C=C%2;
        listput(cols,vector(d,j,fromdigits(Vecrev(C[,j]),2))));
      print(Vec(cols));
    }
    """
    columns = json.loads(subprocess.check_output(["gp", "-q"], input=program, text=True))
    mats = dict(zip(PRIMES, columns, strict=True))
    space = echelon(power_kernel(mats[3], 1))
    require(len(space) == 8, "T_3 primary space")
    ops = {p: restrict(op, space) for p, op in mats.items()}
    require(all(compose(A, B) == compose(B, A) for A in ops.values() for B in ops.values()),
            "commutation")
    require(all(len(power_kernel(A, eigen[p])) == 8 for p, A in ops.items()), "residual tuple")
    block = block_record(columns, [eigen[p] for p in PRIMES], space)
    require(block["algebra_dim"] == 8, "dimension of the operator image")
    return block


def compare(pred, expected, eigen, odd, kernel):
    block = symbols(eigen)
    table = block["M"]
    nil = dict(zip(PRIMES, block["named"], strict=True))
    lifts = [nil[p] for p in LABELS]
    inv = structure(table)
    require(inv["e"] == 4 and rank(inv["m2"] + lifts) == 7, "cotangent basis")
    first = quotient_coordinates(inv["m2"], lifts)
    for p in PRIMES[1:]:
        require(first(nil[p]) == odd[p], f"first order at {p}")
    products = [mul(table, lifts[i], lifts[j]) for i, j in PAIRS]
    tags = [1 << i for i in range(len(PAIRS))]
    measured = reduced_echelon(kernel_of(tags, products))
    require(not inv["powers"][2] and measured == kernel, "measured kernel")
    gens = dict(zip(pred["variables"], lifts, strict=True))
    basis = [1, *lifts, *(mul(table, gens[x], gens[y]) for x, y in pred["basis"][5:])]
    require(rank(basis) == len(table), "full predicted basis")
    coord = quotient_coordinates([], basis)
    observed = [[coord(mul(table, x, y)) for y in basis] for x in basis]
    check_invariants("Symbols", pred, observed)
    require(observed == expected, "basis products in frozen coordinates")
    print("PASS 6167: 11 odd rows, seven relations, 64 ordered products and 256 slices")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--field-only", action="store_true")
    args = parser.parse_args()
    data = (DATA / "pilot/prediction_6167.json").read_bytes()
    require(hashlib.sha256(data).hexdigest() == FROZEN, "prediction differs from commit 03aa32d12")
    pred = json.loads(data)
    eigen, odd, kernel = field_input(pred)
    expected = model(pred, kernel)
    check_invariants("Field", pred, expected)
    if not args.field_only:
        compare(pred, expected, eigen, odd, kernel)


if __name__ == "__main__":
    main()
