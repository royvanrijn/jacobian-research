#!/usr/bin/env python3
"""Local factors with residue field F_2 of T/2T at odd squarefree level, with named Hecke operators.

Usage:
  python3 named_tables.py build WORK/named_<N>.json    write data/named/hecke_named_<N>.json.gz and named_<N>.json
  python3 named_tables.py check                        recompute every named_<N>.json from its .json.gz

Input: the matrices mod 2 on L/2L written by hecke_squarefree.gp, for T_p with p <= 37 and U_l with l dividing
the level N, where L = T v is free of rank one over the Hecke ring T, so that L/2L is the regular representation
of T/2T.  As in ms_tables.py, a joint generalized eigenspace with eigenvalues in F_2 whose algebra has the
dimension of the space is one local factor of T/2T.  For such a block the record holds the multiplication table
in a basis starting with 1, and for every named operator the coordinates of T_p - (its eigenvalue) in that basis.

Only the Python standard library is used.
"""
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from check_slice_profiles import combine, compose, quotient_coordinates, rank, structure  # noqa: E402
from ms_tables import local_algebra, rational_blocks, restrict  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "data", "named")
META = ["level", "symbol_dim", "cusp_dim", "bound", "precision", "index_valuation", "seed", "pari_version", "primes",
        "level_primes"]


def block_record(mats, eig, basis):
    v = len(basis)
    ops = local_algebra(mats, eig, basis)
    rec = {"eigen": list(eig), "block_dim": v, "algebra_dim": len(ops)}
    if len(ops) != v:
        return rec

    def flat(op):
        return sum(col << (j * v) for j, col in enumerate(op))

    coordinates = quotient_coordinates([], [flat(op) for op in ops])
    M = [[coordinates(flat(compose(a, b))) for b in ops] for a in ops]
    s = structure(M)
    if s is None:
        raise SystemExit("the table of a block is not a local algebra")
    named = []
    for cols, eps in zip(mats, eig):
        R = restrict(cols, basis)
        named.append(coordinates(flat([col ^ (eps << j) for j, col in enumerate(R)])))
    if any(x is None for x in named):
        raise SystemExit("a named operator is outside the algebra")
    rec["cyclic"] = any(rank([combine(op, 1 << j) for op in ops]) == v for j in range(v))
    rec.update({"hilbert": s["hilb"], "socle": s["t"], "M": M, "named": named})
    return rec


def tables(record):
    g = record["cusp_dim"]
    mats = [[int(x, 16) for x in cols] for cols in record["columns_hex"]]
    if len(mats) != len(record["primes"]) or any(len(cols) != g or any(c >> g for c in cols) for cols in mats):
        raise SystemExit("square matrices expected, one for each named operator")
    commute = all(compose(mats[a], mats[b]) == compose(mats[b], mats[a])
                  for a in range(len(mats)) for b in range(a + 1, len(mats)))
    out = {key: record[key] for key in META}
    out["commute"] = commute
    out["blocks"] = [block_record(mats, eig, basis) for eig, basis in rational_blocks(mats, g)]
    return out


def summary(out):
    print(f"level {out['level']}: T/2T of dimension {out['cusp_dim']}, 2-adic index 2^{out['index_valuation']}, "
          f"operators {out['primes']} commute: {out['commute']}")
    for b in out["blocks"]:
        print(f"  eigenvalues {''.join(map(str, b['eigen']))}: block {b['block_dim']}, algebra {b['algebra_dim']}, "
              f"cyclic {b.get('cyclic')}, Hilbert {b.get('hilbert')}, socle {b.get('socle')}")


def build(path, OUT=OUT):
    with open(path, encoding="utf-8") as handle:
        raw = json.load(handle)
    record = {key: raw[key] for key in META}
    record["columns_hex"] = [[format(x, "x") for x in cols] for cols in raw["columns"]]
    os.makedirs(OUT, exist_ok=True)
    name = os.path.join(OUT, f"hecke_named_{record['level']}.json.gz")
    with open(name, "wb") as handle:
        with gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as packed:
            packed.write((json.dumps(record, separators=(",", ":")) + "\n").encode("utf-8"))
    out = tables(record)
    with open(os.path.join(OUT, f"named_{record['level']}.json"), "w", encoding="utf-8", newline="\n") as handle:
        json.dump(out, handle, separators=(",", ":"))
        handle.write("\n")
    summary(out)


def check():
    names = sorted(n for n in os.listdir(OUT) if n.startswith("hecke_named_") and n.endswith(".json.gz"))
    ok = bool(names)
    for name in names:
        with gzip.open(os.path.join(OUT, name), "rt", encoding="utf-8") as handle:
            record = json.load(handle)
        out = tables(record)
        with open(os.path.join(OUT, f"named_{record['level']}.json"), encoding="utf-8") as handle:
            stored = json.load(handle)
        good = (out == stored and out["commute"] and out["index_valuation"] < out["precision"]
                and all(b["block_dim"] == b["algebra_dim"] and b["cyclic"] for b in out["blocks"]))
        print(("PASS  " if good else "FAIL  ") + f"{name}: blocks recomputed and equal to named_{record['level']}.json; "
              "operators commute; every block is cyclic and carries an algebra of its own dimension", flush=True)
        ok = ok and good
    print("ALL PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "build":
        build(sys.argv[2])
    elif len(sys.argv) == 4 and sys.argv[1] == "build":
        build(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 2 and sys.argv[1] == "check":
        check()
    else:
        raise SystemExit(__doc__)
