#!/usr/bin/env python3
"""Dyadic class columns of the cubic fields at the prime levels of the database (PARI/GP 2.15.4).

Usage: python3 check_open_cotangent_row.py

For every prime level p = 7 mod 8 of a characteristic-2 dihedral record in data/records.json, list the
cubic fields of discriminant -p with nflist, certify their class groups with bnfcertify, and for the
fields with 2-class group cyclic (h = 1) record the class number n and the column b of the three dyadic
primes in Cl/2Cl.  It checks that no such field has 4 | n and b = 000, so the database contains no
example of the open row of the cotangent case table, and prints the fields with h = 1 and 4 | n.
"""
import json
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")

GP = r"""
cols(p) = {
  my(L = nflist("S3", p, 1), out = List());
  for (i = 1, #L,
    my(f = L[i], K = bnfinit(f, 1), D = idealprimedec(K, 2));
    if (K.disc != -p, error("discriminant"));
    if (!bnfcertify(K), error("certification"));
    if (#D != 3, next);
    my(cyc = K.cyc, ev = [j | j <- [1..#cyc], cyc[j] % 2 == 0], b = []);
    if (#ev == 1,
      my(j = ev[1]);
      b = vector(3, k, bnfisprincipal(K, D[k], 0)[j] % 2));
    listput(out, [p, Vec(f), K.no, cyc, #ev, b]));
  Vec(out);
}
"""


def isprime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


def main():
    with open(os.path.join(DATA, "records.json"), encoding="utf-8") as handle:
        records = json.load(handle)
    levels = sorted({r["Level"] for r in records
                     if r["Char"] == 2 and r["ResD"] == 1 and isprime(r["Level"]) and r["Level"] % 8 == 7})
    program = GP + "".join(f"print(cols({p}));\n" for p in levels)
    result = subprocess.run(["gp", "-fq", "-s", "256M"], input=program, capture_output=True, text=True,
                            check=True, timeout=1800)
    lines = [line for line in result.stdout.splitlines() if line.strip()]
    if len(lines) != len(levels):
        raise ValueError("unexpected PARI output")
    open_row, quartic, cyclic = [], [], 0
    for p, line in zip(levels, lines):
        for p2, poly, n, cyc, h, b in json.loads(line.replace("[[", "[[").replace("Vecsmall", "")):
            if h != 1:
                continue
            cyclic += 1
            if n % 4 == 0:
                quartic.append((p, poly, n, "".join(map(str, b))))
                if b == [0, 0, 0]:
                    open_row.append((p, poly, n))
    print(f"{len(levels)} prime levels p = 7 mod 8; {cyclic} cubic fields with three dyadic primes and h = 1")
    for row in quartic:
        print("h = 1, 4 | n:", row)
    if open_row:
        raise ValueError(f"field in the open row: {open_row}")
    print("no field with h = 1, 4 | n and b = 000")


if __name__ == "__main__":
    main()
