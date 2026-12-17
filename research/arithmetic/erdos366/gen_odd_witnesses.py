#!/usr/bin/env python3
"""Find a simple odd prime of N - 1 for each distinct center in odd-transcript.txt.

PARI/gp is used only to find factorizations and primitive roots; certify_odd.py
checks every witness and certificate with Python integers alone.
Writes odd-witnesses.json.  Usage: gen_odd_witnesses.py
"""
import json
import pathlib
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
TRIAL = 10**12


def gp(expr):
    out = subprocess.run(["gp", "-q", "-f", "--default", "parisizemax=2000000000"],
                         input=expr + "\n", capture_output=True, text=True, check=True).stdout
    return out.strip()


def factor(n):
    text = gp(f"M=factor({n}); for(i=1,#M~, print(M[i,1],\" \",M[i,2]))")
    return {int(p): int(e) for p, e in (line.split() for line in text.splitlines())}


def certificate(p, certs):
    if p < TRIAL or str(p) in certs:
        return
    fac = factor(p - 1)
    z = int(gp(f"lift(znprimroot({p}))"))
    certs[str(p)] = {"z": z, "factors": {str(q): e for q, e in sorted(fac.items())}}
    for q in fac:
        certificate(q, certs)


def main():
    centers = sorted({int(line.split("N=")[1]) for line in
                      (HERE / "odd-transcript.txt").read_text().splitlines()
                      if line.startswith("hit ")})
    witnesses, certs = {}, {}
    for N in centers:
        fac = factor(N - 1)
        simple = sorted(p for p, e in fac.items() if e == 1 and p % 2)
        if not simple:
            raise SystemExit(f"N = {N}: N - 1 has no simple odd prime: {fac}")
        p = simple[0]
        witnesses[str(N)] = p
        certificate(p, certs)
        print(N, p)
    (HERE / "odd-witnesses.json").write_text(
        json.dumps({"witnesses": witnesses, "certificates": certs}, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
