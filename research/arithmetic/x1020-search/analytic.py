"""Reproduce the conditional analytic bounds with the pinned radix-rank checkout."""

import argparse
import json
import os
import struct
import subprocess
import sys
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path

import numpy as np

from roots import check_sign
from score import fibre, pari
from verify import HERE

REV = "7f96064adeb96a13e2c91ec5860abab30a761be4"


def prepare(sign, root, work):
    a, b = sign["r"]
    check_sign(sign)
    E = pari("(a,b)->ellminimalmodel(ellinit([a,b]))")(*fibre(a, b))
    bad = [int(p) for p, k, s in sign["bad"]]
    N = prod(p ** int(E.elllocalred(p)[0]) for p in bad)
    rec = {
        "id": f"{a}_{b}",
        "ainvs": [str(E[i]) for i in range(5)],
        "conductor": str(N),
        "bad_primes": list(map(str, bad)),
        "rank_lower_bound": 27,
    }
    work.mkdir(parents=True, exist_ok=True)
    file = work / "input.json"
    file.write_text(json.dumps(rec))
    subprocess.run([sys.executable, root / "scripts/prep_curve.py", file, work], check=True)
    return json.loads((work / "curve.json").read_text())


def audit(work, parameter, pmax):
    """Check the entire prime roster and Hasse ranges, sample traces with PARI."""
    E = pari.ellinit(list(fibre(*parameter)))
    primes = [int(p) for p in pari.primes([2, isqrt(pmax)])]
    digest = sha256()
    step = 10_000_000
    for lo in range(0, pmax, step):
        hi = min(lo + step, pmax)
        raw = (work / f"c.{lo:012}-{hi:012}.rap").read_bytes()
        digest.update(raw)
        magic, l, h, n = struct.unpack_from("<4sQQQ", raw)
        if (magic, l, h) != (b"RAP1", lo, hi) or len(raw) != 28 + 6 * n:
            raise ValueError("block format")
        gaps = np.frombuffer(raw, "<u2", n, 28)
        xs = lo + np.cumsum(gaps, dtype=np.int64)
        ys = np.frombuffer(raw, "<i4", n, 28 + 2 * n).astype(np.int64)
        # Odd-only segmented sieve. All block endpoints are even.
        sieve = np.ones((hi - lo) // 2, dtype=bool)
        if lo == 0:
            sieve[0] = False
        for p in primes[1:]:
            if p * p >= hi:
                break
            start = max(p * p, ((lo + p - 1) // p) * p)
            if start % 2 == 0:
                start += p
            sieve[(start - lo) // 2 :: p] = False
        odd = lo + 1 + 2 * np.flatnonzero(sieve)
        if not np.array_equal(xs, odd if lo else np.insert(odd, 0, 2)):
            raise ValueError("prime roster")
        if np.any(ys * ys > 4 * xs):
            raise ValueError("Hasse")
        for i in [0, n // 2, n - 1]:
            if int(E.ellap(int(xs[i]))) != int(ys[i]):
                raise ValueError("sampled trace")
    return digest.hexdigest()


def certify(sign, entry, root, python, threads):
    a, b = entry["r"]
    work = Path("rr") / f"{a}_{b}"
    cv = prepare(sign, root, work)
    if cv["N"] != entry["N"] or cv["root_number"] != -1 or cv["target"] != 29:
        raise ArithmeticError("curve metadata mismatch")
    prefix = work / "c"
    binary = root / "target/release"
    subprocess.run(
        [
            binary / "ap",
            cv["c4"],
            cv["c6"],
            work / "small_ap.txt",
            "0",
            str(entry["pmax"]),
            prefix,
            str(threads),
        ],
        env=dict(os.environ, AP_BLOCK="10000000"),
        check=True,
    )
    if audit(work, (a, b), entry["pmax"]) != entry["trace_sha256"]:
        raise ArithmeticError("trace block mismatch")
    # Certify the saved test polynomial directly. No floating optimisation is needed.
    job = work / "kernel.json"
    job.write_text(json.dumps({"target": 29, "radix_end": entry["kernel"]}))
    output = subprocess.check_output(
        [python, root / "scripts/cert_fast.py", work / "curve.json", prefix, job, "radix_end"],
        text=True,
    )
    result = json.loads(output.strip().splitlines()[-1])
    print(a, b, result, flush=True)
    if result["primes"] != entry["primes"] or result["terms"] != entry["terms"]:
        raise ArithmeticError("prime support mismatch")
    if result["proven"] != entry["below_29"]:
        raise ArithmeticError("threshold decision changed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("radix", type=Path)
    cli.add_argument("flint_python", type=Path)
    cli.add_argument("--threads", type=int, default=8)
    args = cli.parse_args()
    root = args.radix.resolve()
    if subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip() != REV:
        raise ValueError(f"expected radix-rank {REV}")
    subprocess.run(
        [
            "git",
            "-C",
            root,
            "diff",
            "--quiet",
            "HEAD",
            "--",
            "src",
            "scripts",
            "Cargo.toml",
            "Cargo.lock",
        ],
        check=True,
    )
    signs = {tuple(s["r"]): s for s in json.loads((HERE / "signs.json").read_text())}
    for entry in json.loads((HERE / "analytic.json").read_text()):
        certify(signs[tuple(entry["r"])], entry, root, args.flint_python, args.threads)
