"""Check the six root numbers or attempt a separate bounded PARI descent."""

import json
import subprocess
import sys
from math import prod
from pathlib import Path

from score import fibre, pari
from verify import HERE, Q, records, specialize


def check_sign(data):
    a, b = data["r"]
    E = pari("(a,b)->ellminimalmodel(ellinit([a,b]))")(*fibre(a, b))
    bad = [(int(p), k, s) for p, k, s in data["bad"]]
    if abs(int(pari("e->e.disc")(E))) != prod(p**k for p, k, _ in bad) or len(
        {p for p, _, _ in bad}
    ) != len(bad):
        raise ValueError("factorization")
    for p, k, s in bad:
        if k < 1 or p <= 1 or not pari(p).isprime() or E.ellrootno(p) != s:
            raise ValueError((p, k, s))
    # The archimedean contribution over Q is -1.
    if -prod(s for _, _, s in bad) != data["sign"]:
        raise ValueError("sign")
    print(f"r={a}/{b}  root number {data['sign']:+d}", flush=True)


def descend(data, w):
    a, b = data["r"]
    primes = [int(p) for p, _, _ in data["bad"]]
    E = list(fibre(a, b))
    P = specialize(a, b) + [(Q(x), Q(y)) for x, y in w["extra"]]
    pts = "[" + ",".join(f"[{x},{y}]" for x, y in P) + "]"
    cmd = f'addprimes({primes});e=ellinit({E});z=ellrank(e,0,{pts});print("rank=",z[1..3]);quit\n'
    gp = Path(sys.executable).parent / "gp"
    try:
        job = subprocess.run(
            [
                str(gp),
                "-fq",
                "-s",
                "256M",
                "--default",
                "parisizemax=6G",
                "--default",
                "nbthreads=1",
            ],
            check=False,
            input=cmd,
            text=True,
            stdout=subprocess.PIPE,
            timeout=120,
        )
    except subprocess.TimeoutExpired:
        print("descent timed out")
        return
    if job.returncode or "rank=" not in job.stdout:
        raise ArithmeticError("descent failed")
    print(job.stdout.strip())


if __name__ == "__main__":
    leaders = {tuple(w["r"]): w for w in records() if w["lower_bound"] >= 26}
    for data in json.loads((HERE / "signs.json").read_text()):
        w = leaders.pop(tuple(data["r"]))
        check_sign(data)
        if "--descent" in sys.argv:
            descend(data, w)
    if leaders:
        raise ValueError("missing root number")
    for data in json.loads((HERE / "promotion.json").read_text()):
        if data["sign"] is not None:
            check_sign(data)
