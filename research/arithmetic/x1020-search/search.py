"""Replay the bounded point searches for a fibre or the entire roster.

Use prepare.py first and put the scratch directory on PYTHONPATH.
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import isqrt

from half_lattice_pointed_sieve import linear_combination_python, make_chart
from oracle import CosetOracle

from score import fibre, pari
from verify import HERE, MODEL, records, specialize

centres = json.loads((HERE / "centres.json").read_text())
G = MODEL["gram"]
for v in centres:
    if len(v) != 17 or sum(v[i] * v[j] * int(G[i][j]) for i in range(17) for j in range(17)) != 12:
        raise ArithmeticError("invalid section vector")
primes = [p for p in range(5, 3000) if all(p % d for d in range(2, isqrt(p) + 1))]


class Filter:
    """Discovery filter only. The certificate uses the full group law."""

    def __init__(self, A, B):
        self.pivots = {}
        self.tests = []
        self.basis = []
        for p in primes:
            a, b = A % p, B % p
            if (4 * a**3 + 27 * b * b) % p == 0:
                continue
            roots = [x for x in range(p) if ((x * x + a) * x + b) % p == 0]
            if len(roots) == 1:
                r = roots[0]
                self.tests.append((p, r, 3 * r * r + a))
                if len(self.tests) == 64:
                    break

    def add(self, P):
        x, _y = P
        m, n = x.numerator, x.denominator
        col = 0
        for p, r, special in self.tests:
            # Square denominator. At a pole take the trivial character.
            v = 1 if n % p == 0 else ((m - r * n) % p or special)
            col = (col << 1) | int(pow(v, (p - 1) // 2, p) == p - 1)
        while col:
            k = col.bit_length()
            if k not in self.pivots:
                self.pivots[k] = col
                self.basis.append(P)
                return True
            col ^= self.pivots[k]
        return False


def search(E, points, Filt, rep, H):
    Q = linear_combination_python(E, points, rep)
    chart = make_chart(E, Q)
    f = chart.coefficients
    roots = pari.Polrev(list(f)).hyperellratpoints(H)
    hits = {(int(x.numerator()), int(x.denominator())) for x, y in roots}
    if f[4] >= 0 and isqrt(f[4]) ** 2 == f[4]:
        hits.add((1, 0))
    return admit(chart, hits, Filt)


def admit(chart, hits, Filt):
    f = chart.coefficients
    gains = []
    for n, d in sorted(hits):
        z2 = sum(c * n**i * d ** (4 - i) for i, c in enumerate(f))
        z = isqrt(z2)
        if z * z != z2:
            raise ArithmeticError("not a square")
        P = chart.map_point(n, d, z)
        if P is not None and Filt.add(P):
            gains.append([n, d])
    return gains


def masks(d, stage):
    if stage in ("adapt", "repeat"):
        for w in (1, 2):
            for bits in combinations(range(17, d), w):
                for c in centres:
                    yield [x % 2 for x in c] + [int(j in bits) for j in range(17, d)]
        return
    prefix = {"low": "low", "diverse": ""}.get(stage, f"extra{stage}:")
    used = set()
    i = 0
    while len(used) < 4096:
        m = int.from_bytes(sha256(f"{prefix}{i}".encode()).digest(), "big") % (1 << d)
        i += 1
        if not m or m in used:
            continue
        used.add(m)
        yield [m >> j & 1 for j in range(d)]


def representatives(E, P, stage):
    d = len(P)
    e = pari.ellinit(list(E[3:]))
    g = e.ellheightmatrix([[pari(str(c)) for c in point] for point in P])
    gram = [[int((g[i, j] * 1000000).round()) for j in range(d)] for i in range(d)]
    oracle = CosetOracle(gram)
    pool = []
    for v in masks(d, stage):
        norm, rep, _ = oracle.solve(v)
        if [x % 2 for x in rep] != v:
            raise ArithmeticError("parity")
        pool.append((-norm, sum(x << i for i, x in enumerate(v)), rep))
    pool.sort()
    if stage in ("low", "short"):
        selected = pool[-128:][::-1]
    elif stage == "diverse":
        selected = pool[:96] + pool[-32:]
    else:
        selected = pool[:128]
    return [c for _, _, c in selected]


HEIGHT = {
    "adapt": 32768,
    "repeat": 65536,
    "diverse": 98304,
    "low": 65536,
    "seed": 131072,
    "full": 131072,
    "short": 131072,
    "odd0": 98304,
    "odd1": 98304,
}


def replay_hits(w):
    """Check all ten additions in order on a leading fibre, without sieving."""
    a, b = w["r"]
    E = (0, 0, 0, *fibre(a, b))
    filt = Filter(*E[3:])
    for P in specialize(a, b):
        filt.add(P)
    for stage, rows in w["chart_hits"].items():
        basis = filt.basis.copy()
        for row in rows:
            i, hits = row[0], row[-1]
            rep = centres[i] if stage == "4096" else row[1]
            Q = linear_combination_python(E, basis, rep)
            chart = make_chart(E, Q)
            H = 4096 if stage == "4096" else HEIGHT[stage]
            if any(not (0 <= d <= H and abs(n) <= H) for n, d in hits):
                raise ArithmeticError("box")
            if admit(chart, hits, filt) != hits:
                raise ArithmeticError("chart did not give the stated gain")
        if len(filt.basis) != w["stages"][stage][-1]:
            raise ArithmeticError("count")
        print(f"{a}/{b} {stage} {len(basis)} -> {len(filt.basis)}", flush=True)
    if filt.basis[17:] != [(F(x), F(y)) for x, y in w["extra"]]:
        raise ArithmeticError("hit mismatch")


def replay(w):
    a, b = w["r"]
    E = (0, 0, 0, *fibre(a, b))
    sections = specialize(a, b)
    saved = {"sections": sections}
    for stage, (parent, *targets) in w["stages"].items():
        filt = Filter(*E[3:])
        for P in saved[parent]:
            filt.add(P)
        for target in targets:
            if parent == "sections":
                basis, charts, H = sections, centres, int(stage)
            else:
                basis = filt.basis[:18] if stage == "seed" else filt.basis.copy()
                charts, H = representatives(E, basis, stage), HEIGHT[stage]
            before = len(filt.basis)
            for c in charts:
                search(E, basis, filt, c, H)
            after = len(filt.basis)
            print(f"{a}/{b} {stage} {before} -> {after}", flush=True)
            if after != target:
                raise ArithmeticError("unexpected filter count")
        saved[stage] = filt.basis
    wanted = [P for i, P in enumerate(sections) if i not in w["omit"]] + [
        (F(x), F(y)) for x, y in w["extra"]
    ]
    if saved[w["winner"]] != wanted:
        raise ArithmeticError("witness mismatch")


if __name__ == "__main__":
    if sys.argv[1:] == ["--hits"]:
        for w in records():
            if "chart_hits" in w:
                replay_hits(w)
        sys.exit(0)
    selected = set(sys.argv[1:])
    jobs = [w for w in records() if not selected or "/".join(map(str, w["r"])) in selected]
    if selected and len(jobs) != len(selected):
        raise ValueError("unrecognized parameter")
    with ProcessPoolExecutor(8) as pool:
        list(pool.map(replay, jobs))
