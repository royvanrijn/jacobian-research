"""Use the historic projective Nagao scanner on both signs of X1020."""

import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from math import gcd, isqrt, log
from pathlib import Path

import numpy as np
from cypari2 import Pari

from verify import MODEL, records

HEIGHTS = {32: 32, 256: 128, 1024: 256, 8192: 2048, 32768: 8192}


def table(p):
    t = np.arange(p, dtype=np.int64)

    def values(key):
        cs = [int(c) % p for c in MODEL[key]]
        v = np.zeros(p, dtype=np.int64)
        for c in reversed(cs):
            v = (v * t + c) % p
        return np.append(v, cs[-1])

    aa, bb = values("A"), values("B")
    chi = np.full(p, -1, dtype=np.int64)
    chi[t * t % p] = 1
    chi[0] = 0
    cubes = t * t % p * t % p
    rows = []
    for a, b in zip(aa, bb):
        if (4 * a * a * a + 27 * b * b) % p:
            ap = -int(chi[(cubes + a * t + b) % p].sum())
            rows.append(f"1 {ap} {round((2 - ap) / (p + 1 - ap) * log(p) * 10**12)}\n")
        else:
            rows.append("0 0 0\n")
    return p, rows


def scan(task):
    sign, h, i, k = task
    output = subprocess.check_output(
        ["./scan", f"table{sign}", str(h), str(h), str(HEIGHTS[h]), str(i), str(k)], text=True
    )
    stats = output.splitlines()[-1].split()
    if stats[0] != "S" or stats[4] != stats[5]:
        raise ArithmeticError(stats)

    def parse(line):
        _, a, b, s, _, count, _ = line.split()
        return (int(s.replace(".", "")), int(count), int(b), int(a) * sign)

    return int(stats[4]), [parse(s) for s in output.splitlines() if s.startswith("C ")]


def screen():
    primes = [p for p in range(5, 4094) if all(p % d for d in range(2, isqrt(p) + 1))]
    with ProcessPoolExecutor(8) as workers:
        tables = list(workers.map(table, primes))
        for sign in (-1, 1):
            with open(f"table{sign}", "w") as out:
                out.write("RATIONAL_NAGAO_LOCAL_TABLE_V1\nF X1020 8 12\n")
                # The old scanner requires a nonempty second band. Ignore its output.
                for label, band in [("D", tables), ("H", tables[:1])]:
                    out.write(f"B {label} {len(band)}\n")
                    for p, rows in band:
                        out.write(f"P {p}\n")
                        out.writelines(rows if sign == 1 else rows[:1] + rows[1:p][::-1] + rows[p:])
                out.write("END\n")
        for h, keep in HEIGHTS.items():
            k = 4 if h >= 1024 else 1
            shards = list(workers.map(scan, [(s, h, i, k) for s in (-1, 1) for i in range(k)]))
            rows = sorted(
                (r for _, block in shards for r in block), key=lambda r: (-r[0], -r[1], r[2], r[3])
            )[:keep]
            population = sum(count for count, _ in shards)
            if len(rows) != keep or any(gcd(r[2], r[3]) != 1 for r in rows):
                raise ArithmeticError("shortlist")
            print(h, population, rows[:2], flush=True)
            Path(f"panel{h}.json").write_text(json.dumps({"count": population, "top": rows}) + "\n")


def fibre(a, b):
    return tuple(
        sum(int(v) * a**i * b ** (len(MODEL[key]) - 1 - i) for i, v in enumerate(MODEL[key]))
        for key in ("A", "B")
    )


pari = Pari()
band = pari(
    "(a,b,l,h)->{my(e=ellinit([a,b]),s=0.,t);forprime(p=l,h,if(e.disc%p,t=ellap(e,p);s+=(2-t)*log(p)/(p+1-t)));round(s*10^12)}"
)


def score(row):
    a, b, lo, hi = row
    return int(band(*fibre(a, b), lo, hi))


def extend(rows, lo, hi):
    jobs = sorted(rows)
    with ProcessPoolExecutor(8) as pool:
        return dict(zip(jobs, pool.map(score, [(a, b, lo, hi) for a, b in jobs], chunksize=4)))


def rank(rows, extra):
    return sorted(
        ([s + extra[a, b], a, b, s] for (a, b), s in rows.items()),
        key=lambda r: (-r[0], r[2], r[1]),
    )


def select():
    panels = {
        h: {(a, b): s for s, _, b, a in json.loads(Path(f"panel{h}.json").read_text())["top"]}
        for h in HEIGHTS
    }
    survivors = {key: s for panel in panels.values() for key, s in panel.items()}
    extra = extend(survivors, 4099, 65536)
    finalists = {}
    for h, k in [(256, 32), (8192, 64), (32, 32), (1024, 32), (32768, 256)]:
        ranked = rank(panels[h], extra)
        finalists.update({(a, b): s for s, a, b, _ in ranked[:k]})
        Path(f"extpanel{h}.json").write_text(json.dumps(ranked) + "\n")
    ranked = rank(finalists, extend(finalists, 65537, 1048576))
    Path("last.json").write_text(json.dumps(ranked) + "\n")
    observed = {(a, b): [survivors[a, b], u, s] for s, a, b, u in ranked}
    if observed != {tuple(d["r"]): d["scores"] for d in records()}:
        raise ArithmeticError("shortlist or score mismatch")
    print(len(survivors), "distinct survivors,", len(ranked), "distinct finalists", flush=True)


if __name__ == "__main__":
    screen()
    select()
