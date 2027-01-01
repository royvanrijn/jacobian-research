"""Score-only selection and independent point and local arithmetic jobs for X1020."""

import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from fractions import Fraction as F
from math import prod
from pathlib import Path

from roots import check_sign
from score import fibre
from verify import HERE, certificate, records, specialize

CONTROLS = [(-5531, 7019), (-62, 219)]


def plan():
    unknown = {
        tuple(row["r"])
        for row in json.loads((HERE / "promotion.json").read_text())
        if row["sign"] is None
    }
    seeds = {tuple(row["r"]): row for row in records()}
    if len(unknown) != 39:
        raise ArithmeticError("initial cohort changed")
    ordered = sorted(unknown, key=lambda key: (-seeds[key]["scores"][-1], key))
    return [seeds[k] for k in ordered[:16] + CONTROLS]


def initial(seed):
    a, b = seed["r"]
    if seed["omit"]:
        raise ArithmeticError("incomplete generic basis")
    return specialize(a, b) + [(F(x), F(y)) for x, y in seed["extra"]]


def exact(E, P):
    if any(y * y != x**3 + E[3] * x + E[4] for x, y in P):
        raise ArithmeticError("off curve")
    odd, primes = certificate(E[3], E[4], P)
    return [odd, primes]


def replay(row, E, base, extra):
    """Reconstruct each gain using its stored chart and rational argument."""
    from search import Filter, admit, linear_combination_python, make_chart

    filt = Filter(*E[3:])
    for point in base:
        if not filt.add(point):
            raise ArithmeticError("seed")
    for run in row["rounds"]:
        basis = filt.basis.copy()
        for i, rep, hits in run:
            if len(rep) != len(basis) or not 0 <= i < 128 or not hits:
                raise ArithmeticError("chart")
            if any(not (0 <= d <= 98304 and abs(n) <= 98304) for n, d in hits):
                raise ArithmeticError("height")
            chart = make_chart(E, linear_combination_python(E, basis, rep))
            if admit(chart, hits, filt) != hits:
                raise ArithmeticError("gain")
    if filt.basis != base + extra:
        raise ArithmeticError("hit mismatch")


def check(jobs, hits):
    rows = json.loads((HERE / "followup.json").read_text())
    signs = {(-25, 11): 1, (221, 224): -1, (183, 172): 1, **dict.fromkeys(CONTROLS, -1)}
    total = improved = passed = 0
    for seed, row in zip(jobs, rows, strict=True):
        if row["r"] != seed["r"] or row["score"] != seed["scores"][-1]:
            raise ArithmeticError("order")
        a, b = row["r"]
        E = (0, 0, 0, *fibre(a, b))
        base = initial(seed)
        extra = [(F(x), F(y)) for x, y in row["new"]]
        if (
            len(base) != row["before"]
            or len(base + extra) != row["after"]
            or row["pivots"] != exact(E, base + extra)
        ):
            raise ArithmeticError("point set")
        runs = row["rounds"]
        if (
            not 1 <= len(runs) <= 4
            or runs[-1]
            or not all(runs[:-1])
            or sum(len(h) for run in runs for _, _, h in run) != len(extra)
        ):
            raise ArithmeticError("rounds")
        if hits:
            replay(row, E, base, extra)
        if row["sign"] != signs.get((a, b)):
            raise ArithmeticError("sign roster")
        if row["sign"] is not None:
            check_sign(row)
        total += len(extra)
        improved += bool(extra)
        passed += len(runs)
        print(f"{a}/{b}  {len(base)} -> {len(base + extra)}  rounds={len(runs)}")
    if (total, improved, passed) != (33, 7, 31) or max(row["after"] for row in rows) != 25:
        raise ArithmeticError("batch counts")
    print(f"{total} additional points across {improved} fibres, {passed * 128} charts")


def points(seed):
    from search import Filter, representatives, search

    a, b = seed["r"]
    E = (0, 0, 0, *fibre(a, b))
    filt = Filter(*E[3:])
    for point in initial(seed):
        if not filt.add(point):
            raise ArithmeticError("seed")
    record = {"r": [a, b], "before": len(filt.basis), "rounds": []}
    for j in range(4):
        P = filt.basis.copy()
        added = []
        for i, c in enumerate(representatives(E, P, "score_only" + str(j))):
            hits = search(E, P, filt, c, 98304)
            if hits:
                added.append([i, list(c), hits])
        record["rounds"].append(added)
        record["after"] = len(filt.basis)
        record["pivots"] = exact(E, filt.basis)
        record["new"] = [[str(x), str(y)] for x, y in filt.basis[record["before"] :]]
        Path(f"points/{a}_{b}.json").write_text(json.dumps(record) + "\n")
        print(a, b, j + 1, len(P), len(filt.basis), flush=True)
        if not added or len(filt.basis) >= 32:
            break
    return record


def local(seed):
    a, b = seed["r"]
    support = json.loads((HERE / "icarm.json").read_text())["additional_support"].get(
        f"{a}/{b}", []
    )
    for previous in json.loads((HERE / "promotion.json").read_text()):
        if previous["r"] == [a, b] and previous["sign"] is not None:
            return {"r": [a, b], "sign": previous["sign"], "bad": previous["bad"]}
    A, B = fibre(a, b)
    cmd = (
        f"addprimes({list(map(int, support))});e=ellminimalmodel(ellinit([{A},{B}]));"
        'F=factor(abs(e.disc));for(i=1,matsize(F)[1],p=F[i,1];print(p," ",F[i,2]," ",ellrootno(e,p)));quit\n'
    )
    result = {"r": [a, b], "sign": None}
    try:
        job = subprocess.run(
            ["gp", "-fq", "-s", "128M", "--default", "nbthreads=1"],
            input=cmd,
            text=True,
            timeout=90,
            check=True,
            capture_output=True,
        )
        if not job.stdout.strip():
            raise ArithmeticError(job.stderr)
        bad = [
            [p, int(k), int(s)] for p, k, s in (line.split() for line in job.stdout.splitlines())
        ]
        result.update(sign=-prod(s for p, k, s in bad), bad=bad)
    except subprocess.TimeoutExpired:
        pass
    print(a, b, result["sign"], flush=True)
    return result


if __name__ == "__main__":
    jobs = plan()
    if sys.argv[1:] in ([], ["--hits"]):
        check(jobs, "--hits" in sys.argv)
    elif sys.argv[1:] == ["--local"]:
        with ThreadPoolExecutor(5) as pool:
            result = list(pool.map(local, jobs))
        Path("local.json").write_text(json.dumps(result, indent=2) + "\n")
    elif sys.argv[1:] == ["--search"]:
        Path("points").mkdir(exist_ok=True)
        with ProcessPoolExecutor(10) as pool:
            result = list(pool.map(points, jobs))
        Path("point_runs.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        raise SystemExit("use --hits, --local, --search or no arguments")
