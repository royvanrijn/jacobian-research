#!/usr/bin/env python3
"""Run the odd-center lattice search over the full range in parallel jobs.

Jobs cover squarefree odd s in [3, SMAX] in consecutive intervals; small s are
split further by the residue of the short-vector index j.  Each job writes its
own log in LOGDIR (git-ignored scratch by default); an existing complete log is
reused.  The deterministic transcript (every job name followed by its output,
in job order) goes to TRANSCRIPT.
Usage: run_odd.py WORKERS [LOGDIR [TRANSCRIPT]]
"""
import concurrent.futures as cf
import hashlib
import pathlib
import subprocess
import sys
import time

if not __debug__:
    raise RuntimeError("assertions are required")

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SMAX = 3_878_286   # floor(HEIGHT^(1/6)): N >= s^3 and N s^3 < HEIGHT give s^6 < HEIGHT
AMAX = 4000         # 3 a^2 <= 4 s gives a <= 2274


def jobs():
    """(al, ah, slo, shi, jj, nj) covering every s and every residue class of j."""
    out = []

    def part(slo, shi, n=1):
        for i in range(n):
            out.append((1, AMAX, slo, shi, i, n))

    part(3, 4, 64)
    part(5, 16, 32)
    part(17, 100, 32)
    part(101, 1000, 32)
    edges = [1001, 10_001, 100_001, 1_000_001, 3_080_845, SMAX + 1]
    widths = [1000, 5000, 20_000, 60_000, 60_000]
    for lo, hi, w in zip(edges, edges[1:], widths):
        s = lo
        while s < hi:
            part(s, min(s + w, hi) - 1)
            s += w
    return out


def main():
    workers = int(sys.argv[1])
    logs = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / ".scratch/erdos366/odd-logs"
    transcript = pathlib.Path(sys.argv[3]) if len(sys.argv) > 3 else HERE / "odd-transcript.txt"
    logs.mkdir(parents=True, exist_ok=True)
    source = (HERE / "odd_centers.cpp").read_bytes()
    print("SHA-256 odd_centers.cpp", hashlib.sha256(source).hexdigest(), flush=True)
    print(subprocess.run(["g++", "--version"], capture_output=True, text=True).stdout.splitlines()[0],
          flush=True)
    exe = logs / "odd_centers"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-Wall",
                    str(HERE / "odd_centers.cpp"), "-o", str(exe)], check=True)
    todo = jobs()
    print(len(todo), "jobs", flush=True)
    start = time.monotonic()

    def do(job):
        name = "-".join(map(str, job))
        log = logs / f"{name}.txt"
        if log.is_file():
            text, took = log.read_text(), 0.0
        else:
            t0 = time.monotonic()
            text = subprocess.run([str(exe), *map(str, job)], check=True,
                                  capture_output=True, text=True).stdout
            took = time.monotonic() - t0
        lines = text.splitlines()
        assert lines and lines[-1].startswith("done hits ")
        assert int(lines[-1].split()[2]) == len(lines) - 1
        if took:
            log.write_text(text)
            (logs / f"{name}.time").write_text(f"{took:.2f}\n")
        return name, lines, took

    results, cpu = {}, 0.0
    with cf.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(do, j): j for j in todo}
        for i, fut in enumerate(cf.as_completed(futures), 1):
            name, lines, took = fut.result()
            cpu += took
            results[futures[fut]] = (name, lines)
            print(i, futures[fut], len(lines) - 1, round(took, 1), round(cpu, 1),
                  round(time.monotonic() - start, 1), flush=True)
    out, hits = [], 0
    for job in todo:
        name, lines = results[job]
        out.append(f"job {name}")
        out.extend(lines)
        hits += len(lines) - 1
    transcript.write_text("".join(line + "\n" for line in out))
    print("success", len(todo), "jobs", hits, "hits", round(cpu, 1), "cpu s",
          round(time.monotonic() - start, 1), "wall s")


if __name__ == "__main__":
    main()
