#!/usr/bin/env python3
"""Exact checks for the odd square-center search, using only Python integers.

1. Rational enclosures: Theorem 15.3 (b = sqrt 3, D = 1, N odd) gives
   A_0 log W_*(N) < 15.625 when N and N^2-1 are powerful.  We check
   exp(15.625/A_0) < 5 * 2^129 = HEIGHT.  Since W_*(N) >= N s^3 >= s^6 for
   powerful N with odd kernel s, every candidate has s <= SMAX = floor(HEIGHT^(1/6)).
2. Job coverage: the jobs in the transcript written by run_odd.py cover every
   s in [3, SMAX] and every residue class of the short-vector index, and each
   job's output is complete.
3. Hits: each recorded hit is an odd powerful N = s h^2 with s | h, height
   N s^3 <= HEIGHT, and upper neighbour N + 1 = delta^2 rho D^2 E^3.
4. Lower test: each distinct center has an odd prime p with p || N - 1, proved
   prime by trial division or by a Lucas certificate with a complete
   factorization of p - 1 (recursively).
Usage: certify_odd.py [TRANSCRIPT] [WITNESSES]
"""
import json
import pathlib
import sys
from fractions import Fraction as Q
from math import isqrt

HERE = pathlib.Path(__file__).resolve().parent
HEIGHT = 5 * 2**129
SMAX = 3_878_286
AMAX = 4000


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def small_log(x):
    require(1 <= x <= 2, "log range")
    u = (x - 1) / (x + 1)
    lo = 2 * sum(u**j / j for j in range(1, 81, 2))
    return lo, lo + 2 * u**81 / (81 * (1 - u**2))


def log_iv(n):
    k = n.bit_length() - 1
    a, b = small_log(Q(n, 2**k))
    c, d = small_log(Q(2))
    return a + k * c, b + k * d


def bounds():
    scale = 10**20
    a0 = 2 - Q(19 * scale, 6 * isqrt(3 * scale**2))  # lower bound for A_0
    require(a0 > 0, "A_0 > 0")
    require(a0 * log_iv(HEIGHT)[0] > Q("15.625"), "height")
    # s^6 <= N s^3 < HEIGHT is the cap; it is also the cap used in the program.
    require(SMAX**6 <= HEIGHT < (SMAX + 1)**6, "kernel cap")
    # The sharper cutoff from W_* >= s^6.09 is recorded but not needed.
    require(a0 * Q("6.09") * log_iv(3_080_845)[0] > Q("15.625"), "kernel 6.09")
    print(f"bounds: exp(15.625/A_0) < 5*2^129 and s <= {SMAX} = floor(HEIGHT^(1/6))")


def necessary():
    """Constants for the two necessary conditions on any #366 pair n, n+1.

    At b = sqrt 3: A = A_0 = 2 - 19/(6 sqrt 3), Y = 2 - 2/sqrt 3, R = 7/sqrt 3.
    (a) Center N = n+1 cube-full: W_*(N) >= N^2.03, so
        log P(N^2-1) > (2.03 A_0 log N - 15.625) * 2/R >= 0.1725 log N - log 2282.
    (b) Center T = 2n+1 with T^2-1 = 4n(n+1) powerful: W_*(T) >= T, so
        log P(T) > (A_0 log T - 15.625)/Y >= 0.2031 log T - 18.49.
    """
    scale = 10**20
    r3 = isqrt(3 * scale**2)
    s3_lo, s3_hi = Q(r3, scale), Q(r3 + 1, scale)
    a0_lo = 2 - Q(19, 6) / s3_lo
    y_lo, y_hi = 2 - 2 / s3_lo, 2 - 2 / s3_hi
    r_lo, r_hi = 7 / s3_hi, 7 / s3_lo
    require(Q("2.03") * a0_lo * 2 / r_hi >= Q("0.1725"), "(a) exponent")
    require(log_iv(2282)[0] >= Q("31.25") / r_lo, "(a) constant")
    require(a0_lo / y_hi >= Q("0.2031"), "(b) exponent")
    require(Q("15.625") / y_lo <= Q("18.49"), "(b) constant")
    # The more aggressively rounded 0.2032 and 2281 do not follow from these constants.
    a0_hi = 2 - Q(19, 6) / s3_hi
    require(a0_hi / y_lo < Q("0.2032"), "0.2032 too large")
    require(log_iv(2281)[1] < Q("31.25") / r_hi, "2281 too small")
    print("necessary conditions: P(n+2) > (n+1)^0.1725/2282, P(2n+1) > (2n+1)^0.2031 e^-18.49")


def sqfree(n):
    """Exact squarefree test for n < 2^32 by trial division."""
    require(n < 2**32, "sqfree range")
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def coverage(transcript):
    blocks, current = {}, None
    for line in transcript.read_text().splitlines():
        if line.startswith("job "):
            current = line.split()[1]
            require(current not in blocks, "repeated job")
            blocks[current] = []
        else:
            require(current is not None, "line before first job")
            blocks[current].append(line)
    jobs = [tuple(map(int, n.split("-"))) for n in blocks]
    require(jobs, "no jobs")
    by_interval = {}
    for al, ah, slo, shi, jj, nj in jobs:
        require(al == 1 and ah >= 2274, "a range")  # 3 a^2 <= 4 s <= 4 SMAX
        by_interval.setdefault((slo, shi), set()).add((jj, nj))
    intervals = sorted(by_interval)
    require(intervals[0][0] == 3 and intervals[-1][1] == SMAX, "endpoints")
    for (l1, h1), (l2, h2) in zip(intervals, intervals[1:]):
        require(l1 <= h1 and h1 + 1 == l2, "consecutive intervals")
    for key, parts in by_interval.items():
        strides = {nj for _, nj in parts}
        require(len(strides) == 1, "one stride per interval")
        nj = strides.pop()
        require({jj for jj, _ in parts} == set(range(nj)), "every residue of j")
    hits = []
    for lines in blocks.values():
        require(lines and lines[-1].startswith("done hits "), "complete log")
        require(int(lines[-1].split()[2]) == len(lines) - 1, "hit count")
        hits.extend(lines[:-1])
    print(f"coverage: {len(jobs)} jobs, s in [3, {SMAX}], {len(hits)} hits")
    return hits


def check_hit(line):
    fields = dict(kv.split("=") for kv in line.split()[1:])
    s, delta, rho = int(fields["s"]), int(fields["delta"]), int(fields["rho"])
    D, E, N = int(fields["D"]), int(fields["E"]), int(fields["N"])
    require(line.startswith("hit "), "hit line")
    require(s >= 3 and s % 2 and sqfree(s), "kernel")
    require(delta == (1 if s % 4 == 1 else 2), "delta")
    require(rho in (1, 2), "rho")
    require(N % 2 == 1 and N % s**3 == 0, "odd, s^3 | N")
    h = isqrt(N // s)
    require(s * h * h == N and h % s == 0, "N = s h^2 with s | h")
    require(N * s**3 <= HEIGHT, "height")
    require(N + 1 == delta**2 * rho * D**2 * E**3, "upper neighbour")
    return N


def is_prime_td(p):
    require(p < 10**12, "trial division size")
    if p < 2:
        return False
    k = 2
    while k * k <= p:
        if p % k == 0:
            return False
        k += 1
    return True


def certify_prime(p, certs):
    """Trial division, or Lucas with a full factorization of p - 1 and a witness."""
    if p < 10**12:
        require(is_prime_td(p), f"composite {p}")
        return
    cert = certs[str(p)]
    z, factors = cert["z"], {int(q): e for q, e in cert["factors"].items()}
    prod = 1
    for q, e in factors.items():
        prod *= q**e
    require(prod == p - 1, f"factorization of {p}-1")
    require(pow(z, p - 1, p) == 1, f"Fermat {p}")
    for q in factors:
        certify_prime(q, certs)
        require(pow(z, (p - 1) // q, p) != 1, f"order {p}")


def lower_witness(N, wit, certs):
    p = wit[str(N)]
    M = N - 1
    require(p % 2 == 1 and M % p == 0 and M % (p * p) != 0, f"witness for {N}")
    certify_prime(p, certs)
    return p


def main():
    bounds()
    necessary()
    transcript = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "odd-transcript.txt"
    witfile = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "odd-witnesses.json"
    hits = coverage(transcript)
    centers = sorted({check_hit(h) for h in hits})
    print(f"hits: {len(hits)} records, {len(centers)} distinct centers")
    data = json.loads(witfile.read_text())
    for N in centers:
        p = lower_witness(N, data["witnesses"], data["certificates"])
        print(f"N = {N}: {p} || N - 1")
    print("All odd square-center candidates fail the lower test.")


if __name__ == "__main__":
    main()
