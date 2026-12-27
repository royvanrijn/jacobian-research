"""Check the finite reductions in ERDOS_366_NAM_BOUND.md using Python integers.

Supply repair.cpp output to check a fresh run against the retained list.
Without an argument only the retained list, small controls and witnesses run.
"""
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def primes():
    small = []
    for n in range(2, 100001):
        if all(n % d for d in range(2, isqrt(n)+1)):
            small.append(n)
    known = set(small)
    for line in (HERE / "repair_primes.txt").read_text().splitlines():
        p, a, *factors = map(int, line.split())
        require(p > 100000 and p not in known, p)
        require(prod(factors) == p-1 and set(factors) <= known, p)
        require(pow(a, p-1, p) == 1, p)
        for q in set(factors):
            require(gcd(pow(a, (p-1)//q, p)-1, p) == 1, p)
        known.add(p)
    return sorted(known), len(known)-len(small)


def trace(j, x):
    a, b = 1, x
    for _ in range(j):
        a, b = b, 2*x*b-a
    return a


def cases(roots):
    for p, x in roots:
        if x**p >= 2**228:
            continue
        yield "power", p, x, x**(2*p)-1
        t = trace(p, x)
        if t < 2**228:
            yield "odd trace", p, x, t*(t*t-1)
        if p == 3:
            yield "square", 2, x, x**4-1
            for j in (2, 4):
                if x**j < 2**228:
                    t = trace(j, x)
                    yield f"trace {j}", j, x, t*(t*t-1)
    for m in range(1, 456):
        for s in (-1, 1):
            if (m, s) not in [(1, -1), (3, 1)]:
                yield "binary", m, s, 2**m+s


def read(path):
    return sorted(tuple(map(int, line.split())) for line in path.read_text().splitlines())


def small_control(roots, ps):
    # Directly mark forbidden simple prime factors in both neighbors.
    for p in ps:
        if p < 3:
            continue
        if p >= 228:
            break
        limit = min(100000, (1 << ((228+p-1)//p)) if p > 3 else 2**76-1)
        ok = bytearray([1])*(limit+2)
        for q in ps:
            if q > limit+1:
                break
            if q != 2 and q != p:
                for n in range(q, limit+2, q):
                    if n % (q*q):
                        ok[n] = 0
        direct = [x for x in range(2, limit+1) if ok[x-1] and ok[x+1]]
        require(direct == [x for j, x in roots if j == p and x <= limit], (p, direct))


def main():
    roots = read(HERE / "repair_roots.txt")
    if len(sys.argv) > 1:
        require(read(Path(sys.argv[1])) == roots, "enumeration differs")
    require(len(roots) == len(set(roots)) == 391, "root count")
    ps, certificates = primes()
    small_control(roots, ps)
    require(2**1-1 == 1 and 2**3+1 == 3**2, "binary exceptions")
    counts = Counter()
    for kind, j, x, n in cases(roots):
        require(any(n % p == 0 and n % (p*p) != 0 for p in ps), (kind, j, x))
        counts[kind] += 1
    print(len(roots), "roots,", certificates, "Lucas certificates")
    print(dict(counts))


if __name__ == "__main__":
    main()
