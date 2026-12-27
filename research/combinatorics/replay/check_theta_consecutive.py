"""Exact finite checks for THETA_CONSECUTIVE.md. Run from the root with sage -python."""
from math import isqrt

from sage.all import ZZ, prime_range
from check_theta_graph import COMMON, LOCAL_TESTS, cubic_graph, direct_counts, gp

D, R, LIMIT = 1724, 7, 20_000_000_000
WORDS = ("000", "011", "101", "110")


def progression_sieve():
    """Sieve indices i in R + D*i, starting each prime at its square or later."""
    length = (LIMIT-R)//D + 1
    flags = bytearray(b"\x01") * length
    for prime in prime_range(isqrt(LIMIT)+1):
        p = int(prime)
        if D % p == 0:
            continue
        lo = max(0, (p*p-R+D-1)//D)
        start = lo + ((-R*pow(D, -1, p)-lo) % p)
        if start < length:
            flags[start::p] = bytes(1+(length-1-start)//p)
    return [R+D*i for i, flag in enumerate(flags) if flag]


def readings():
    # Compute each old class once. At the moving prime compare both local tests.
    script = COMMON + LOCAL_TESTS + r"""
V=apply(vertex,[13,73]);
Z=apply(v->v[3]*u^v[4][2],V);
require(vecmin(apply(z->bits(z)[2]==0,Z)),"dyadic line");
""" + f"forstep(q={R},{LIMIT},{D}," + r"""if(isprime(q),my(v=[q,idealprimedec(K,q)]);require(#v[2]==2&&v[2][1].f==1&&v[2][2].f==2,"reflection");print(q," ",2*localbit(v,Z[1],0)+localbit(v,Z[2],0))));
"""
    qs = progression_sieve()
    stream = bytearray()
    for q, line in zip(qs, gp(script).splitlines(), strict=True):
        p, index = map(int, line.split())
        assert p == q and 0 <= index < 4
        stream.append(index)
    return qs, stream


def coefficients(qs, stream):
    data = (13, 73)
    checks = (89, 37, 17)
    assert all(ZZ(p).is_prime() and p % 4 == 1 and ZZ(p).kronecker(431) == -1
               for p in data + checks)
    assert ZZ(R).kronecker(431) == -1 and R % 4 == 3
    graph = cubic_graph(data + checks)
    assert graph[0, 1] == 0
    assert [tuple(map(int, graph[:2, j].column(0))) for j in range(2, 5)] == [
        (0, 1), (1, 0), (1, 1)]
    block = qs[10:14]
    assert block == [77587, 82759, 87931, 93103]
    mult = [13*73*r for r in checks]
    counts = direct_counts([m*q for q in block for m in mult])
    for i, q in enumerate(block, 10):
        row = [counts[m*q] for m in mult]
        assert all(c % 4 == 0 for c in row)
        word = "".join(str(c//4 % 2) for c in row)
        assert word == WORDS[stream[i]]
        print(i+1, q, row, word)
    assert stream[10:14] == bytes([3, 1, 0, 2])


def windows(qs, stream):
    t = 8
    counts = [0] * 4**t
    seen = idx = 0
    for n, word in enumerate(stream, 1):
        idx = (4*idx + word) % len(counts)
        if n < t:
            continue
        if not counts[idx]:
            seen += 1
            if seen == len(counts):
                block = [WORDS[j] for j in stream[n-t:n]]
                print("First complete prefix", n, qs[n-t], qs[n-1], *block)
                assert (n, qs[n-t], qs[n-1]) == (718553, 13778682107, 13778847611)
                assert block == "011 000 000 011 000 000 110 101".split()
        counts[idx] += 1
    assert sum(counts) == len(qs)-t+1
    stats = (len(qs), sum(counts), seen, min(counts), max(counts))
    print("Primes, windows, distinct blocks, minimum, maximum", *stats)
    assert stats == (1025289, 1025282, 65536, 3, 34)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    primes, words = readings()
    coefficients(primes, words)
    windows(primes, words)
