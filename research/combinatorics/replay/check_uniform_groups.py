"""Replay the eight words of the six-position example in FIVE_FACTOR_CODES.md."""
from ast import literal_eval
from itertools import combinations, product
from math import isqrt, prod
import subprocess

from check_four_factor_groups import counts

P, H = 37, 101
W = (43, 67, 199)
AUX = (107, 991)
# In lexicographic message order: r, s and three ordered column pairs.
ROWS = (
    (383, 1867, 7, 71, 127, 311, 167, 1051),
    (743, 7, 47, 31, 83, 71, 103, 131),
    (499, 7, 83, 31, 71, 167, 47, 79),
    (727, 7, 47, 71, 79, 83, 31, 127),
    (1283, 127, 271, 47, 7, 31, 83, 103),
    (211, 127, 31, 7, 47, 71, 103, 367),
    (47, 167, 31, 7, 79, 127, 211, 71),
    (83, 7, 31, 47, 71, 131, 271, 167),
)


def descent(expected):
    commands = ["E=ellinit([1,-1,1,-9,-8]);"]
    for n in expected:
        commands.append(f"print(ellrank(elltwist(E,{-n}),0))")
    gp = subprocess.run(["gp", "-fq"], input="\n".join(commands) + "\n",
                        capture_output=True, text=True, check=True)
    assert not gp.stderr, gp.stderr
    for (n, b), line in zip(expected.items(), gp.stdout.splitlines(), strict=True):
        assert literal_eval(line) == [0, 0, 2 * (1 - b), []], (n, b, line)


def check():
    edges, twists = {}, {}
    words = []

    def edge(p, q, b):
        n = p*q * (3 if p % 4 == q % 4 else 1)
        assert edges.setdefault(n, b) == b

    for p, q in combinations((P, H) + W, 2):
        edge(p, q, 0)
    for t in AUX:
        edge(P, t, 1)
    helpers = [P*a*b*t for t in AUX for a, b in combinations(W, 2)]
    for msg, row in zip(product(range(2), repeat=3), ROWS, strict=True):
        pool = (P, H) + W + AUX + row
        assert len(set(pool)) == len(pool)
        for t in pool:
            assert t % 4 == (1 if t in (P, H) else 3) and pow(t, 215, 431) == 430
            assert t > 3 and all(t % j for j in range(2, isqrt(t)+1))
        r, s, *pairs = row
        edge(P, r, 0)
        edge(P, s, 1)
        edge(H, r, 0)
        edge(H, s, 0)
        for w, b in zip(W, msg):
            edge(w, r, b)
        data = [P*w*r*s for w in W]
        word = list(msg)
        for i in range(3):
            x, y, z = msg[i:] + msg[:i]
            u, v = pairs[2*i:2*i+2]
            edge(H, u, x)
            edge(H, v, 1 ^ x)
            edge(r, u, z)
            edge(r, v, z ^ y)
            data.append(prod((H, r, u, v)))
            word.append(z ^ (x*y))
        assert len(set(data + helpers)) == 12
        for n, b in zip(data + helpers, word + [0]*6):
            assert twists.setdefault(n, b) == b
        words.append(sum(b << i for i, b in enumerate(word)))
    assert min((a ^ b).bit_count() for a, b in combinations(words, 2)) == 2
    span = {0}
    for v in words:
        span |= {w ^ v for w in span}
    assert words[0] == 0 and len(span) == 64
    coeff = counts(edges.keys() | twists.keys())
    for n, b in edges.items():
        assert coeff[n] % 4 == 2*b, (n, coeff[n], b)
    for n, b in twists.items():
        assert coeff[n] % (16 >> b) == 8 >> b, (n, coeff[n], b)
    descent(twists)
    print(f"8 words, distance 2, full span, {len(edges)} edges, "
          f"{len(twists)} distinct twists through {max(twists)}: counts and GP agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
