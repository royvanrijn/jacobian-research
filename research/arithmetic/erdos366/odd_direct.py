#!/usr/bin/env python3
"""Direct enumeration of odd powerful N with N s^3 <= X whose upper neighbour passes
the powerful test, for comparison with odd_centers.cpp at the same height.

N = r^2 s^3 with s squarefree; the upper test asks that (N+1)/2 be powerful when
N = 1 mod 4 and that N+1 be powerful when N = 3 mod 4.  Prints one line per center
as "s N" and a final count.  Usage: odd_direct.py X [SMIN]
"""
import sys
from math import isqrt


def icbrt(n):
    r = round(n ** (1 / 3)) if n else 0
    while r**3 > n:
        r -= 1
    while (r + 1) ** 3 <= n:
        r += 1
    return r


def powerful_upto(limit):
    out = set()
    for b in range(1, icbrt(limit) + 1):
        b3 = b**3
        for a in range(1, isqrt(limit // b3) + 1):
            out.add(a * a * b3)
    return out


def squarefree(s):
    return all(s % (p * p) for p in range(2, isqrt(s) + 1))


def main():
    X = int(sys.argv[1])
    smin = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    pw = powerful_upto(X + 1)
    found = []
    s = smin | 1
    while s**6 <= X:
        if squarefree(s):
            s3 = s**3
            top = X // s3
            for r in range(1, isqrt(top // s3) + 1, 2):  # N odd needs r odd
                N = r * r * s3
                if N <= 1 or N > top:
                    continue
                up = (N + 1) // 2 if N % 4 == 1 else N + 1
                if up in pw:
                    found.append((s, N))
        s += 2
    for s, N in sorted(found):
        print(s, N)
    print("count", len(found))


if __name__ == "__main__":
    main()
