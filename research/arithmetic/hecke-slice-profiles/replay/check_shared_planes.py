#!/usr/bin/env python3
"""Replay the shared plane and check finite models of the translation tests.

Use Python 3 and PARI/GP 2.15.4. No table of ranks or higher pairings is used.
"""
import json
from itertools import product

from check_selmer_line import COMMON, gp, realize


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def graph_and_descents():
    rows = ["0000", "0000", "0001", "0010"]
    graph = realize(rows, 857)
    check(graph["primes"] == [73, 239, 641, 857], "graph vertices")
    for n in (2, 4):
        matrix = [sum(x << i for i, x in enumerate(row[:n]))
                  for row in graph["adjacency"][:n]]
        kernel = [x for x in range(1 << n) if all(dot(x, y) == 0 for y in matrix)]
        check(kernel == [0, 1, 2, 3], "marked kernel")
    # Positive control from the four-cycle, on a different plane.
    script = COMMON + r"""
E=ellinit([1,-1,1,-9,-8]);
require(ellglobalred(E)[1]==431 && E.disc==-431, "base");
setrand(1);
desc(d)={
  my(A=elltwist(E,d),N=ellglobalred(A)[1],r=ellrank(A));
  require(polisirreducible(elldivpol(A,2)), "rational two-torsion");
  require(N==431*d^2, "conductor");
  print([d,N,r[2]+r[3],r[3]])
};
desc(-73*239);
desc(-73*239*641*857);
desc(79*743);
"""
    data = [json.loads(row) for row in gp(script, "512M").splitlines()]
    check([row[2:] for row in data] == [[2, 0], [2, 0], [2, 2]], "first pairings")
    for row in data:
        print("d, conductor, dim Sel_2, rank of first form", *row)


def dot(a, b):
    return (a & b).bit_count() % 2


def check_code():
    # Extended Hamming code, realized as the affine functions on the binary cube.
    L = [sum((dot(x, a) ^ c) << x for x in range(8))
         for a, c in product(range(8), range(2))]
    check(len(set(L)) == 16 and all(not dot(x, y) for x in L for y in L),
          "self-duality")
    # W represented as tuples mod 4 with parity in L, modulo 2L.
    # Work in one coordinate of V and take the other for the dual input.
    for x, y, mask in product(L, L, range(256)):
        a = [(x >> i) & 1 for i in range(8)]
        b = [(y >> i) & 1 for i in range(8)]
        ga = [(-v) % 4 if mask >> i & 1 else v for i, v in enumerate(a)]
        pairing = sum((u - v)*w for u, v, w in zip(ga, a, b)) % 4
        check(pairing == 2*dot(mask & x, y), "inertia on a quotient")
    # Fourier tests on four planes indexed by the square.
    bits = range(16)
    missed = [x for x in bits if all(not dot(x, t) for t in (15, 10, 12))]
    check(missed == [0, 15] and dot(15, 8), "missing fourth character")
    # Two differences on a permutation module norm to the constant vector.
    def diff(x, i):
        return x ^ sum(((x >> j) & 1) << (j ^ i) for j in range(4))
    for x in bits:
        check(diff(diff(x, 1), 2) == 15*dot(x, 15), "double norm")
    print("65536 code tests and all 16 square characters checked")


if __name__ == "__main__":
    graph_and_descents()
    check_code()
