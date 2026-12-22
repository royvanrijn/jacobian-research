"""P5.5 and q=30253. Joint Hecke tests on one Brandt sign lattice.

Run with sage -python check_raised_brandt.py (GCC, PARI and Sage's M4RI).
For a short replay append one or more q from CASES. Requires about 4 GB
for the largest case. Only finite Hecke data are certified here.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

from sage.all import (
    ZZ,
    GF,
    QQ,
    matrix,
    identity_matrix,
    diagonal_matrix,
    prime_range,
    pari,
)
from sage.env import SAGE_LOCAL

# q: (normalised x, number of orbits, Jordan block sizes)
CASES = {
    991: ("-y^2+5*y+1", 8992, (2, 2, 2)),
    1801: ("-5*y^2+25*y-31", 16311, (4, 2)),
    2131: ("21*y^2-57*y+25", 19255, (4, 3, 2)),
    8447: ("-9*y^2+13*y+17", 75772, (9, 2)),
    30253: ("61*y^2-33*y-215", 271875, (10, 2, 1, 1, 1)),
    38921: ("3*y^2-7*y-31", 349164, (5, 4, 2)),
}


def ray(q, x):
    K = pari("nfinit(y^3-y-8)")
    u = pari("Mod(6*y-13,y^3-y-8)")
    z = pari(f"Mod({x},y^3-y-8)")
    assert ZZ(q).is_prime() and ZZ(-431).kronecker(q) == -1
    assert abs(z.norm()) == q
    r = next(t for t in K.idealprimedec(431) if t[2] == 2)
    l = next(t for t in K.idealprimedec(q) if t[3] == 2)

    def symbol(a, t):
        b = K.nfmodpr(a, t)
        return b ** ((t[0] ** t[3] - 1) // 2)

    assert symbol(z, r) == 1 and symbol(z, l) == 1 and symbol(u, l) + 1 == 0

    def res(a, t):
        return next(i for i in [1, 3, 5, 7] if K.idealval(a - i, t) >= 3)

    reads = {res(u, t): res(z, t) for t in K.idealprimedec(2)}
    assert reads == {3: 1, 1: 1, 5: 3 if q in (2131, 30253) else 7}
    return reads[5], int(z.norm() < 0)


# Coordinates store twice the coefficients on 1, i, j, ij.
O = matrix(ZZ, [[2, 0, 0, 0], [0, 2, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1]])
W = diagonal_matrix(ZZ, [1, 1, 431, 431])


def ideals():
    yield 1, O
    for p in prime_range(23, 200):
        k = GF(p)
        i = matrix(k, [[0, -1], [1, 0]])
        a = next(x for x in k if (-431 - x * x).is_square())
        b = (-431 - a * a).sqrt()
        j = matrix(k, [[a, b], [b, -a]])
        images = [identity_matrix(k, 2), i, (1 + j) / 2, i * (1 + j) / 2]
        for c in range(p + 1):
            row = matrix(k, [[1, c] if c < p else [0, 1]])
            ker = (
                matrix(k, [(row * u).list() for u in images])
                .left_kernel()
                .basis_matrix()
            )
            basis = (
                ker.change_ring(ZZ)
                .stack(p * identity_matrix(ZZ, 4))
                .hermite_form(include_zero_rows=False)
                * O
            )
            assert abs(basis.det()) == 4 * p * p
            yield p, basis


def hom(left, right):
    p, U = left
    q, V = right
    products = []
    for a, b, c, d in U.rows():
        for w, x, y, z in V.rows():
            # (a+bi+cj+dk) * conjugate(w+xi+yj+zk)
            products.append(
                [
                    a * w + b * x + 431 * (c * y + d * z),
                    -a * x + b * w + 431 * (-c * z + d * y),
                    -a * y + b * z + c * w - d * x,
                    -a * z - b * y + c * x + d * w,
                ]
            )
    basis = matrix(ZZ, products).hermite_form(include_zero_rows=False) / 2
    gram = (basis * W * basis.transpose() / (2 * p * q)).change_ring(ZZ)
    assert gram.det() == 431**2
    U = matrix(ZZ, pari(gram).qflllgram()).transpose()
    return U * gram * U.transpose(), (U * basis).change_ring(ZZ)


def lattices():
    reps = []
    for candidate in ideals():
        if all(not pari(hom(candidate, R)[0]).qfminim(2, 1)[0] for R in reps):
            reps.append(candidate)
            if len(reps) == 37:
                break
    assert len(reps) == 37
    mass = 0
    for i, I in enumerate(reps):
        for j in range(i, len(reps)):
            H, B = hom(reps[j], I)
            if i == j:
                mass += QQ(2) / ZZ(pari(H).qfminim(2)[0])
            yield " ".join(map(str, [i, j, I[0], reps[j][0], *H.list(), *B.list()]))
    assert mass == QQ(430) / 12


def joint_block(rows):
    """Certify indecomposability using traces of commuting maps on ker N."""
    k = GF(2)
    ops = {}
    for row in rows:
        ell, *masks = map(int, row.split())
        assert len(masks) == 15 and all(0 <= m < 2**15 for m in masks)
        ops[ell] = matrix(k, [[m >> j & 1 for j in range(15)] for m in masks])
    assert len(rows) == 2 and set(ops) == {3, 2}
    N, U = (ops[p] + identity_matrix(k, 15) for p in (3, 2))
    assert N * U == U * N and not N**10
    V = (U**15).right_kernel().basis_matrix().transpose()
    n = V.ncols()
    assert n == 12
    N, U = (V.solve_right(T * V) for T in (N, U))
    assert not U**2 and U.rank() == 5
    assert [(N**i).rank() for i in range(1, 11)] == [10, 8, 7, 6, 5, 4, 3, 2, 1, 0]
    W = N.right_kernel().basis_matrix().transpose()
    assert W.ncols() == 2

    def commutators(X):
        return (N * X + X * N).list() + (U * X + X * U).list()

    units = (matrix(k, n, n, {(i, j): 1}) for i in range(n) for j in range(n))
    space = matrix(k, [commutators(E) for E in units]).left_kernel()
    assert space.dimension() == 14
    for v in space.basis():
        X = matrix(k, n, n, list(v))
        assert not any(commutators(X))
        assert W.solve_right(X * W).trace() == 0
    print("Joint dimension 12, T3+1 blocks (10,2), commutant dimension 14, "
          "trace on ker(T3+1) identically zero", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(map(int, sys.argv[1:])) or list(CASES)
    rays = {q: ray(q, CASES[q][0]) for q in CASES}
    assert rays[30253] == (3, 1)
    assert rays[991] == rays[8447] == (7, 0)
    assert rays[1801] == rays[38921] == (7, 1)
    data = "\n".join(lattices()) + "\n"
    prefix = Path(SAGE_LOCAL)
    with tempfile.TemporaryDirectory() as d:
        exe = Path(d) / "brandt"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-O3",
                "-std=c++17",
                "-I" + str(prefix / "include"),
                "-L" + str(prefix / "lib"),
                "-Wl,-rpath," + str(prefix / "lib"),
                Path(__file__).with_name("raised_brandt.cpp"),
                "-lm4ri",
                "-o",
                exe,
            ],
            check=True,
        )
        for q in cases:
            _, size, blocks = CASES[q]
            line = subprocess.check_output([exe, str(q)], input=data, text=True)
            dims = [sum(min(k, b) for b in blocks) for k in range(1, max(blocks) + 2)]
            first, *rows = line.splitlines()
            assert list(map(int, first.split())) == [size, *dims], (q, line)
            if q == 30253:
                joint_block(rows)
            else:
                assert not rows
            print(
                f"q={q} orbits={size} successive nullities={dims} blocks={blocks}",
                flush=True,
            )


if __name__ == "__main__":
    main()
