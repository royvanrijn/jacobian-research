#!/usr/bin/env python3
"""Verify the two top-layer witnesses at 345991 without a Hecke table.

Run with Python 3.12, PARI/GP 2.15.4 and g++ (C++17 with OpenMP).
The search used sparse Hecke actions on line labels. Only the two
input masks are needed here. All four outputs are recomputed.
"""
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

from check_arithmetic_lower_bound import (
    check_level, det, gram, matrix, mm, neighbours, require, vectors,
)
from check_residue_patterns import fields

HERE = Path(__file__).resolve().parent
P, Q, T = 31, 11161, 4045
N, BOUND = P*Q, (P+1)*(Q+1)//6
TRIPLES = [(1, 2, 0), (5, -6, 0), (5, 10, -4)]


def eigenform():
    """Check the extra Frobenius data, then compute a_1,...,a_bound."""
    gp = r"""
{
F=x^3-x^2+46*x-208; B=bnfinit(x^2-x+86498,1);
if(!bnfcertify(B)||B.cyc!=[312]||nfinit(F).index!=2,error("fields"));
if(kronecker(-345991,3)!=-1,error("inert"));
E=vector(2);for(i=1,2,
  l=[11,37][i]; D=idealprimedec(B,l);
  if(#D!=2||#polrootsmod(F,l)!=0,error("prime"));
  E[i]=vecsort(vector(2,j,bnfisprincipal(B,D[j],0)[1]%24)));
if(E!=[[11,13],[1,23]],error("classes with PARI generators"));
forprime(l=3,59530,if(345991%l && !#polrootsmod(F,l),print(l)))
}
"""
    run = subprocess.run(["gp", "-fq", "-s", "128M"], input=gp, text=True,
                         check=True, capture_output=True)
    require(not run.stderr, run.stderr)
    ones = {2, P, Q} | set(map(int, run.stdout.splitlines()))
    a = [0, 1]
    for n in range(2, BOUND+1):
        l = next((i for i in range(2, isqrt(n)+1) if n % i == 0), n)
        k = n//l
        if k == 1:
            a.append(int(l in ones))
        else:
            c = a[l]*a[k]
            if (2*N) % l and k % l == 0:
                c ^= a[k//l]
            a.append(c)
    require(sum(a) == 9304, "residual eigenform")
    return a


def check_lattices():
    """Check the theta hypotheses separately for every line, with row (-4,1)."""
    lattices = []
    for h, u, v in TRIPLES:
        A = [(4*h,0,0,0), (0,4*h,0,0), (u,v,2,0), (-v,u,0,2)]
        check_level(gram(A, 1, P, h), P)
        coeff = [tuple(y-4*x for x, y in zip(*matrix(row, T, P))) for row in A]
        for X in range(Q+1):
            w = [(b if X == Q else a+b*X) % Q for a, b in coeff]
            pivot = next(i for i, x in enumerate(w) if x)
            inv = pow(w[pivot], -1, Q)
            K = [tuple((Q if i == j else -w[i]*inv % Q) if j == pivot else int(i == j)
                       for j in range(4)) for i in range(4)]
            require(det(K) == Q and all(sum(x*y for x, y in zip(row, w)) % Q == 0
                                       for row in K), "line kernel")
            check_level(gram(mm(K, A), 1, P, h), N)
        lattices.append((h, A))
    return lattices


def images(lattices):
    """Apply the three sparse substitutions. One bit per input, both in parallel."""
    size = len(lattices)*(Q+1)
    masks = (HERE / "masks_345991.txt").read_text().split()
    a, b = [int(x, 16) for x in masks]
    require(0 < a < 1 << size and 0 < b < 1 << size, "mask size")
    # Low bit first. Within each lattice use slopes 0,...,Q-1, infinity.
    src = [(a >> i & 1) + 2*(b >> i & 1) for i in range(size)]
    maps = {s: [neighbours(lattices, i, 1, P, Q, T, s)
                for i in range(len(lattices))] for s in (3, 11, 37)}
    inv = [0] + [pow(x, -1, Q) for x in range(1, Q)]

    def hecke(s, x, shift=False):
        y = x.copy() if shift else [0]*size
        for i, group in enumerate(maps[s]):
            for j, ((a, b), (c, d)), _ in group:
                for X in range(Q+1):
                    f = (b if X == Q else a+b*X) % Q
                    g = (d if X == Q else c+d*X) % Q
                    slope = g*inv[f] % Q if f else Q
                    y[j*(Q+1)+slope] ^= x[i*(Q+1)+X]
        return y

    # Start with (T_11 - 12) Theta / 2. Work in positive degrees.
    x = hecke(11, src)
    for _ in range(3):
        x = hecke(11, x, shift=True)
    fifth = x
    for _ in range(5):
        fifth = hecke(11, fifth)
    v = hecke(3, [a ^ b for a, b in zip(hecke(37, x), fifth)])
    for _ in range(8):
        x = hecke(11, x, shift=True)
    return [a + 4*b for a, b in zip(x, v)]


def prefix(lattices, weights, bound):
    """Direct cross-check of the C++ counting loops with the shared enumerator."""
    out = [0]*(bound+1)
    for i, (h, A) in enumerate(lattices):
        for (a, b, c, d), num in vectors(A, 1, P, 16*h*bound):
            f = (c-T*d-4*(a+T*b)) % Q
            g = (a-T*b+4*P*(c+T*d)) % Q
            if g:
                slopes = [-f*pow(g, -1, Q) % Q]
            else:
                slopes = [Q] if f else range(Q+1)
            for X in slopes:
                out[num//(16*h)] ^= weights[i*(Q+1)+X]
    return out


def verify():
    require(N == 345991 and BOUND == 59530 and (T*T+1) % Q == 0, "parameters")
    fields()
    a = eigenform()
    lattices = check_lattices()
    w = images(lattices)
    print("PASS 33486 lattices and T3,T11,T37 partitions")
    data = []
    for i, triple in enumerate(TRIPLES):
        data.extend(triple)
        data.extend(w[i*(Q+1):(i+1)*(Q+1)])
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"count"
        subprocess.run(["g++", "-std=c++17", "-O3", "-fopenmp",
                        HERE/"theta_345991.cpp", "-o", exe], check=True)
        run = subprocess.run([exe], input=" ".join(map(str, data)), text=True,
                             stdout=subprocess.PIPE, check=True)
    out = [0] + [int(c, 16) for c in run.stdout.strip()]
    require(out[:257] == prefix(lattices, w, 256), "theta prefix")
    # Bits 0,1 are the first operator on forms 1,2; bits 2,3 the second.
    require(out == [9*x for x in a], "the four Sturm comparisons")
    print(f"PASS (f,0) and (0,f) through coefficient {BOUND}, {sum(a)} ones in f")


if __name__ == "__main__":
    verify()
