#!/usr/bin/env python3
"""Certify the index-two example at 14351 by class groups and theta series.

Run from the root with PARI/GP 2.15.4 and Python 3.12. The stored Hecke
tables suggested the two operators. Neither those tables nor modular
symbols enter the verification. See the paper for the length argument.
"""
import json
from math import gcd, isqrt
import subprocess

from check_arithmetic_lower_bound import (
    apply, check_level, check_lines, check_prefix, gram, operator, require, series,
)


def fields():
    gp = r"""
{
cases=[[7223,x^3-x^2-2*x-32],[13823,x^3-x^2+22*x+16],[14351,x^3-x^2-20*x-92]];
for(i=1,#cases,
N=cases[i][1];P=cases[i][2];K=bnfinit(P,1);B=bnfinit(x^2-x+(1+N)/4,1);
if(!issquarefree(N)||N%8!=7||!polisirreducible(P)||K.disc!=-N||B.disc!=-N||!bnfcertify(B)||!bnfcertify(K),error("certify"));
r=polrootspadic(P,2,70);u=lift(-norm(K.fu[1])*K.fu[1]);
if(#r!=3||vecmin(vector(3,j,padicprec(subst(u,x,r[j]),2)))<3,error("dyadic"));
if(N==14351,print([vector(3,j,#polrootsmod(P,[3,7,11][j])),vector(2,j,bnfisprincipal(B,idealprimedec(B,[3,11][j])[1],0)[1]%16)]));
pp=factor(N)[,1]~;
ss=vector(2,j,my(pr=select(v->v.e==2,idealprimedec(K,pp[j]))[1]);nfmodpr(K,u,pr)^((pp[j]-1)/2)!=1);
rows=vector(2,a,concat([pp[a]%4==3,ss[a]],vector(2,b,kronecker(if(a==b,-N/pp[a],pp[b]),pp[a])==-1)));
m=2^valuation(B.cyc[1],2);
print([N,K.no,K.index,B.cyc,m,bnfisprincipal(B,idealprimedec(B,2)[1],0)[1]%m,pp,vecsort(vector(3,j,lift(subst(u,x,r[j]))%8)),rows]))
}
"""
    run = subprocess.run(["gp", "-fq", "-s", "128M"], input=gp, text=True,
                         check=True, capture_output=True)
    require(not run.stderr, run.stderr)
    results = [json.loads(line) for line in run.stdout.splitlines()]
    expected = [
        [7223, 1, 2, [84], 4, 2, [31, 233], [5, 5, 7], [[1, 1, 1, 0], [0, 1, 0, 0]]],
        [13823, 2, 2, [132], 4, 2, [23, 601], [3, 3, 7], [[1, 0, 1, 0], [0, 1, 0, 0]]],
        [[0, 1, 0], [13, 6]],  # roots at 3,7,11 and class exponents at 3,11
        [14351, 1, 4, [144], 16, 6, [113, 127], [5, 5, 7], [[0, 1, 0, 0], [1, 1, 0, 1]]],
    ]
    require(results == expected, "field inputs, using PARI's choice of class generators")
    for N, h, _, _, m, c, _, units, _ in (results[0], results[1], results[3]):
        print(f"PASS {N}: cubic h={h}, P=C{m}, ord(c)={m//gcd(m,c)}, residues {units}")


# Each (h,a,b) gives the four triangular rows in the paper. These are
# simply integral lattices. No classification of quaternion ideals is used.
LATTICES = [
    (1, 2, 0),
    (5, 6, 4),
    (5, 6, -4),
    (13, 22, -16),
    (13, -18, 0),
    (13, -10, -4),
    (13, 10, -4),
    (17, -10, 32),
    (17, -10, -32),
    (17, 2, 24),
    (17, -6, 0),
]

# One bit for each line in P^1(F_113), in lattice order, slopes 0,...,112,
# infinity. The two masks select the cusp forms giving (f,0) and (0,f).
MASKS = [
    (
        "186ac259b1858902b44c5ec288466b868f8c5173a7566900a87a68ea4291b8e60f9ef39df982"
        "b178bc817b076087cdf2dae9f4e44d23f30a9ea69ced3aedf5002c280f761f68050c9fc2eb57"
        "63b5472a96a47f80ab4bbffaf3e1327a26434fe97b45796765b9ab3abfcd2c6951fae84b289d"
        "03a710f872995dd8902ad1f57dfe8a14196d8de1de8000000000000016cbf1156c7f456"
    ),
    (
        "2f8c757d0daa0d2877088ae24ba9787645ce38e39042d8870eaf88b5fcd77d7bdad65d39e7a6"
        "ff62841bc02785e3e8ba2e79fd48c4bdb9837c72ef4ce71ad4537b423b089fb1fb6ca6c45c03"
        "bc318638623e4e270d90a4ae9f96ce3f3124cbae0316fdf818f15c6ad1b44c6ce7f295b40a2f"
        "6a789eaf8062aa28ee1420fad28e04363da4cc75ae400000000000001028afbf409b8f0"
    ),
]


def eigenform(bound):
    """Residual traces at primes and weight-two recursions."""
    values = [0, 1]
    for n in range(2, bound + 1):
        p = next((i for i in range(2, isqrt(n) + 1) if n % i == 0), n)
        k = n // p
        if k == 1:
            values.append(int((2 * 14351) % p == 0 or all(
                (((x - 1)*x - 20)*x - 92) % p for x in range(p))))
        else:
            c = values[p] * values[k]
            if (2 * 14351) % p and k % p == 0:
                c ^= values[k // p]
            values.append(c)
    return sum(c << n for n, c in enumerate(values))


def theta():
    p, q = 127, 113
    bound = (p+1)*(q+1)//6
    require(p*q == 14351 and bound == 2432, "level and Sturm bound")
    t = next(i for i in range(q) if (i*i+1) % q == 0)
    lattices, rows = [], []
    for h, a, b in LATTICES:
        A = [(4*h,0,0,0), (0,4*h,0,0), (a,b,2,0), (-b,a,0,2)]
        check_level(gram(A, 1, p, h), p)
        check_lines(A, 1, p, q, t, h)
        rows.extend(series(A, 1, p, q, t, h, bound))
        lattices.append((h, A))
    T = {s: operator(lattices, 1, p, q, t, s) for s in (3, 7, 11)}
    for s, M in T.items():
        check_prefix(M, rows, s, bound)
    target = eigenform(bound)
    require(target.bit_count() == 691 and target & 2, "residual eigenform")

    def y(x):
        return x ^ apply(T[3], x)

    for i, mask in enumerate(MASKS):
        x = int(mask, 16)
        require(0 < x < 1 << len(rows), "mask size")
        # (T_3 - 4) Theta/2 in positive degrees. Rows already count one sign.
        x = apply(T[3], x)
        u = y(y(y(x)))
        v = apply(T[7], apply(T[11], u) ^ apply(T[3], apply(T[3], u)))
        for _ in range(16):
            u = y(u)
        pair = (apply(rows, u), apply(rows, v))
        require(pair == ((target, 0), (0, target))[i], f"witness {i+1}")
    print(f"PASS {len(rows)} lattices and T3,T7,T11 partitions, "
          f"(f,0) and (0,f) through coefficient {bound}")


if __name__ == "__main__":
    fields()
    theta()
