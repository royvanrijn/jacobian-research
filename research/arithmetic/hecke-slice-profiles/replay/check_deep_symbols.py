"""Sage 10.9. Direct operator tests at two deep raises and two prime levels."""

import subprocess
from functools import reduce
from operator import xor

from check_431_raises_symbols import fast_primary
from check_7223_symbols import Composite
from check_59471_symbols import (
    Manin,
    divide,
    echelon,
    flat,
    mul,
    primary,
    rank,
    restrict,
    shift,
)
from check_squarefree_431 import basis, profile


def prime_fields():
    gp = r"""
{
for(i=1,2,
 P=[x^3-x^2-14*x-40,x^3-x-40][i];N=[10567,10799][i];K=bnfinit(P,1);
 if(!isprime(N)||K.disc!=-N||!bnfcertify(K)||K.no!=1,error("field"));
 u=K.fu[1];if(nfeltnorm(K,u)==1,u=-u);
 r=polrootspadic(P,2,70);
 if(vecsort(vector(3,j,lift(subst(lift(u),x,r[j]))%8))!=[1,1,7],error("pattern"));
 print(select(l->idealprimedec(K,l)[1].f==3,[3,5,7,11,13]))
)
}
"""
    job = subprocess.run(
        ["gp", "-fq"], input=gp, text=True, capture_output=True, check=True
    )
    assert not job.stderr and job.stdout.splitlines() == ["[11]", "[3, 7, 11, 13]"]


class WithTriangles(Manin):
    """Allow a fixed triangle. The relation then kills its edge in characteristic two."""

    def __init__(self, N):
        assert N == 10567
        self.N = N
        self.inv = [0] + [pow(i, -1, N) for i in range(1, N)]
        S = [self.idx(1, -s) for s in range(N)] + [0]
        R = [self.idx(1, -s - 1) for s in range(N)] + [0]
        assert all(S[S[i]] == R[R[R[i]]] == i and i != S[i] for i in range(N + 1))
        assert sum(i == r for i, r in enumerate(R)) == 2
        e = [min(i, S[i]) for i in range(N + 1)]
        v = [min(i, R[i], R[R[i]]) for i in range(N + 1)]
        faces = {i: (i, R[i], R[R[i]]) for i in set(v)}
        tree = [0]
        parent = {0: None}
        for i in tree:
            for a in faces[i]:
                j = v[S[a]]
                if j not in parent:
                    tree.append(j)
                    parent[j] = e[a]
        assert len(tree) == len(faces)
        self.free = sorted(set(e) - set(parent.values()))
        assert self.free[-1] < N and len(self.free) == 1761
        val = {a: 1 << i for i, a in enumerate(self.free)}
        for i in reversed(tree[1:]):
            b = parent[i]
            val[b] = reduce(xor, (val[e[a]] for a in faces[i] if e[a] != b), 0)
        self.sym = [val[a] for a in e]
        assert all(
            self.sym[i] == self.sym[S[i]] == self.sym[R[i]] ^ self.sym[R[R[i]]]
            for i in range(N + 1)
        )


def prime(N, inert):
    M = WithTriangles(N) if N == 10567 else Manin(N)
    rows = [1 << i for i in range(len(M.free))]
    d = {}
    for l in dict.fromkeys([min(inert), 3, 5, 7, 2, 11, 13]):
        a = restrict(M.hecke(l), rows)
        if l == 2 or l in inert:
            a = shift(a)
        cut = primary(a)
        rows = mul(rows, cut)
        d = {j: restrict(b, cut) for j, b in d.items()}
        d[l] = restrict(a, cut)
    u = shift(restrict(M.fricke(), rows))
    hilbert = profile([u, *d.values()], len(rows))
    t2 = mul(d[2], d[2])
    r = len(rows) // 4
    assert (r, rank(u), rank(t2)) == {10567: (6, 10, 0), 10799: (7, 12, 4)}[N]
    assert not any(mul(u, t2))
    print(N, hilbert, "r", r, "square rank", rank(t2), "u times trace zero", flush=True)


def partial(M, p, q):
    # W_p with integral matrix [[p*a,b],[p*q,p]] of determinant p.
    a = pow(p, -1, q)
    b = (p * a - 1) // q

    def path(x, y):
        return M.path(p * a * x + b * y, p * (q * x + y))

    return [path(x, y) ^ path(z, w) for x, y, z, w in M.paths]


def raised(p, q, inert):
    M = Composite(p, q)
    T = shift(M.hecke(3))
    rows = fast_primary(T)
    d = {3: restrict(T, rows)}
    dims = [len(M.free), len(rows)]
    for l in dict.fromkeys((5, 7, 2, 11, 13, q)):
        a = restrict(M.hecke(l), rows)
        if l in inert or l in (2, q):
            a = shift(a)
        cut = primary(a)
        rows = mul(rows, cut)
        d = {j: restrict(b, cut) for j, b in d.items()}
        dims.append(len(rows))
        d[l] = restrict(a, cut)
    ops = list(d.values())
    hilbert = profile(ops, len(rows))
    # Work in the saturated matrix algebra, without assuming its presentation.
    A = [[1 << i for i in range(len(rows))]]
    while True:
        B = basis(A + [mul(a, b) for a in A for b in ops])
        if len(B) == len(A):
            break
        A = B
    u = shift(restrict(partial(M, p, q), rows))
    assert not any(mul(u, u))
    assert not divide(echelon([flat(a) for a in A])[0], flat(u))[0]
    ideal = echelon([flat(mul(w, a)) for w in (u, d[q]) for a in A])[0]
    length = len(A) - len(ideal)
    power = d[3]
    for j in range(1, len(A) + 1):
        if not divide(ideal, flat(power))[0]:
            break
        power = mul(d[3], power)
    cube = basis(mul(mul(a, b), c) for a in ops for b in ops for c in ops)
    while True:
        bigger = basis(cube + [mul(a, b) for a in cube for b in ops])
        if len(bigger) == len(cube):
            break
        cube = bigger
    assert len(cube) == sum(hilbert[3:]) and len(basis(cube + [mul(d[3], d[3])])) > len(
        cube
    )
    print(p * q, dims, hilbert, length, j, flush=True)
    assert (len(A), length, j) == {97079: (28, 6, 5), 17677: (36, 8, 7)}[p * q]


if __name__ == "__main__":
    prime_fields()
    prime(10567, {11})
    prime(10799, {3, 7, 11, 13})
    raised(1607, 11, {3})
    raised(503, 193, {3, 7, 11, 13})
