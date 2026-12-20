"""F=Q(sqrt(5)), conductor norm 40289. Run sage -python check_hilbert_40289.py.

--field uses no Hilbert forms. --hecke starts from the level and curve.
All inputs are exact. Requires gp on PATH for the field calculation.
"""

import json
import subprocess
import sys
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt

from sage.all import (
    GF,
    EllipticCurve,
    PolynomialRing,
    identity_matrix,
    is_prime,
    matrix,
)


# A pair (r,s) represents r+s*w. Use 2 times the four Hamilton coordinates.
def tr(a):
    return 2 * a[0] + a[1]


def norm(a):
    return a[0] ** 2 + a[0] * a[1] - a[1] ** 2


def sq(a):
    u, v = a
    return u * u + v * v, 2 * u * v + v * v


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[0], a[1] - b[1]


def w(a):
    return a[1], a[0] + a[1]


def quats(pi):
    # Tr((u+vw)^2)=u^2+(u+v)^2+2v^2
    target = (4 * pi[0], 4 * pi[1])
    r = isqrt(tr(target))
    coords = [x for x in product(range(-r, r + 1), repeat=2) if tr(sq(x)) <= tr(target)]
    pairs = defaultdict(list)
    for c, d in product(coords, repeat=2):
        pairs[plus(sq(c), sq(d))].append((c, d))
    for s, xx in pairs.items():
        for c, d in xx:
            for a, b in pairs.get(minus(target, s), []):
                if all(
                    t % 2 == 0
                    for t in plus(plus(a, c), w(minus(c, d)))
                    + plus(plus(b, d), w(plus(c, d)))
                ):
                    yield (a, b, c, d)


class Action:
    """Definite method of Dembele--Voight, sections 4 and 8."""

    def __init__(self, p, root):
        self.p = p
        self.root = root
        assert (root**2 - root - 1) % p == 0
        self.i = next(m for m in range(p) if m * m % p == p - 1)
        self.G = [self.mat(q) for q in quats((1, 0))]
        assert len(set(self.G)) == len(self.G) == 120
        assert {self.prod(x, y) for x in self.G for y in self.G} == set(self.G)
        self.orbit = [None] * (p + 1)
        self.reps = []
        for x in range(p + 1):
            if self.orbit[x] is not None:
                continue
            for g in self.G:
                self.orbit[self.act(g, x)] = len(self.reps)
            self.reps.append(x)

    def mat(self, q):
        a, b, c, d = [(x + y * self.root) * pow(2, -1, self.p) % self.p for x, y in q]
        i = self.i
        return tuple(x % self.p for x in (a + i * b, -c - i * d, c - i * d, a - i * b))

    def prod(self, x, y):
        a, b, c, d = x
        r, s, t, u = y
        return tuple(
            i % self.p
            for i in [a * r + b * t, a * s + b * u, c * r + d * t, c * s + d * u]
        )

    def act(self, m, x):
        a, b, c, d = m
        l, h = (a, c) if x == self.p else (a * x + b, c * x + d)
        return (l * pow(h, -1, self.p)) % self.p if h % self.p else self.p

    def T(self, pi):
        # Matrices below already have the full expected count of left cosets.
        group = {self.mat(q) for q in quats(pi)}
        assert len(group) == 120 * (norm(pi) + 1)
        C = []
        while group:
            r = min(group)
            C.append(r)
            coset = {self.prod(g, r) for g in self.G}
            assert len(coset) == 120 and coset <= group
            group -= coset
        n = len(self.reps)
        out = [[0] * n for _ in range(n)]
        for j, x in enumerate(self.reps):
            for g in C:
                out[self.orbit[self.act(g, x)]][j] += 1
        return out


FIELD = r"""
{
p=40289;
f=y^6-y^5-2*y^4-9*y^3-15*y^2-14*y-4;
B=bnfinit(f,1);
w=Mod((-4*y^5+7*y^4+4*y^3+28*y^2+39*y+28)/10,f);
a=Mod((3*y^5-4*y^4-8*y^3-31*y^2-38*y-26)/10,f);
b=Mod((-y^5-2*y^4+6*y^3+27*y^2+16*y+2)/10,f);
r=Mod(y^4-2*y^3-y^2-6*y-4,f);
u=[-1,w,a,b];
G=x^3-(3+4*w)*x^2+16*x+64*(w-1);
if(!isprime(p)||!polisirreducible(f)||w^2-w-1||subst(G,x,r)||poldegree(minpoly(r))!=6,error("cubic"));
if(poldisc(G)!=256*(-830+491*w),error("discriminant"));
if(B.sign!=[2,2]||B.disc!=125*p||B.no!=1||!bnfcertify(B),error("class group"));
if(matrank(Mod(matrix(4,4,i,j,bnfisunit(B,u[j])[i]),2))!=4,error("units"));
v=idealprimedec(B,2);
if(#v!=3||!vecmin(apply(t->t.e==1&&t.f==2,v)),error("splitting"));
L=vector(64,i,[(i-1)%8,(i-1)\8]);
bits=vector(4,j,vector(3,k,select(q->idealval(B,u[j]-q[1]-q[2]*w,v[k])>=3,L)[1]));
P=select(t->t.e==2,idealprimedec(B,p));
if(#P!=1||P[1].f!=1||nfmodpr(B,w,P[1])!=3448,error("ramified prime"));
U=vector(4,j,nfmodpr(B,u[j],P[1])^((p-1)/2)!=1);
L5=idealprimedec(B,5);L7=idealprimedec(B,7);
if(vecsort(apply(t->t.f,L5))!=[1,2]||#L7!=1||L7[1].f!=6,error("trace primes"));
t5=select(t->t.f==2,L5)[1];
print([bits,U,apply(q->nfmodpr(B,q,t5)^12!=1,u),apply(q->nfmodpr(B,q,L7[1])^((7^6-1)/2)!=1,u)])
}
"""


def rows():
    g = subprocess.run(
        ["gp", "-fqs", "256M"], input=FIELD, text=True, capture_output=True, check=True
    )
    assert not g.stderr, g.stderr
    v, U, r5, r7 = json.loads(g.stdout)
    assert r5 == [0, 0, 0, 1] and r7 == [0, 1, 0, 0]
    assert [a ^ b for a, b in zip(r5, r7)] == U
    assert U == [0, 1, 0, 1]
    # The three primes may be returned in any order.
    slots = list(zip(*v))
    expected = [
        [(7, 0)] * 3,
        [(0, 1)] * 3,
        [(7, 1), (1, 7), (5, 0)],
        [(3, 4), (5, 7), (3, 6)],
    ]
    assert sorted(slots) == sorted(tuple(map(list, t)) for t in zip(*expected))

    def bits(a):
        s, t = sq(a)
        u, b = a
        x = s * u + t * b
        y = s * b + t * u + t * b
        return ((x - 1) // 2 % 2, y // 2 % 2, int(norm(a) % 8 in (3, 5)))

    def M(i):
        a, b, c = [
            sum(bits(row[j])[i] << k for k, row in enumerate(expected))
            for j in range(3)
        ]
        return c, a ^ c, b ^ c, c

    A, B, C = [M(i) for i in range(3)]
    assert (A, B, C) == ((9, 0, 4, 9), (10, 12, 4, 10), (0, 8, 8, 0))
    T = (16, 8, 8, 16)
    return A, B, T


def field():
    Ms = rows()
    basis = list(combinations_with_replacement(range(5), 2))

    def mul(i, j):
        return [
            int(bool(i >> a & 1) and bool(j >> b & 1))
            ^ int(a != b and bool(i >> b & 1) and bool(j >> a & 1))
            for a, b in basis
        ]

    relations = []
    for L, R in product(Ms, repeat=2):
        for i, j in product(range(2), repeat=2):
            relations.append(
                [
                    a ^ b
                    for a, b in zip(mul(L[2 * i], R[j]), mul(L[2 * i + 1], R[j + 2]))
                ]
            )
    assert matrix(GF(2), relations).rank() == 15
    print("K has class number 1. Three local matrices", Ms, "quadratic span 15/15")


def eigenvalue(pi):
    # Count on the given curve over O_F/(pi), independently of the field sieve.
    a, b = pi
    n = norm(pi)
    if b:
        assert is_prime(n)
        k = GF(n)
        r = -k(a) / k(b)
    else:
        assert is_prime(a)
        x = PolynomialRing(GF(a), "x").gen()
        k = GF(n, name="W", modulus=x * x - x - 1)
        r = k.gen()
    assert r * r - r - 1 == 0
    E = EllipticCurve(k, [1, -1 - r, 0, 1, r - 1])
    return n + 1 - E.cardinality()


def hecke():
    # Compare the five small matrices with Example 4.4 up to relabelling.
    small = Action(61, -7 * pow(3, -1, 61) % 61)
    published = [
        [[1, 5, 3], [2, 0, 0], [2, 0, 2]],
        [[4, 0, 3], [0, 1, 3], [2, 5, 0]],
        [[4, 5, 6], [2, 0, 3], [4, 5, 1]],
        [[4, 10, 6], [4, 2, 0], [4, 0, 6]],
        [[6, 5, 6], [2, 2, 3], [4, 5, 3]],
    ]
    for pi, tab in zip([(2, 0), (2, 1), (3, 0), (3, 1), (4, -1)], published):
        rows = small.T(pi)
        assert [[rows[i][j] for j in (0, 2, 1)] for i in (0, 2, 1)] == tab
    M = Action(40289, 3448)
    assert norm((-830, 491)) == 40289 and (-830 + 491 * M.root) % M.p == 0
    assert len(M.reps) == 672
    ps = [(2, 0), (2, 1), (3, 0), (4, -1), (7, 0)]
    ev = [eigenvalue(t) for t in ps]
    assert ev == [-1, 2, -4, 3, -5] and eigenvalue((3, 1)) == 0
    B = identity_matrix(GF(2), len(M.reps))
    D = []
    dims = []
    for pi, e in zip(ps, ev):
        A = matrix(GF(2), M.T(pi))
        assert all(A * g == g * A for g in D)
        D.append(A + int(e))
        cut = B.solve_left(B * D[-1])
        while (cut * cut).rank() != cut.rank():
            cut = cut * cut
        B = cut.left_kernel_matrix() * B
        dims.append(B.nrows())
    assert dims == [7, 7, 7, 6, 6]
    shifts = [B.solve_left(B * d) for d in D]
    assert all(x * y == 0 for x, y in product(shifts, repeat=2))
    assert (
        matrix(GF(2), [t.list() for t in shifts + [identity_matrix(GF(2), 6)]]).rank()
        == 6
    )
    # The tangent rows identify the tame shift with this sum.
    fricke = shifts[1] + shifts[4]
    assert fricke.rank() == 2 and fricke**2 == 0
    print("Fricke shift on the selected quaternionic module: rank 2")
    print(
        "Curve traces",
        ev,
        "primary dimensions",
        dims,
        "five independent shifts, all products zero",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    if sys.argv[1:] not in [[], ["--field"], ["--hecke"]]:
        raise SystemExit("use --field or --hecke or neither")
    if "--hecke" not in sys.argv:
        field()
    if "--field" not in sys.argv:
        hecke()
