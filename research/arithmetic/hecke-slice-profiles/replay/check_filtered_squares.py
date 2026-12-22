#!/usr/bin/env python3
"""Read filtered-square witnesses in cubic fields, then test on Manin symbols.

Python 3.10+ and PARI/GP. No stored Hecke matrices.
"""
import argparse
from collections import Counter
from functools import reduce
from itertools import permutations, product
import json
from operator import xor
import subprocess

from check_59471_symbols import (Manin, add, divide, echelon, flat, mul, primary,
                                 rank, restrict, shift)
from check_minimal_cubic_twelve import CASES, fields, filtered, homogeneous


def frobenius(bound):
    # The unramified quadratic extension of K is its ordinary class field.
    # This avoids taking residues of a possibly non-unit half-ideal generator.
    gp = r"""
readrows(p,f,n)={
  my(K=bnfinit(f,1),b=K.fu[1]);
  if(!bnfcertify(K)||K.cyc!=[2],error("class group"));
  b=b*nfeltnorm(K,-b);
  forprime(l=3,n,if(l==p,next);
    my(Q=idealprimedec(K,l),d=vecmax(vector(#Q,j,Q[j].f)),J);
    if(d==1,print([p,l,d,0,0]);next);
    J=select(j->j.f==d,Q)[1];
    print([p,l,d,bnfisprincipal(K,J,0)[1]%2,1-issquare(nfmodpr(K,b,J))]));
}
"""
    gp += "".join(f"readrows({p},{f},{bound})\n" for p, (f, _) in CASES.items())
    run = subprocess.run(["gp", "-fqs", "256M"], input=gp, text=True,
                         capture_output=True, check=True)
    if run.stderr:
        raise ValueError(run.stderr)
    rows = {p: {} for p in CASES}
    for line in run.stdout.splitlines():
        p, l, d, b, c = json.loads(line)
        u = int(d == 3 and l % 4 == 3)
        if d != 2:
            assert b == 0 and c == u
        rows[p][l] = (d, u, b, c)
    return rows


def witnesses(rows):
    first = {4799: 7, 5591: 19, 6967: 3, 7351: 11, 10079: 11, 36791: 37}
    common = None
    for p, data in rows.items():
        wanted = {l for l, (_, _, b, c) in data.items() if b and c == CASES[p][1]}
        assert min(wanted) == first[p]
        print("PASS first witness", p, min(wanted))
        if p in (4799, 5591, 6967):
            common = wanted if common is None else common & wanted
    assert min(common) == 4877
    print("PASS first shared witness at 4799, 5591, 6967", min(common))


# Same triangular relations as check_deep_symbols, at the two levels 7 mod 12.
class WithTriangles(Manin):
    """Allow a fixed triangle. The relation then kills its edge in characteristic two."""

    def __init__(self, N):
        assert N in (6967, 7351)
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
        assert self.free[-1] < N and len(self.free) == (N - 1) // 6
        val = {a: 1 << i for i, a in enumerate(self.free)}
        for i in reversed(tree[1:]):
            b = parent[i]
            val[b] = reduce(xor, (val[e[a]] for a in faces[i] if e[a] != b), 0)
        self.sym = [val[a] for a in e]
        assert all(
            self.sym[i] == self.sym[S[i]] == self.sym[R[i]] ^ self.sym[R[R[i]]]
            for i in range(N + 1)
        )


def symbols(p, data, shared):
    M = WithTriangles(p) if p % 12 == 7 else Manin(p)
    B = [1 << i for i in range(len(M.free))]
    D = {}
    inert = min(l for l, row in data.items() if row[0] == 3)
    primes = [l for l in data if l <= 37 or (shared and l == 4877)]
    for l in dict.fromkeys([inert, 2] + primes):
        a = restrict(M.hecke(l), B)
        if l == 2 or data[l][0] == 3:
            a = shift(a)
        cut = primary(a)
        B = mul(B, cut)
        D = {j: restrict(b, cut) for j, b in D.items()}
        D[l] = restrict(a, cut)

    assert len(B) == 24
    u = shift(restrict(M.fricke(), B))
    t = D.pop(2)
    v = next(a for l, a in D.items() if data[l][2:] == (1, 0))
    j = next(l for l in D if data[l][2:] == (0, 1))
    x = add(D[j], u) if data[j][1] else D[j]
    s = CASES[p][1]
    T = add(t, add(x, u)) if s else t
    one = [1 << i for i in range(len(B))]
    xx, vv = mul(x, x), mul(v, v)
    key = mul(T, vv)
    basis = [one, u, v, x, T, mul(u, x), xx, vv, mul(T, v),
             mul(u, xx), mul(v, vv), key]
    assert rank([flat(a) for a in basis]) == 12
    gens = basis[1:5]
    assert all(mul(a, b) == mul(b, a) for a, b in product(gens, repeat=2))
    for start, end in [(0, 1), (1, 5), (5, 9), (9, 12)]:
        piv = echelon([flat(a) for a in basis[end:]])[0]
        for a, b in product(gens, basis[start:end]):
            assert not divide(piv, flat(mul(a, b)))[0]
    rad2 = echelon([flat(a) for a in basis[5:]])[0]
    zero = [0] * len(B)
    for l, a in D.items():
        _, i, b, c = data[l]
        linear = reduce(add, [g for g, j in zip((u, v, x), (i, b, c)) if j], zero)
        rem = divide(rad2, flat(add(a, linear)))[0]
        assert not rem
        for e in (0, 1):
            y = add(a, t) if e else a
            want = add(vv if b ^ e else zero, xx if c ^ (e*s) else zero)
            assert mul(y, y) == (add(want, key) if e else want)
    assert rank(key) == 4
    print("PASS symbols", p, "good primes", len(D), "dimension", len(B),
          "correction rank", rank(key))


def count():
    # Coordinates are signs on three square roots of square norm.
    W = [v for v in product(range(2), repeat=3) if sum(v) % 2 == 0]
    shifts = list(product(W, repeat=2))
    sizes = Counter()
    for g in permutations(range(3)):
        moved = [i for i in range(3) if g[i] != i]
        for v, w in shifts:
            for sign in (0, 1):
                u = sign if len(moved) == 3 else 0
                b = sum(v[i] for i in moved) % 2
                c = u ^ (sum(w[i] for i in moved) % 2)
                sizes[u, b, c] += 1
    assert sizes == {(0, 0, 0): 88, (1, 0, 1): 32, (0, 1, 0): 24,
                     (0, 0, 1): 24, (0, 1, 1): 24}
    for s in (0, 1):
        # For each transposition i denotes the fixed coordinate.
        event = {(i, v, w) for i in range(3) for v, w in shifts
                 if v[i] == 1 and w[i] == s}
        assert len(event) == 12
        for a, b in shifts[1:]:
            assert any(a[i] or b[i] for i, v, w in event)
    print("PASS tangent counts over 192 elements", dict(sizes))


def higher():
    # Match the fifth through ninth layers against the P1 matrices.
    for p, h, vprime in [(3407, 5, 17), (83591, 9, 7)]:
        M = Manin(p)
        d3 = shift(M.hecke(3))
        B = primary(d3)
        assert len(B) == 4*h+12
        v = restrict(M.hecke(vprime), B)
        t = shift(restrict(M.hecke(2), B))
        one = [1 << i for i in range(len(B))]
        powers = [one]
        for _ in range(h+1):
            powers.append(mul(v, powers[-1]))
        assert not any(powers[-1])
        pairs = [a for j in range(1, h+1)
                 for a in (powers[j], mul(t, powers[j-1]))]
        assert rank(list(map(flat, pairs))) == 2*h
        z = add(v, t)
        for j in range(1, (h-1)//2):
            y = mul(z, powers[j])
            target = mul(t, powers[2*j+2])
            surplus = add(mul(y, y), target)
            above = echelon(list(map(flat, pairs[2*(2*j+3):])))[0]
            assert not divide(above, flat(surplus))[0]
        if h == 9:
            # Test the two inert primes with identical cotangent rows.
            gp = "print([polisirreducible(Mod(1,3)*(x^3-x^2-4*x+224)),"
            gp += "polisirreducible(Mod(1,31)*(x^3-x^2-4*x+224))])\n"
            run = subprocess.run(["gp", "-fq"], input=gp, text=True,
                                 capture_output=True, check=True)
            assert not run.stderr and json.loads(run.stdout) == [1, 1]
            a = restrict(d3, B)
            b = shift(restrict(M.hecke(31), B))
            u = shift(restrict(M.fricke(), B))
            x = restrict(M.hecke(37), B)
            xx = mul(x, x)
            top = [mul(u, xx)] + pairs[4:]
            quad = [mul(u, x), xx] + pairs[2:4] + top
            assert rank(list(map(flat, quad))) == 19
            for op in (a, b):
                assert not divide(echelon(list(map(flat, quad)))[0],
                                  flat(add(add(op, u), x)))[0]
                assert not divide(echelon(list(map(flat, pairs[6:])))[0],
                                  flat(add(mul(op, op), xx)))[0]
            assert not any(reduce(mul, [b]*4))
            assert reduce(mul, [a]*4) == powers[8] != [0]*len(B)
            print("PASS 83591 (T31+1)^4 = 0, (T3+1)^4 = T7^8, rank", rank(powers[8]))
        print("PASS", p, "detected layers", list(range(5, h+1, 2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shared", action="store_true",
                        help="also form T_4877 at the three initial levels")
    args = parser.parse_args()
    fields()
    homogeneous()
    filtered()
    count()
    rows = frobenius(4877)
    witnesses(rows)
    for p in CASES:
        symbols(p, rows[p], args.shared and p in (4799, 5591, 6967))
    higher()
