"""Marked six-dimensional subspaces, minors and six-colourings at 431.

Run from the root with Python 3 and PARI/GP. No input database.
The arithmetic example uses 37 primes. The 13-vertex pair is checked
combinatorially, without constructing its common twist.
"""
from collections import Counter
from itertools import combinations
from math import prod
import json

# Reuse the arithmetic implementation of the 431 prime search.
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, gp
from check_selmer_cuts import cut, kernel, span
from check_cycle_covers import columns, rank

# The first 21 edges are in K7 order with vertex 4 split into 4 and 7.
Q = [79, 557, 3323, 2017, 3469, 1201, 4649, 3491, 2999, 1097, 3623,
     331, 5309, 683, 1429, 1759, 2027, 3541, 3163, 941, 421, 121067,
     5113, 239, 727, 5119, 3203, 3797, 2389, 73, 1327, 4159, 4211,
     293, 3511, 2143, 3659]

LOCAL = r"""
u=13-6*y; a=(3*y^2+7*y)/8; delta=3*a^2-3*a/2-17/2;
E=ellinit([1,-1,1,-9,-8]); n=#Q;
require(E.disc==-431&&subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division field");
P=vector(n,i,idealprimedec(K,Q[i]));
res(z,p)={
  my(t=nfmodpr(K,z,p));
  require(t!=0,"nonunit");
  return(t^((p.p^p.f-1)/2)!=1)
};
makecol(i)={
  my(q=Q[i],p=P[i],b=lift(nfbasistoalg(K,bnfisprincipal(K,p[1])[2])),z);
  require(isprime(q)&&kronecker(-431,q)==-1&&#p==2&&p[1].f==1&&p[2].f==2,"prime");
  require(!res(u,p[2])&&!res(delta,p[1]),"local characters");
  z=if(nfeltnorm(K,b)<0,-q*b,q*b);
  if(bits(z)!=[0,0,0],z*=u);
  require(bits(z)==[0,0,0]&&nfeltnorm(K,z)==q^4,"strict class");
  require(idealval(K,z,p[1])==2&&idealval(K,z,p[2])==1,"valuations");
  return(z)
};
Z=vector(n,i,makecol(i));
{
  my(R=matrix(n,n,i,j,
    my(t=if(i==j,Q[i],1),x=res(Z[j]/t,P[i][2]));
    require(x==res(Z[j]/t^2,P[i][1]),"two local readings"); x));
  require(R==R~&&trace(R)==0,"alternating");
  print(vector(n,i,Vec(R[i,])))
}
D=-prod(i=1,n,Q[i]); require(D%4==1,"sign");
A=elltwist(E,D); require(polisirreducible(elldivpol(A,2)),"two-torsion");
print(#ell2cover(A))
"""


def product_rank(rows):
    return rank([x & y for i, x in enumerate(rows) for y in rows[:i+1]])


def signed(rows, m):
    """Group edge sets by the surviving classes, retaining signed multiplicity."""
    words = sorted(span(rows))
    masks = [sum(1 << j for j, x in enumerate(words) if not (x >> i & 1))
             for i in range(m)]
    weights = Counter({(1 << (1 << len(rows))) - 1: 1})
    for mask in masks:
        new = weights.copy()
        for w, v in weights.items():
            new[w & mask] -= v
        weights = new
    return sum(v*6**(w.bit_count().bit_length()-1) for w, v in weights.items())


def arithmetic():
    assert len(set(Q)) == 37
    raw, dim = gp(COMMON + f"Q={Q};\n" + LOCAL, "4G").splitlines()
    rows = [sum(v << j for j, v in enumerate(row)) for row in json.loads(raw)]
    basis = kernel(rows, len(Q))
    assert len(basis) == int(dim) == 7
    edges = [tuple(7 if i == 4 and j >= 2 else i for i, j in ((u, v), (v, u)))
             for u, v in combinations(range(7), 2)] + [(4, 7)]
    assert edges[Q.index(2017)] == (0, 4)
    projected = [x & ((1 << 22)-1) for x in basis]
    assert span(projected) == {cut(edges, x) for x in range(128)}
    print("431 twist", -prod(Q), "dimension", dim)
    for drop, expected, p6 in [(None, 21, 5760), (2017, 20, 6480)]:
        positions = [i for i in range(22) if Q[i] != drop]
        short = [sum(((x >> i) & 1) << j for j, i in enumerate(positions)) for x in projected]
        m = len(positions)
        assert rank(short) == 7
        scores = {}
        for j in range(m):
            # All rank-six flats occur this way, as distinct edge forms are independent in pairs.
            space = [x for x in span(short) if not (x >> j & 1)]
            assert len(space) == 64
            pivot = next(x for x in short if x >> j & 1)
            sub = [x ^ (pivot if x >> j & 1 else 0) for x in short if x != pivot]
            assert span(sub) == set(space)
            score = product_rank(sub)
            assert score == len(set(columns(sub, m)) - {0})
            scores[Q[positions[j]]] = score
        assert max(scores.values()) == scores[121067] == expected
        assert 6*signed(short, m) == p6
        print("drop", drop, "square ranks", sorted(Counter(scores.values()).items()), "P(6)", p6)


def ring():
    h = set()
    for i in range(4):
        h.update([(3+i, 3+(i+1) % 4), (7+i, 3+i), (7+i, 3+(i-1) % 4),
                  (11, 3+i), (11, 7+i)])
    for i, neighbors in enumerate(((4, 5, 9, 10), (3, 5, 6, 7), (3, 4, 6, 8))):
        h.update((i, j) for j in neighbors)
    return {tuple(sorted(e)) for e in h}


def contract(g, images):
    return Counter(tuple(sorted((images[i], images[j]))) for i, j in g
                   if images[i] != images[j])


def connected(adj, s):
    reached = s & -s
    while True:
        if reached == s:
            return True
        front = sum(1 << i for i, a in enumerate(adj) if a & reached and (s >> i & 1))
        if (front & ~reached) == 0:
            return False
        reached |= front


def parts(adj, k, stable):
    """Visit each unordered partition once by taking the least remaining vertex."""
    full = (1 << len(adj))-1
    hood = [0]
    for x in adj:
        hood.extend([v | x for v in hood])
    allowed = [False]*(full+1)
    for s in range(1, full+1):
        allowed[s] = not (hood[s] & s) if stable else connected(adj, s)
    def visit(rest, left, blocks, score):
        if left == 1:
            if allowed[rest]:
                yield blocks+[rest], score+sum(bool(hood[rest] & b) for b in blocks)
            return
        bit = rest & -rest
        s = rest ^ bit
        while True:
            x = bit | s
            if (rest ^ x).bit_count() >= left-1 and allowed[x]:
                yield from visit(rest ^ x, left-1, blocks+[x],
                                 score+sum(bool(hood[x] & b) for b in blocks))
            if not s:
                break
            s = (s-1) & (rest ^ bit)
    yield from visit(full, k, [], 0)


def pair():
    h = ring()
    a, b = h | {(0, 1)}, h | {(0, 2)}
    assert len(h) == 32
    assert contract(a, [0, 0, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11]) == \
        contract(b, [0, 1, 0, 4, 5, 6, 3, 8, 9, 10, 7, 11])
    for g, hits, near, sizes in [(a, 198, 5288, (788, 819, 364)), (b, 0, 5243, (786, 823, 362))]:
        adj = [sum(1 << (j if i == v else i) for i, j in g if v in (i, j)) for v in range(12)]
        conn = next(r for r in range(1, 12) if any(
            not connected(adj, 4095 ^ sum(1 << i for i in t)) for t in combinations(range(12), r)))
        assert conn == 4
        stats = Counter(v for _, v in parts(adj, 6, False))
        assert stats[15] == hits and stats[14] == near
        assert not any(parts(adj, 4, True))
        splits = [sum((1 << (b.bit_count()-1))-1 for b in bs) for bs, _ in parts(adj, 5, True)]
        assert (len(splits), sum(splits)) == (160, 1547)
        defects = Counter(15-v for _, v in parts(adj, 6, True))
        assert defects == Counter(dict(enumerate(sizes)))
        assert sum(d*v for d, v in defects.items()) == sum(splits)
        print("before joining K1, added edge", g-h, "connected", sorted(stats.items()),
              "stable defects", sorted(defects.items()))


if __name__ == "__main__":
    pair()
    arithmetic()
