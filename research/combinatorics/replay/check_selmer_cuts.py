"""Ramification cuts at 431. Python 3 and PARI/GP, no database.

Run without arguments for the finite controls. For a graph use e.g.
  --vertices 4 --edges 0-1,0-2,0-3,1-2,1-3,2-3
Coordinates are in the supplied edge order. An optional final parity
coordinate is unmarked and vanishes on the kernel.
"""
import argparse
import json
from itertools import combinations, product
from math import prod

# Reuse the arithmetic implementation of the 431 prime search.
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, gp, realize


def dot(x, y):
    return (x & y).bit_count() & 1


def kernel(rows, m):
    """Basis of the binary kernel in increasing free-column order."""
    rows = list(rows)
    pivots = []
    for i in range(m):
        k = len(pivots)
        lead = next((j for j in range(k, len(rows)) if rows[j] >> i & 1), None)
        if lead is None:
            continue
        rows[k], rows[lead] = rows[lead], rows[k]
        for j in range(len(rows)):
            if j != k and rows[j] >> i & 1:
                rows[j] ^= rows[k]
        pivots.append(i)
    return [(1 << j) | sum(((rows[k] >> j) & 1) << i for k, i in enumerate(pivots))
            for j in range(m) if j not in pivots]


def span(basis):
    words = [0]
    for b in basis:
        words += [x ^ b for x in words]
    return set(words)


def cut(edges, vertices):
    return sum(1 << i for i, (x, y) in enumerate(edges)
               if ((vertices >> x) ^ (vertices >> y)) & 1)


def alternating(checks, m):
    rows = list(checks)
    if len(rows) & 1:
        rows.append(1 << m)
        m += 1
    matrix = [0]*m
    for i in range(m):
        for j, r in enumerate(rows):
            if (r >> i) & 1:
                matrix[i] ^= rows[j ^ 1]
    assert all(not (a >> i & 1) for i, a in enumerate(matrix))
    assert all((matrix[i] >> j & 1) == (matrix[j] >> i & 1)
               for i, j in combinations(range(m), 2))
    return matrix


def encode(n, edges):
    if n < 0 or len({tuple(sorted(e)) for e in edges}) != len(edges):
        raise ValueError("use a nonnegative vertex count and distinct edges")
    if any(len(e) != 2 or e[0] == e[1] or min(e) < 0 or max(e) >= n for e in edges):
        raise ValueError("use loopless edges between vertices 0 through n-1")
    stars = [cut(edges, 1 << i) for i in range(n)]
    cycles = kernel(stars, len(edges))
    return alternating(cycles, len(edges))


def arithmetic(n, edges, limit):
    matrix = encode(n, edges)
    rows = [format(x, f"0{len(matrix)}b")[::-1] for x in matrix]
    g = realize(rows, limit) if matrix else dict(primes=[], adjacency=[], classes_in_power_basis=[])
    delta = prod(g["primes"])
    g["twist"] = delta if delta % 4 == 1 else -delta
    g["edge_primes"] = g["primes"][:len(edges)]
    g["support_basis"] = [[i for i in range(len(edges)) if (x >> i) & 1]
                          for x in kernel(matrix, len(matrix))]
    return g


def arithmetic_control(g, expected_rank):
    # Re-evaluate the diagonal test using the division root of [1,-1,1,-9,-8].
    # Each candidate bit vector is evaluated on both residue fields.
    setup = f"Q={g['primes']}; Z0={g['classes_in_power_basis']}; D={g['twist']};\n"
    check = r"""
E=ellinit([1,-1,1,-9,-8]); A=elltwist(E,D);
require(E.disc==-431&&ellglobalred(E)[1]==431,"base curve");
require(polisirreducible(elldivpol(A,2)),"rational two-torsion");
require(ellglobalred(A)[1]==431*D^2,"conductor");
alpha=(3*y^2+7*y)/8;
require(subst(elldivpol(E,2),x,Mod(alpha,K.pol))==0,"division field");
delta=3*alpha^2-3*alpha/2-17/2;
n=#Q; Z=vector(n,i,sum(j=1,3,Z0[i][j]*y^(j-1)));
sq(z,P)=nfmodpr(K,z,P)^((P.p^P.f-1)/2)==1;
{
  my(P=vector(n,i,idealprimedec(K,Q[i])), masks=List());
  for(i=1,n,
    require(#P[i]==2&&P[i][1].f==1&&P[i][2].f==2,"transvection");
    require(sq(delta,P[i][1]),"fixed-root derivative");
    require(bits(Z[i])==[0,0,0]&&nfeltnorm(K,Z[i])==Q[i]^4,"strict column"));
  for(mask=0,2^n-1,
    my(z=prod(i=1,n,if(bittest(mask,i-1),Mod(Z[i],K.pol),1)),ok=1);
    z=lift(z);
    for(i=1,n,
      my(t=bittest(mask,i-1),q=Q[i]);
      if(!sq(z/q^(2*t),P[i][1])||!sq(z/q^t,P[i][2]),ok=0;break));
    if(ok,listput(masks,mask)));
  print(Vec(masks))
}
r=ellrank(A);print([r[1],r[2],r[3]]);
"""
    raw = gp(COMMON + setup + check, "512M").splitlines()
    masks, ranks = map(json.loads, raw)
    assert ranks == expected_rank and len(masks) == 1 << (ranks[1]+ranks[2])
    return set(masks)


def five_vertices():
    edges = list(combinations(range(5), 2))
    g = arithmetic(5, edges, 25000)
    assert g["primes"] == [73, 239, 641, 683, 2017, 3163, 3511, 8807, 10531, 22679]
    assert g["twist"] == -359879347169017745078927247342203
    supports = arithmetic_control(g, [0, 0, 4])
    assert supports == {cut(edges, x) for x in range(16)}
    # Test the support conditions directly on the computed ramification code.
    relations = span(kernel(supports, 10))
    assert len(relations) == 64 and min(x.bit_count() for x in relations if x) == 3
    # In a basis with at most two uses per coordinate, adjoining the basis
    # sum would give seven nonzero words of total weight at most twenty.
    assert 7*3 > 2*10
    for missing, (u, v) in enumerate(edges):
        face_space = {x for x in relations if not (x >> missing & 1)}
        equator = sorted(set(range(5)) - {u, v})
        faces = [sum(1 << i for i, (a, b) in enumerate(edges) if {a, b} <= {p, j, k})
                 for p in (u, v) for j, k in combinations(equator, 2)]
        assert len(face_space) == 32 and span(faces[:-1]) == face_space
        assert all(sum(x >> i & 1 for x in faces) == 2*(i != missing) for i in range(10))
    unions = [x | y for x, y in product(supports, repeat=2)]
    # Independently enumerate named four-colourings for each subset of the edges.
    proper = [sum(1 << i for i, (x, y) in enumerate(edges) if cols[x] != cols[y])
              for cols in product(range(4), repeat=5)]
    full = (1 << len(edges))-1
    for selected in range(full+1):
        ways = sum(x & selected == selected for x in unions)
        assert 4*ways == sum(x & selected == selected for x in proper)
        assert (ways == 0) == (selected == full)
        if selected.bit_count() == 9:
            assert ways == 6
    u, v = (cut(edges, x) for x in (0b11010, 0b11100))
    assert u in supports and v in supports and u | v == full ^ (1 << 9)
    print("K5:", g["twist"], "supports:", len(supports), "subsets:", full+1)
    print("cover except 22679:", [[q for i, q in enumerate(g["primes"]) if x >> i & 1]
                                 for x in (u, v)])


def controls():
    checked = 0
    for n in range(6):
        all_edges = list(combinations(range(n), 2))
        for sub in range(1 << len(all_edges)):
            edges = [e for i, e in enumerate(all_edges) if sub >> i & 1]
            matrix = encode(n, edges)
            assert span(kernel(matrix, len(matrix))) == {cut(edges, x) for x in range(1 << n)}
            checked += 1
    print("cut kernels checked:", checked)
    for n, result in [(3, [0, 0, 2]), (4, [1, 1, 2])]:
        edges = list(combinations(range(n), 2))
        g = arithmetic(n, edges, 12000)
        supports = arithmetic_control(g, result)
        assert supports == {cut(edges, x) for x in range(1 << n)}
        assert len(edges)+1 == len(g["primes"])
        print("K", n, "twist", g["twist"], "Selmer dimension", n-1, "extra", g["primes"][-1])
    five_vertices()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vertices", type=int)
    parser.add_argument("--edges", default="")
    parser.add_argument("--limit", type=int, default=1000000)
    args = parser.parse_args()
    if args.vertices is None:
        if args.edges:
            parser.error("--edges requires --vertices")
        controls()
    else:
        edges = [tuple(map(int, e.split("-"))) for e in args.edges.split(",") if e]
        print(json.dumps(arithmetic(args.vertices, edges, args.limit)))
