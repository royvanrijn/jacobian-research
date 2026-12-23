"""Five ordered even subgraphs covering each edge twice. Python 3 and PARI/GP.

Default: replay the graph counts, tests of liftability and the marked prime
matrices, including ellrank on all eight triangle twists and on Petersen.
--deep: also run ellrank on the 64 K4 twists (sequential, up to 3G stack).
No BSD data, precomputed elliptic curves or graph library.
"""
import argparse
from collections import Counter
from itertools import combinations
from math import prod

from check_selmer_cuts import alternating, cut, kernel, span
# Reuse the arithmetic implementation of the 431 prime search.
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, gp, realize

TRI = list(combinations(range(3), 2))
TET = list(combinations(range(4), 2))
PETERSEN = ([(i, (i+1) % 5) for i in range(5)] + [(i, i+5) for i in range(5)]
            + [(5+i, 5+(i+2) % 5) for i in range(5)])
CUBE = [(i, i ^ (1 << j)) for i in range(8) for j in range(3) if not (i >> j & 1)]


def flower(n):
    return ([(v, t*n+v) for v in range(n) for t in (1, 2, 3)]
            + [(s+i, s+(i+1) % k) for s, k in ((n, n), (2*n, 2*n)) for i in range(k)])


def cycles(n, edges):
    return kernel([cut(edges, 1 << i) for i in range(n)], len(edges))


def direct(words, mask):
    # The first four entries use each edge once or twice.
    total = 0
    for x in words:
        for y in words:
            for z in words:
                if x & y & z:
                    continue
                twice = (x & y) | (x & z) | (y & z)
                missing = mask ^ (x | y | z)
                total += sum((w & twice) == 0 and (w & missing) == missing for w in words)
    return total


def rank(rows):
    pivots = {}
    for w in rows:
        while w:
            i = w.bit_length()
            if i not in pivots:
                pivots[i] = w
                break
            w ^= pivots[i]
    return len(pivots)


def columns(rows, m):
    return [sum(((x >> i) & 1) << j for j, x in enumerate(rows)) for i in range(m)]


def positive(rows, m):
    """Solve simultaneously for b and d, fixing a,c."""
    vs = columns(rows, m)
    words = span(rows)
    total = 0
    for a in words:
        for c in words:
            lhs = [(0 if a >> i & 1 else v) ^ ((v << len(rows)) if c >> i & 1 else 0)
                   for i, v in enumerate(vs)]
            r = rank(lhs)
            if r == rank([(w << 1) | (1 ^ (a >> i & 1)) for i, w in enumerate(lhs)]):
                total += 1 << (2*len(rows)-r)
    return total


def ranks(rows, m):
    for j in range(1 << m):
        yield rank([sum(((x & y & j).bit_count() & 1) << i for i, x in enumerate(rows))
                    for y in rows])


def signed(b, m, dims):
    assert len(dims) == 1 << m and all(0 <= s <= 2*b and s % 2 == 0 for s in dims)
    value = sum((-1)**(j.bit_count()+b-s//2) * (1 << s) for j, s in enumerate(dims))
    total, rem = divmod(value << (2*b), 1 << m)
    assert rem == 0
    return total


def lifts(words, mask, plane):
    """One complementary basis suffices for each choice of c."""
    for c in plane[1:]:
        a = next(w for w in plane if w not in (0, c))
        b = next(w for w in plane if w not in (0, c, a, a ^ c))
        target = mask ^ (a | b)
        yield sum((c & d) == target for d in words)


def petersen_spaces(words):
    assert not any(x | y == 32767 for x in words for y in words)
    planes = {tuple(sorted(span([x, y, z]))) for x, y, z in combinations(sorted(words-{0}), 3)
              if x | y | z == 32767}
    hist = Counter(sum(lifts(words, 32767, p)) for p in planes)
    assert hist == {1: 100, 2: 60, 3: 10}
    assert 24*sum(x*n for x, n in hist.items()) == 6000
    print("Petersen: extensions per three-space", sorted(hist.items()))


def blocked(n, edges, basis):
    words = span(cycles(n, edges))
    mask = (1 << len(edges))-1
    assert set(basis) <= words and set(columns(basis, len(edges))) == set(range(1, 8))
    assert list(lifts(words, mask, sorted(span(basis)))) == [0]*7
    # Cut witnesses at the seven nonzero choices of c, indexed by vertex masks.
    witnesses = []
    plane = sorted(span(basis))
    for c in plane[1:]:
        a = next(w for w in plane if w not in (0, c))
        b = next(w for w in plane if w not in (0, c, a, a ^ c))
        target = mask ^ (a | b)
        t = next(t for t in range(1 << (n-1))
                 if not (cut(edges, t) & ~c) and (cut(edges, t) & target).bit_count() % 2)
        witnesses.append(t)
    print("blocked", n, "cut witnesses", witnesses)


def graphs():
    for name, n, edges, expected in (
        ("empty", 1, [], 1), ("parallel", 2, [(0, 1)]*3, 60), ("triangle", 3, TRI, 10),
        ("K4", 4, TET, 180), ("K5", 5, list(combinations(range(5), 2)), 172720),
        ("K3,3", 6, [(i, j) for i in range(3) for j in range(3, 6)], 840),
        ("cube", 8, CUBE, 3960), ("Petersen", 10, PETERSEN, 6000),
        ("bridge", 4, TRI+[(2, 3)], 0)):
        rows, m = cycles(n, edges), len(edges)
        words = span(rows)
        dims = [2*(len(rows)-r) for r in ranks(rows, m)]
        assert direct(words, (1 << m)-1) == positive(rows, m) == signed(len(rows), m, dims) == expected
        print(name, expected)
        if name == "Petersen":
            petersen_spaces(words)
    blocked(8, CUBE, [318, 1781, 2701])
    blocked(20, flower(5), [425912157, 248855262, 1005453683])


    # A non-graphic code. Recover all columns using only indexed dimensions.
    edges = list(combinations(range(6), 2))
    rows = [cut(edges, 1 << i) for i in range(5)]
    vs = columns(rows, 15)
    assert rank([sum((v << (5*i)) for i in range(5) if v >> i & 1) for v in vs]) == 15
    dims = [10-2*r for r in ranks(rows, 15)]
    assert signed(5, 15, dims) == positive(rows, 15) == direct(span(rows), 32767) == 0
    base = 0
    for i in range(15):
        j = base | (1 << i)
        if dims[j] == dims[0]-2*j.bit_count():
            base = j
    recovered = []
    for i in range(15):
        if base >> i & 1:
            w = 1 << i
            for j in range(15):
                if not base >> j & 1 and dims[base ^ (1 << i) ^ (1 << j)] == 0:
                    w |= 1 << j
            recovered.append(w)
    assert span(recovered) == span(rows)
    print("K6 cut code recovered, five covers zero")


def rank_graph(rows, m, extend):
    b = len(rows)
    adj = [0]*(2*(b+m))
    control = [0]*(2*b)+[1 << i for i in range(m) for _ in range(2)]
    def edge(i, j):
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    for j in range(m):
        k = 2*(b+j)
        edge(k, k+1)
        for i, row in enumerate(rows):
            if row >> j & 1:
                edge(2*i, k+1)
                edge(2*i+1, k)
    if extend:
        for lo, hi in [(0, m//2), (m//2, m)]:
            for i in range(2*b):
                previous = {0: i}
                for s in range(1, 1 << (hi-lo)):
                    k = len(adj)
                    adj.extend([0, 0])
                    bit = s & -s
                    control.extend([bit << lo]*2)
                    edge(k, k+1)
                    edge(k+1, previous[s ^ bit])
                    previous[s] = k
    return adj, control


def vectors(adj, control, j):
    active = [i for i, bit in enumerate(control) if j & bit == bit]
    eq = [sum((adj[i] >> k & 1) << t for t, k in enumerate(active)) for i in active]
    return [sum((v >> t & 1) << k for t, k in enumerate(active)) for v in kernel(eq, len(eq))]


def wedge(x, y, n):
    return sum((((y if x >> i & 1 else 0) ^ (x if y >> i & 1 else 0)) << (i*n))
               for i in range(n))


def exterior(rows, m, extend):
    adj, control = rank_graph(rows, m, extend)
    all_wedges = []
    dims = []
    for j, r in enumerate(ranks(rows, m)):
        basis = vectors(adj, control, j)
        assert len(basis) == 2*(len(rows)-r)
        dims.append(len(basis))
        all_wedges += [wedge(x, y, len(adj)) for x, y in combinations(basis, 2)]
    n = rank(all_wedges)
    assert (n, len(all_wedges)) == ((4, 4) if m == 3 else (85 if extend else 21, 85))
    print("vertices, wedge rank, total", len(adj), n, len(all_wedges))
    return dims


def read_graph(matrix, expected):
    rows = [format(x, f"0{len(matrix)}b")[::-1] for x in matrix]
    g = realize(rows, expected[-1])
    assert g["primes"] == expected
    setup = f"Q={expected};Z0={g['classes_in_power_basis']};M={g['adjacency']};\n"
    check = r"""
E=ellinit([1,-1,1,-9,-8]); a=(3*y^2+7*y)/8; delta=3*a^2-3*a/2-17/2;
require(ellglobalred(E)[1]==431&&E.disc==-431,"conductor");
require(subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division polynomial");
sq(x,P)=nfmodpr(K,x,P)^((P.p^P.f-1)/2)==1;
{
  my(n=#Q,P,Z=vector(n,i,sum(j=1,3,Z0[i][j]*y^(j-1))));
  for(i=1,n,
    P=idealprimedec(K,Q[i]);
    require(#P==2&&P[1].f==1&&P[2].f==2,"reflection");
    require(sq(delta,P[1])&&sq(13-6*y,P[2]),"local tests on second curve");
    for(j=1,n,
      my(t=if(i==j,Q[i],1));
      require(sq(Z[j]/t^2,P[1])==1-M[i][j],"degree one");
      require(sq(Z[j]/t,P[2])==1-M[i][j],"degree two")))
}
"""
    assert not gp(COMMON + setup + check)
    # realize() computes both directions. Use the actual readings in subsequent tests.
    return g["primes"], [sum(a << i for i, a in enumerate(row)) for row in g["adjacency"]]


def selmer_dimension(primes):
    D = prod(primes)
    if D % 4 == 3:
        D = -D
    script = f"""
E=elltwist(ellinit([1,-1,1,-9,-8]),{D});
if(!polisirreducible(elldivpol(E,2)),error("two-torsion"));
r=ellrank(E); print(r[2]+r[3])
"""
    return int(gp(script, "3G" if len(primes) >= 18 else "768M"))


def arithmetic(deep):
    seeds = {3: [73, 239, 419, 1061, 1097, 2017, 2389, 18233],
             4: [73, 239, 641, 683, 1109, 1361, 2797, 9311,
                 21491, 69073, 143197, 352007, 392851, 515969, 901529,
                 2948573, 15322337, 42147557]}
    for n, edges, expected in [(3, TRI, 10), (4, TET, 180)]:
        rows, m = cycles(n, edges), len(edges)
        assert exterior(rows, m, False) == exterior(rows, m, True)
        adj, control = rank_graph(rows, m, False)
        primes, readings = read_graph(adj, seeds[n])
        dims = [len(vectors(readings, control, j)) for j in range(1 << m)]
        assert signed(len(rows), m, dims) == expected
        print(n, primes, "Selmer dimensions", sorted(Counter(dims).items()), flush=True)
        if deep or n == 3:
            for j, s in enumerate(dims):
                active = [p for p, bit in zip(primes, control) if j & bit == bit]
                assert selmer_dimension(active) == s, (primes, j)
            print("ellrank checked", len(dims), flush=True)
    matrix = alternating([cut(PETERSEN, 1 << i) for i in range(9)], 15)
    primes, readings = read_graph(matrix,
        [73, 79, 239, 419, 2017, 2843, 3797, 63241, 89989,
         192173, 251677, 463319, 2314673, 3802961, 4345769, 5147369])
    words = span(kernel(readings, 16))
    assert words == span(cycles(10, PETERSEN))
    assert selmer_dimension(primes) == 6 and direct(words, 32767) == 6000
    example = [11458, 19208, 21601, 31, 13236]
    assert set(example) <= words
    assert all(v.bit_count() == 2 for v in columns(example, 15))
    assert prod(primes) % 4 == 3
    print("Petersen twist", -prod(primes), primes, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deep", action="store_true")
    args = parser.parse_args()
    graphs()
    arithmetic(args.deep)
