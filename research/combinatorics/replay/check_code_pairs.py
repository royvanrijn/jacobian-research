"""Marked pair encoding at 431. With no arguments replay the finite controls.

For a bounded prime search, use --rows 110,001. Input columns are in
label order, with the leftmost column in the low bit internally.
"""
import argparse
from itertools import combinations
import json

from check_code_l_values import codes
from check_selmer_cuts import gp, kernel, realize


def encode(m, rows):
    """Row reduce in label order. Vertex 0 marks the pivot columns."""
    rows = list(rows)
    graph = [[0] * (m + 1) for _ in range(m + 1)]
    b = 0
    for j in range(m):
        pivot = next((i for i in range(b, len(rows)) if rows[i] >> j & 1), None)
        if pivot is None:
            continue
        rows[b], rows[pivot] = rows[pivot], rows[b]
        for i in range(len(rows)):
            if i != b and rows[i] >> j & 1:
                rows[i] ^= rows[b]
        graph[0][j + 1] = graph[j + 1][0] = 1
        b += 1
    basis = [i for i in range(1, m + 1) if graph[0][i]]
    for i, row in zip(basis, rows):
        for j in range(1, m + 1):
            if not graph[0][j]:
                graph[i][j] = graph[j][i] = row >> (j - 1) & 1
    return graph


def decode(m, read):
    """Only ask for unordered pairs, with labels 0 (marker), 1, ..., m."""
    def edge(i, j):
        value = read(min(i, j), max(i, j))
        if value not in (0, 2):
            raise ValueError("expected a valuation of 0 or 2")
        return value == 0

    labels = range(1, m + 1)
    basis = {i for i in labels if edge(0, i)}
    return [(1 << (i - 1)) | sum(1 << (j - 1) for j in labels
                                if j not in basis and edge(i, j))
            for i in sorted(basis)]


def binary_controls():
    count = calls = 0
    for m in range(7):
        patterns = set()
        for rows, pivots in codes(m):
            # Give the encoder a different spanning list, including a redundant row.
            graph = encode(m, [r ^ rows[0] for r in rows] + rows[:1])
            assert graph == list(map(list, zip(*graph)))
            assert all(not graph[i][i] for i in range(m + 1))
            values = {(i, j): len(kernel([graph[i][j] << 1, graph[j][i]], 2))
                      for i, j in combinations(range(m + 1), 2)}
            edges = frozenset(pair for pair, v in values.items() if v == 0)
            assert edges == ({(0, i + 1) for i in pivots} |
                             {tuple(sorted((i + 1, j + 1))) for i, row in zip(pivots, rows)
                              for j in range(m) if j != i and row >> j & 1})
            assert edges not in patterns
            patterns.add(edges)
            queries = []

            def read(i, j):
                queries.append((i, j))
                return values[i, j]

            assert decode(m, read) == rows
            b = len(pivots)
            assert len(set(queries)) == len(queries) == m + b * (m - b)
            calls += len(queries)
            count += 1

        # Each compulsory query at the prefix coordinate code can be flipped alone.
        for b in range(m + 1):
            star = {(0, i) for i in range(1, b + 1)}
            cross = {(i, j) for i in range(1, b + 1) for j in range(b + 1, m + 1)}
            for pair in cross | {(0, j) for j in range(1, m + 1)}:
                assert frozenset(star ^ {pair}) in patterns
    assert (count, calls) == (3290, 45118)
    print(count, "codes through length 6,", calls, "distinct queries summed over codes")


# Check every pair, including those the decoder skips. PARI's upper rank
# bound zero rules out 4-torsion in Sha. Its third entry then reads dim Sha[2].
DESCENT = r"""
E=ellinit([1,-1,1,-9,-8]); setrand(1);
require(b,s)=if(!b,error(s));
signedpair(i,j)=my(d=Q[i]*Q[j]); if(d%4==1,d,-d);
admissible(p)={
  p%8==1 && kronecker(p,431)==1 && prod(i=1,#Q,kronecker(p,Q[i])==1) &&
  polisirreducible(Mod(1,p)*elldivpol(E,2))
};
perfect(p)={
  for(i=1,#Q, for(j=i+1,#Q,
    my(r=ellrank(elltwist(E,p*signedpair(i,j))));
    if(r[1..3]!=[0,0,2*(1-H[i][j])],return(0))));
  1
};
"""


def prime_search(words, bound):
    if len(set(map(len, words))) != 1 or any(set(w) - set("01") for w in words):
        raise ValueError("expected comma-separated binary rows of equal length")
    if not words[0]:
        return dict(marker=None, coordinates=[], common=None)
    graph = encode(len(words[0]), [int(w[::-1] or "0", 2) for w in words])
    matrix = ["".join(map(str, row)) for row in graph]
    primes = realize(matrix, bound)["primes"]
    script = DESCENT + f"Q={primes}; H={graph}; limit={bound};\n" + r"""
forprime(p=3,limit,if(admissible(p) && isprime(p) && perfect(p),print(p);break))
"""
    result = gp(script, "768M")
    if not result:
        raise ValueError("no common prime within the search limit")
    return dict(marker=primes[0], coordinates=primes[1:], common=int(result))


def example():
    # Project to the two rational Hecke eigenlines separately by sign.
    script = DESCENT + r"""
Q=[47,113,31,43]; p=97;
H=[ [0,1,0,1], [1,0,1,0], [0,1,0,0], [1,0,0,0] ];
require(#Set(concat(Q,p))==5 && isprime(p) && admissible(p),"common prime");
require(prod(i=1,#Q,isprime(Q[i]) && kronecker(Q[i],431)==-1),"vertices");
require(perfect(p),"pair descents");
require([ellap(E,2),ellap(E,3)]==[-1,3],"eigenvalues");
M=msinit(431,2); W=msfromhecke(M,[[2,x+1],[3,x-3]]);
symbols(s)={
  my(B=W*matker((msstar(M)-s)*W));
  require(matsize(B)[2]==1 && msissymbol(M,B[,1]),"signed line");
  B[,1]
};
twistsum(D,Z)=sum(a=0,abs(D)-1,kronecker(D,a)*mseval(M,Z,[oo,a/abs(D)]));
plus=symbols(1); minus=symbols(-1);
sp=twistsum(1,plus); sm=twistsum(-3,minus);
require(sp && sm,"reference sums");
{
  for(i=1,#Q,for(j=i+1,#Q,
    my(D=p*signedpair(i,j),F=ellminimalmodel(elltwist(E,D)),R=ellglobalred(F));
    require(R[1]==431*D^2 && R[3]==4 && elltors(F)[1]==1,"local factors");
    print([i-1,j-1,D,if(D>0,twistsum(D,plus)/sp,twistsum(D,minus)/sm)/R[3]])))
}
"""
    output = list(map(json.loads, gp(script, "768M").splitlines()))
    assert [r[:2] for r in output] == [list(pair) for pair in combinations(range(4), 2)]
    assert [r[2] for r in output] == [-515167, 141329, 196037, -339791, -471323, 129301]
    assert [r[3] for r in output] == [1, 196, 81, 49, 324, 900]
    values = {(i, j): (v & -v).bit_length() - 1 for i, j, _, v in output}
    graph = encode(3, [3, 4])
    assert all(v == 2 * (1 - graph[i][j]) for (i, j), v in values.items())
    assert decode(3, lambda i, j: values[i, j]) == [3, 4]
    print("Pairs (labels, signed twist, normalised central value)", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", help="comma-separated binary generator rows")
    parser.add_argument("--limit", type=int, default=1000000)
    args = parser.parse_args()
    if args.rows is not None:
        print(json.dumps(prime_search(args.rows.split(","), args.limit)))
    else:
        if not __debug__:
            raise RuntimeError("Run with assertions enabled")
        binary_controls()
        example()
