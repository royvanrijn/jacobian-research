"""Finite controls for THETA_GRAPH.md. Run from the root with sage -python."""
from itertools import combinations
from math import prod
import json

from sage.all import GF, ZZ, matrix
from check_code_theta import direct_counts
from check_selmer_line import COMMON, LOCAL_TESTS, gp


def cubic_graph(primes):
    """Read each directed edge in the cubic field, independently of theta."""
    script = COMMON + LOCAL_TESTS + f"\nQ={list(primes)};\n" + r"""
V=apply(vertex,Q);
Z=apply(v->v[3]*u^v[4][2],V);
require(vecmin(apply(z->bits(z)[2]==0,Z)),"dyadic line");
A=matrix(#Q,#Q,i,j,if(i!=j,localbit(V[i],Z[j],0),0));
require(A==A~,"reciprocity");
print(vector(#Q,i,A[i,]))
"""
    return matrix(GF(2), json.loads(gp(script)))


def index(s):
    n = prod(s)
    return 23*n if n % 4 == 1 else n


def example():
    data = (13, 73)
    checks = (89, 37, 17, 137)
    fresh = (7, 43, 79, 31)
    vertices = data + checks + fresh
    assert len(set(vertices)) == len(vertices)
    assert all(ZZ(p).is_prime() and ZZ(p).kronecker(431) == -1 for p in vertices)
    assert all(p % 4 == 1 for p in data + checks)
    assert all(q % 4 == 3 for q in fresh)
    graph = cubic_graph(vertices)
    small = (7, 13, 17, 31, 37, 43)
    supports = set(combinations(vertices, 2))
    for k in (0, 4, 6):
        supports.update(combinations(small, k))
    supports.update((*data, r, q) for q in fresh for r in checks)
    counts = direct_counts(sorted({index(s) for s in supports}))
    for s in supports:
        block = [vertices.index(p) for p in s]
        det = int(graph.matrix_from_rows_and_columns(block, block).det()) if s else 1
        power = 2 ** (len(s)//2)
        assert counts[index(s)] % (2*power) == power*det
    print(len(counts), "direct counts against cubic determinants")
    assert counts[23] == -1 and graph[0, 1] == 0
    assert [tuple(map(int, graph[:2, j].column(0))) for j in range(2, 6)] == [
        (0, 1), (1, 0), (1, 1), (0, 0)]
    rows = [[counts[prod(data)*r*q] for r in checks] for q in fresh]
    assert rows == [[-32, 0, -24, -24], [60, 24, -20, 40],
                    [-56, -4, 12, 24], [-28, 4, -8, 80]]
    for q, row in zip(fresh, rows):
        a, b = [counts[p*q]//2 % 2 for p in data]
        word = [c//4 % 2 for c in row]
        assert word == [a, b, a ^ b, 0]
        print(q, row, word)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    example()
