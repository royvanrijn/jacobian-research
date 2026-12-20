#!/usr/bin/env python3
"""Full mod 2 relative homology, no prediction or algebra table as input.

Manin symbols for a torsion-free prime level N = 11 mod 12. Paths start
at infinity and use ordinary continued fractions. Binary columns are ints.
"""
from functools import reduce
from itertools import product
from operator import xor


def apply(columns, vector):
    result = 0
    while vector:
        i = vector.bit_length()-1
        result ^= columns[i]
        vector ^= 1 << i
    return result


def echelon(columns):
    pivots, kernel = {}, []
    for i, value in enumerate(columns):
        index = 1 << i
        while value:
            k = value.bit_length()
            if k not in pivots:
                pivots[k] = (value, index)
                break
            v, w = pivots[k]
            value ^= v
            index ^= w
        if not value:
            kernel.append(index)
    return pivots, kernel


def divide(pivots, value):
    residue = index = 0
    while value:
        k = value.bit_length()
        if k in pivots:
            v, w = pivots[k]
            index ^= w
            value ^= v
        else:
            top = 1 << (k-1)
            value ^= top
            residue ^= top
    return residue, index


def primary(T):
    """Grow ker T^i by solving T v in ker T^(i-1), with a single elimination."""
    pivots, kernel = echelon(T)
    B = kernel
    while B:
        pairs = [divide(pivots, v) for v in B]
        span = echelon([a for a, _ in pairs])[1]
        preimages = [b for _, b in pairs]
        new = kernel + [apply(preimages, relation) for relation in span]
        if len(new) == len(B):
            break
        assert len(new) > len(B)
        B = new
    return B


def restrict(T, B):
    pivots, kernel = echelon(B)
    assert not kernel
    output = []
    for v in B:
        residue, w = divide(pivots, apply(T, v))
        assert not residue
        output.append(w)
    return output


class Manin:
    def __init__(self, N):
        assert N % 12 == 11 and all(N % j for j in range(2, int(N**0.5)+1))
        self.N = N
        self.inv = [0]+[pow(i, -1, N) for i in range(1, N)]
        # Representatives [s:1] for 0 <= s < N, and [1:0].
        S = [self.idx(1, -s) for s in range(N)] + [0]
        R = [self.idx(1, -s-1) for s in range(N)] + [0]
        assert all(S[S[i]] == R[R[R[i]]] == i and i not in (R[i], S[i])
                   for i in range(N+1))
        # One unoriented edge per S-orbit. Triangles give the rows
        # of the incidence matrix. Eliminate a spanning tree.
        edge = [min(i, S[i]) for i in range(N+1)]
        vertex = [min(i, R[i], R[R[i]]) for i in range(N+1)]
        faces = {v: (v, R[v], R[R[v]]) for v in set(vertex)}
        order = [0]
        parent = {0: None}
        for v in order:
            for a in faces[v]:
                w = vertex[S[a]]
                if w not in parent:
                    parent[w] = edge[a]
                    order.append(w)
        assert len(order) == len(faces)
        tree = set(parent.values())
        self.free = sorted(set(edge)-tree)
        assert self.free[-1] < N and len(self.free) == (N+1)//6+1
        val = {e: 1 << j for j, e in enumerate(self.free)}
        for v in reversed(order[1:]):
            e = parent[v]
            val[e] = reduce(xor, (val[edge[a]] for a in faces[v] if edge[a] != e))
        self.sym = [val[e] for e in edge]
        assert all(self.sym[i] == self.sym[S[i]] == (self.sym[R[i]] ^ self.sym[R[R[i]]])
                   for i in range(N+1))

    def idx(self, c, d):
        d %= self.N
        return (c*self.inv[d]) % self.N if d else self.N

    def path(self, a, b):
        # {infinity, a/b}. Reverse one column sign when determinant is -1.
        c, d, sign = 0, 1, -1
        result = 0
        while b:
            q, r = divmod(a, b)
            a, b = b, r
            d, c = c, d+q*c
            result ^= self.sym[self.idx(sign*c, d)]
            sign = -sign
        return result

    def hecke(self, p):
        # [s:1] = {0, 1/s}. Sum the p+1 usual double-coset paths.
        start = self.path(0, 1) ^ reduce(xor, (self.path(a, p) for a in range(p)))
        return [start ^ self.path(p, s) ^
                reduce(xor, (self.path(1+a*s, p*s) for a in range(p)))
                for s in self.free]

    def fricke(self):
        return [self.path(-s, self.N) for s in self.free]


def shift(T):
    return [v ^ (1 << i) for i, v in enumerate(T)]

def mul(A, B):
    return [apply(A, v) for v in B]


def rank(A):
    return len(echelon(A)[0])


def flat(M):
    return sum(a << (len(M)*i) for i, a in enumerate(M))


def add(A, B):
    return [a ^ b for a, b in zip(A, B, strict=True)]


def leading(x, u, t, star):
    # Lift a basis mod x, then order the four successive powers by degree.
    pivots, _ = echelon(x)
    top = [1 << i for i in range(len(x)) if i+1 not in pivots]
    basis = top[:]
    for _ in range(3):
        basis.extend(mul(x, basis[-len(top):]))
    assert len(basis) == rank(basis) == len(x) and len(top) == 4
    result = []
    for A, j in [(u, 1), (add(t, mul(x, x)), 3), (star, 0)]:
        assert mul(A, x) == mul(x, A)
        columns = restrict(A, basis)[:4]
        assert all(c % (1 << (4*j)) == 0 for c in columns)
        result.append([(c >> (4*j)) & 15 for c in columns])
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    M = Manin(59471)
    assert all(M.path(1, s) ^ M.path(0, 1) == M.sym[s] for s in M.free)
    T = shift(M.hecke(3))
    B = primary(T)
    print("relative dimension and T3 primary dimension", len(M.free), len(B))
    x = restrict(T, B)
    t = restrict(shift(M.hecke(2)), B)
    u = restrict(shift(M.fricke()), B)
    star = restrict(shift([M.sym[-a % M.N] for a in M.free]), B)
    assert all(mul(a, b) == mul(b, a) for a, b in product((x, u, t, star), repeat=2))
    assert all(not any(mul(a, a)) for a in (u, t, star))
    I = [1 << i for i in range(len(B))]
    X = [I]
    for _ in range(4):
        X.append(mul(x, X[-1]))
    U = [mul(u, a) for a in X[:4]]
    ranks = list(map(rank, X)), list(map(rank, U))
    print("powers of x and products with u", ranks)
    assert ranks == ([16, 12, 8, 4, 0], [6, 4, 2, 0])
    rows = leading(x, u, t, star)
    assert rows == [[11, 7, 12, 12], [10, 6, 2, 13], [15, 15, 12, 12]]
    idem = []
    for cols in product(range(16), repeat=4):
        A = list(cols)
        if mul(A, A) == A and all(mul(A, R) == mul(R, A) for R in rows):
            idem.append(A)
    assert idem == [[0]*4, [1, 2, 4, 8]]
    print("PASS leading columns and commuting idempotents", rows, idem)
    assert rank([flat(a) for a in X[:4]+U[:3]+[t]]) == 8
    assert rank([flat(X[3]), flat(U[2])]) == 2
    z = add(t, X[2])
    assert not any(mul(z, a)[i] for a in (u, x, z) for i in range(len(B)))
    assert not any(restrict(shift(M.hecke(5)), B))
    assert restrict(shift(M.hecke(7)), B) == add(x, add(X[2], X[3]))
    print("PASS independent x^3 and ux^2, dimension eight, z=t+x^2, T5 and T7")


if __name__ == "__main__":
    main()
