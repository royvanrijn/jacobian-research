"""Finite checks for the marked apartment and the order-ten orbit quotient.

Run with Python 3.12.3 and SymPy 1.14.0. No external inputs.
The infinite orbit and quotient arguments are in FOUR_BRAID_ORBIT.md.
"""

from collections import defaultdict
from itertools import combinations, product

import sympy as sp

if not __debug__:
    raise SystemExit("Assertions are required.")

t = sp.Symbol("t")
I = sp.eye(3)
G = sp.Matrix([[1+t, -1, 0], [-t, 1+t, -1], [0, -t, 1+t]])
A, B, C = [I - I[:, j] * G[j, :] for j in range(3)]
x = (C * A.inv()).applyfunc(sp.cancel)
y = (B * x * B.inv()).applyfunc(sp.cancel)
z = (x.inv() * y).applyfunc(sp.cancel)


def matrices():
    frame = I[:, 0].row_join(sp.Matrix([1, 1+t, t])).row_join(I[:, 2])
    assert frame.det() == 1+t
    for m, diagonal in [(A, (-t, 1, 1)), (C, (1, 1, -t)), (x, (-1/t, 1, -t))]:
        assert sp.expand(m * frame - frame * sp.diag(*diagonal)) == sp.zeros(3)
    swap = (A*C*B)**2
    assert sp.expand(swap*A-C*swap) == sp.zeros(3)
    assert sp.expand(swap*C-A*swap) == sp.zeros(3)
    assert sp.expand((A*B*C)**4) == t**4 * I
    basis = I[:, :2].row_join(I[:, 0]+I[:, 2])
    for m, row in [(x, (0, -1)), (z, (-1, 0))]:
        assert basis.inv()*m.subs(t, -1)*basis == I + I[:, 2]*sp.Matrix([[*row, 0]])
    print("Frame, interchange, full twist and translation rows passed")


def norm(a, b):
    return a*a + a*b + b*b


def upper(a, b):
    return sum(i*j for i, j in zip(a, b)) - sum(i*j for i, j in zip(a, b[1:]))


def form(v, w):
    # Coefficients of v* G w in degrees -2 through 3.
    result = [0]*6
    for i, a in enumerate(v):
        for j, b in enumerate(w):
            result[2+j-i] += upper(a, b)
            result[3+j-i] += upper(b, a)
    return tuple(result)


def minus(v):
    return tuple(b-a-c for a, b, c in zip(*v))


def candidates(w, j, sign, values):
    for a, b in values:
        high = tuple(i-k for i, k in zip(w, a))
        low = tuple(i-k for i, k in zip(high, b))
        mid = tuple(i-k-l for i, k, l in zip(w, low, high))
        v = (low, mid, high)
        r, s, u = minus(v)
        if (r-u, s) != (sign*((j == 0)-(j == 2)), sign*(j == 1)):
            continue
        if form(v, v) == (0, 0, 1, 1, 0, 0):
            yield v


def neighbours():
    digits = [p for p in product(range(-2, 3), repeat=2) if norm(*p) <= 5]
    values = [tuple(zip(*p)) for p in product(digits, repeat=3) if sum(norm(*a) for a in p) <= 5]
    assert len(values) == 1459
    eta = sp.Matrix([1, 1+sp.I, sp.I])
    count = 0
    survivors = set()
    for p in [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]:
        columns = [tuple((a <= i)-(b <= i) for i in range(3)) for a, b in zip(p, p[1:])]
        for sign in (1, -1):
            choices = [list(candidates(w, j, sign, values)) for j, w in enumerate(columns)]
            assert list(map(len, choices)) == [2, 2, 2]
            for m in product(*choices):
                if any(form(m[i], m[j]) != (0, 0, -(j == i+1), 0, 0, 0)
                       for i, j in combinations(range(3), 2)):
                    continue
                if tuple(a+b for a, b in zip(minus(m[0]), minus(m[2]))) != (1, 0, 1):
                    continue
                count += 1
                D = sp.Matrix.hstack(*(sp.Matrix(v).T*sp.Matrix([1/t, 1, t]) for v in m))
                assert sp.expand(D.T.subs(t, 1/t)*G*D-G) == sp.zeros(3)
                if sp.expand(D.det()) != 1 or sp.expand(D.subs(t, sp.I)*eta-eta) != sp.zeros(3, 1):
                    continue
                survivors.add(tuple(sp.expand(D)))
    assert count == 10
    expected = {tuple(m.applyfunc(sp.cancel).applyfunc(sp.expand)) for m in (I, x, x.inv(), z, z.inv())}
    assert len(survivors) == 5 and survivors == expected
    assert tuple(y) not in survivors
    print("1459 possible sixth-root columns, 64 triples, 10 isometries after radical test, 5 survivors")


# A homogeneous derivation is stored by (input letter, output word).
def add(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v % 5 for k, v in out.items() if v % 5}


def negate(d):
    return {k: -v for k, v in d.items()}


def tensor(i, j):
    return {(i, (j, i)): 1, (i, (i, j)): -1, (j, (i, j)): 1, (j, (j, i)): -1}


def action(d, f):
    result = defaultdict(int)
    for (i, word), v in f.items():
        for k, a in enumerate(word):
            for (j, sub), w in d.items():
                if a == j:
                    result[i, word[:k]+sub+word[k+1:]] += v*w
    return result


def bracket(a, b):
    return add(action(a, b), negate(action(b, a)))


def rank(ds):
    echelon = {}
    for d in ds:
        v = add(d)
        while v:
            k = min(v)
            c = v[k]
            if k not in echelon:
                echelon[k] = {i: x * pow(c, -1, 5) % 5 for i, x in v.items()}
                break
            v = add(v, {i: -c*x for i, x in echelon[k].items()})
    return len(echelon)


def fifth(d):
    # A fifth power of the operator, not a fivefold Lie bracket.
    m = d
    for _ in range(4):
        m = add(action(d, m))
    return m


def ranks():
    pair = {(i, j): tensor(i, j) for i, j in combinations(range(1, 5), 2)}
    w = add(pair[3, 4], negate(pair[1, 2]))
    total = add(*pair.values())
    assert all(not bracket(u, w) for u in (pair[1, 2], pair[3, 4], total))
    assert rank([pair[1, 2], pair[3, 4], total]) == 3

    rels = []
    for size in (2, 3, 4):
        for s in combinations(range(1, 5), size):
            relation = fifth(add(*(pair[a] for a in combinations(s, 2))))
            # On the letters of S the derivation is ad(sum S).
            direct = defaultdict(int)
            for i in s:
                for word in product(s, repeat=5):
                    direct[i, word+(i,)] += 1
                    direct[i, (i,)+word] -= 1
            assert relation == add(direct)
            rels.append(relation)
    assert rank(rels) == 11 and rank(rels[:-1] + [rels[0]]) == 10

    layers = [[] for _ in range(4)]
    for k in (2, 3, 4):
        generators = [pair[i, k] for i in range(1, k)]
        layer = generators
        for degree in range(4):
            layers[degree].extend(layer)
            if degree < 3:
                layer = [v for a in generators for b in layer if (v := bracket(a, b))]
    for i, layer in enumerate(layers):
        images = [bracket(w, d) for d in layer]
        rows = (rank(layer), rank(images), rank(images + (rels if i == 3 else [])))
        assert rows == [(6, 3, 3), (4, 4, 4), (10, 10, 10), (21, 21, 32)][i]
        print("Degree", i+1, "layer, bracket, bracket with relations:", rows)
    # A single pair twist in place of the difference has a larger kernel.
    assert rank([bracket(pair[1, 2], d) for d in layers[0]]) < 3
    assert 5**(2+1+2+3) == 390625 and 5**7 == 78125 and 5**6 == 15625


if __name__ == "__main__":
    matrices()
    neighbours()
    ranks()
