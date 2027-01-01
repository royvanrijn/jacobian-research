"""Six-terminal implications in FIVE_FLOW_SIX.md. Python 3.12.3, z3-solver 5.5.0.0."""

from collections import Counter
from itertools import combinations, permutations, product
from subprocess import run
import sys

import z3


def require(condition, message):
    if not condition:
        raise ValueError(message)


def partitions(points):
    """No singleton blocks. Always put the first remaining point in the next block."""
    if not points:
        yield ()
        return
    for n in range(1, len(points)):
        for rest in combinations(points[1:], n):
            block = (points[0],) + rest
            for tail in partitions(tuple(i for i in points[1:] if i not in rest)):
                yield (block,) + tail


def total(s, block):
    return sum(s[j] for j in block) % 5


P = list(partitions(tuple(range(6))))
MATCH = [p for p in P if len(p) == 3]
STARS = [p for p in P if len(p[0]) == 3]
require((len(P), len(MATCH), len(STARS), len(P[-1])) == (41, 15, 10, 1), "partitions")


def row(s):
    return tuple(all(total(s, b) == 0 for b in p) for p in P)


S = sorted(((1,) + t for t in product(range(1, 5), repeat=5)
            if (1 + sum(t)) % 5 == 0), key=row)
X = [row(s) for s in S]
require(len(S) == len(set(X)) == 205, "normalized words")


def values(coeffs):
    return [sum(c for c, hit in zip(coeffs, r, strict=True) if hit) for r in X]


# The constant column can be eliminated, with real coefficients.
relation = [-5 if p in MATCH else 4 if p in STARS else 6 for p in P[:-1]] + [-24]
require(values(relation) == [0] * len(S), "constant column identity")


def mask(test):
    return tuple(test(s) for s in S)


def indices(bits):
    return [i for i, b in enumerate(bits) if b]


def compatible(p):
    return mask(lambda s: all(total(s, b) == 0 for b in p))


def forests():
    families = {name: set() for name in ("matching", "stars", "edge-tree", "fork", "path")}
    for p in STARS:
        families["stars"].add(compatible(p))
    for p in MATCH:
        families["matching"].add(compatible(p))
        families["fork"].add(mask(lambda s: all(total(s, b) != 0 for b in p)))
        for a, b, c in permutations(p):
            families["edge-tree"].add(mask(lambda s: total(s, a) == 0 and total(s, b) != 0))
            families["path"].add(mask(lambda s: total(s, a) != 0 and total(s, b) != 0
                                      and total(s, a + (c[0],)) != 0))
    sizes = {k: Counter(map(sum, sets)) for k, sets in families.items()}
    require(sizes == {"matching": {16: 15}, "stars": {36: 10}, "edge-tree": {36: 45},
                      "fork": {81: 15}, "path": {81: 90}}, "forest supports")
    all_sets = set.union(*families.values())
    require(len(all_sets) == 175, "duplicated forest support")
    return [indices(bits) for bits in sorted(all_sets)]


FORESTS = forests()


def symmetry():
    p = MATCH[0]
    group = [tuple(i for b in blocks for i in b) for order in permutations(p)
             for blocks in product(*[(b, b[::-1]) for b in order])]

    def orbit(i):
        s = S[i]
        return {S.index(tuple(s[j] * pow(s[t[0]], -1, 5) % 5 for j in t)) for t in group}

    first, second = orbit(204), orbit(202)
    matched = set(indices(compatible(p)))
    require((len(group), len(first), len(second)) == (48, 4, 12), "orbit sizes")
    require(first | second == matched and all(i <= 202 for i in second), "orbit cover")
    require(first == {i for i in matched if set(S[i]) == {1, 4}}, "orbit type")


def tests():
    pair, triple, star = [], [], []
    for p in MATCH:
        support = indices(compatible(p))
        ends = tuple(b[0] for b in p)
        for a, b in combinations(ends, 2):
            for t in (1, 4):
                pair.append([i for i in support if (S[i][a] + t * S[i][b]) % 5])
        x, y, z = ends
        for b, c in product((1, 4), repeat=2):
            triple.append([i for i in support if (S[i][x] + b*S[i][y] + c*S[i][z]) % 5])
    for p in STARS:
        support = indices(compatible(p))
        for a, b in product(*p):
            star.append([i for i in support if S[i][a] != S[i][b]])
    for sets, number, size in [(pair, 90, 12), (triple, 60, 13), (star, 90, 27)]:
        require(len(sets) == number and all(len(r) == size for r in sets), "escape tests")
    return pair, triple, star


PAIR, TRIPLE, STAR = tests()


# Two integer partition expansions, in the order of partitions() above.
CONTROL = (
    (-1, -1, -1, 6, -1, -1, -1, 6, -1, -1, -1, 6, 47, -1, -1, -18, -1, -1, -1, 6,
     -4, -4, -4, 20, 20, -4, 20, -4, -4, -4, 6, -18, 6, 6, 6, 6, 6, 6, 6, -18, 0),
    (-1, -1, -1, 0, -1, -1, -1, 0, -1, -1, -1, 0, -13, -1, -1, 6, -1, -1, -1, 0,
     2, 8, 2, -4, -4, 2, -4, 2, 2, 2, 0, 6, 0, 0, 0, 0, 0, 0, 0, 6, 0),
)


def control():
    f, g = map(values, CONTROL)

    def valid(u, v):
        return (min(u) >= 0 and min(v) >= 0 and all(a*b == 0 for a, b in zip(u, v))
                and all(any(y[i] > 0 for i in t) for y in (u, v) for t in FORESTS + PAIR))

    require(valid(f, g) and not valid(f, f) and not valid(f, [0]*205), "control hypotheses")
    require(Counter(f) == {0: 99, 24: 103, 48: 3} and Counter(g) == {0: 106, 6: 66, 12: 33},
            "control counts")
    for sets, counts in [(TRIPLE, [0, 1]), (STAR, [3, 3])]:
        require([sum(all(y[i] == 0 for i in t) for t in sets) for y in (f, g)] == counts,
                "control relations")
    p = ((0, 4), (1, 2), (3, 5))
    triples = {tuple(S[i][b[0]] for b in p) for i in indices(compatible(p)) if g[i] > 0}
    require(triples == {(1, 3, 1), (1, 2, 2), (1, 1, 3)}, "control triple")


def solver_case(mode, pivot):
    require(mode in ("matching", "stars") and pivot in (204, 202), "unknown case")
    coeffs = [[z3.Real(f"{name}{j}") for j in range(len(P))] for name in "fg"]
    solver = z3.Solver()
    solver.add(coeffs[0][-1] == 0, coeffs[1][-1] == 0)
    tables = []
    for c in coeffs:
        y = [z3.Sum([c[j] for j in indices(r)]) for r in X]
        solver.add([a >= 0 for a in y])
        for t in FORESTS:
            solver.add(z3.Or([y[i] > 0 for i in t]))
        tables.append(y)
    solver.add([z3.Or(a == 0, b == 0) for a, b in zip(*tables)])
    solver.add(tables[0][pivot] > 0)
    solver.add([tables[0][i] == 0 for i in indices(compatible(MATCH[0])) if i > pivot])
    for family in (PAIR, TRIPLE if mode == "matching" else STAR):
        for y in tables:
            for t in family:
                solver.add(z3.Or([y[i] > 0 for i in t]))
    outcome = solver.check()
    print(mode, pivot, outcome, flush=True)
    require(outcome == z3.unsat, "no refutation")


if __name__ == "__main__":
    symmetry()
    control()
    if len(sys.argv) == 1:
        print(f"Z3 {z3.get_version_string()}, 205 words, 175 forests, control passed", flush=True)
        for test, index in product(("matching", "stars"), (204, 202)):
            # Give each decision problem a fresh solver process.
            run([sys.executable, __file__, test, str(index)], check=True)
        print("Both implications passed.")
    else:
        require(len(sys.argv) == 3, "expected mode and pivot")
        solver_case(sys.argv[1], int(sys.argv[2]))
