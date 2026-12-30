"""Block signs for k = 388, 772. CPython 3.12.3, python-flint 0.9.0."""
from functools import cache
from itertools import combinations
from math import gcd, prod

from flint import fmpz, nmod_mat

from check_maeda_intermediate import (PINS, cofactor_gcd, factors, operators,
                                      reduction, trace_matrix)
from check_maeda_projectors import require


# Rational prime, exponent in the cofactor gcd, trace corank.
DATA = [(2, 15617, 64), (3, 5929, 63), (5, 1910, 62), (7, 954, 61),
        (11, 356, 56), (13, 254, 56), (17, 142, 50), (19, 118, 46),
        (23, 74, 38), (29, 48, 25), (31, 49, 26), (37, 41, 22),
        (41, 30, 16), (43, 46, 24), (47, 1, 2), (59, 38, 21),
        (67, 1, 2), (73, 1, 2), (97, 14, 8), (103, 1, 2),
        (107, 1, 2), (193, 30, 16), (257, 40, 21)]
TRIPLES = {388: (34693, 89057, 112019),
           772: (255209, 391613, 675959, 1681307, 2073937, 2334187, 2382559)}
HALVES = {388: 751, 772: 50527}


@cache
def induced(cycles, b):
    """Use one packet containing the last labelled cycle, then recurse."""
    if not cycles:
        return {()}
    out = set()
    for size in range(len(cycles)):
        for chosen in combinations(range(len(cycles)-1), size):
            packet = [cycles[i] for i in chosen] + [cycles[-1]]
            t, rem = divmod(sum(packet), b)
            if rem or gcd(*packet) % t:
                continue
            rest = tuple(c for i, c in enumerate(cycles[:-1]) if i not in chosen)
            for tail in induced(rest, b):
                out.add(tuple(sorted((t, *tail))))
    return out


def subsets(cycles):
    sums = {0}
    for c in cycles:
        sums |= {s+c for s in sums}
    return sums


def residual(f, p):
    require(fmpz(p).is_prime(), "prime")
    return factors(reduction(f, p), p)


def shape(f, p):
    terms = residual(f, p)
    require(all(e == 1 for _, e in terms), "squarefree reduction")
    return tuple(sorted(h.degree() for h, _ in terms))


def symbol(a, p):
    z = pow(a, (p-1)//2, p)
    require(z in (1, p-1), "symbol at a nonunit")
    return 1 if z == 1 else -1


def row(a, primes):
    return sum((symbol(a, p) == -1) << j for j, p in enumerate(primes))


def solutions(primes, equations):
    """Count F2 exponent vectors including the zero vector if admissible."""
    pivots = {}
    for value, sign in equations:
        r, s = row(value, primes), sign
        while r:
            j = r.bit_length()
            if j not in pivots:
                pivots[j] = r, s
                break
            u, t = pivots[j]
            r, s = r ^ u, s*t
        if not r and s == -1:
            return 0
    return 1 << (len(primes)-len(pivots))


def quadratic(f, ranks):
    support = [p for p, r in ranks.items() if r >= 32 and
               all(e % 2 == 0 for _, e in residual(f, p))]
    require(support == [3, 5, 7, 17], "square reductions")
    delta = [1]
    for p in support:
        delta += [a*p for a in delta]
    delta = sorted(a for a in delta if a > 1 and a % 8 == 1)
    require(delta == [17, 105, 1785], "quadratic conductors")
    for p, a, mult, expected in [(11, 9, 7, [-1, -1, 1]), (19, 8, 5, [1, -1, -1])]:
        require(any(h.degree() == 1 and int(-h[0]) % p == a and e == mult
                    for h, e in residual(f, p)), "odd stable fibre")
        require([symbol(x, p) for x in delta] == expected, "quadratic row")
    require(solutions(support, [(v, 1) for v in (-1, 2, 11, 19)]) == 1,
            "only the trivial character survives")
    print("772 quadratic", delta, "excluded jointly at 11 and 19")


def check(k):
    ops = operators(k)
    F = trace_matrix(ops)
    f = ops[2].charpoly()
    d = k//12
    require(f.degree() == d and F.nrows() == d, "weight dimension")
    pins = PINS if k == 388 else {p: e for p, e, _ in DATA}
    require(all(fmpz(p).is_prime() for p in pins) and
            cofactor_gcd(F) == prod(p**e for p, e in pins.items()), "complete support")
    ranks = {p: d-nmod_mat([[int(z % p) for z in r] for r in F.tolist()], p).rank()
             for p in pins if p != 2}
    if k == 772:
        require(ranks == {p: r for p, _, r in DATA if p != 2}, "trace coranks")
        quadratic(f, ranks)

    primes = TRIPLES[k]
    triple = (d//8, d//4, 5*d//8)
    half = (d//2, d//2)
    require(all(shape(f, p) == triple for p in primes) and
            shape(f, HALVES[k]) == half, "Frobenius cycles")
    require(subsets(triple) & subsets(half) == {0, d}, "transitivity")
    require(len(primes) % 2 and row(prod(primes), ranks) == 0, "odd square relation")
    print(k, "product", prod(primes), "odd cofactor primes", len(ranks))
    for j in range(1, d.bit_length()-1):
        b = 1 << j
        q = d//b
        support = [p for p, r in ranks.items() if r >= b]
        a, c = induced(triple, b), induced(half, b)
        require(a and all((q-len(t)) % 2 == 1 for t in a), "forced negative sign")
        require(c == {(q,), (q//2, q//2)}, "both signs")
        eq = [(-1, 1)] + ([(2, 1)] if q == 2 else [])
        counts = [solutions(support, eq+[(p, -1) for p in primes[:i]])
                  for i in range(len(primes)+1)]
        require(counts[-1] == 0, "inconsistent character")
        if k == 772 and q > 2:
            require(all(solutions(support, eq+[(p, -1) for p in primes if p != omit])
                        for omit in primes), "every omission feasible")
        print(" b", b, "triple", sorted(a), "half", sorted(c), "counts", counts)


def controls():
    require(induced((1, 3), 2) == set() and induced((1, 1, 2), 2) == {(1, 1)}
            and induced((2, 2), 2) == {(1, 1), (2,)}
            and induced((8,), 2) == {(4,)}, "packets")
    require(solutions([3, 5], [(2, -1)]) == 2 and
            solutions([3, 5], [(2, -1), (8, 1)]) == 0, "sign dependence")
    for k, primes in TRIPLES.items():
        support = [p for p in (PINS if k == 388 else [x[0] for x in DATA]) if p > 2]
        require(row(prod(primes[:-1]), support) != 0, "incomplete square relation")


if __name__ == "__main__":
    controls()
    for weight in TRIPLES:
        check(weight)
