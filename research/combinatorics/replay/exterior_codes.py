"""Exact binary spectra and controls for EXTERIOR_CODES.md. No sampling."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, prod
import sys


def exact(a, b):
    q, remainder = divmod(a, b)
    assert not remainder
    return q


@cache
def gaussian(n, k):
    return exact(prod(2**n - 2**i for i in range(k)),
                 prod(2**k - 2**i for i in range(k)))


@cache
def forms(n, r):
    """Alternating matrices of rank r, by successive hyperbolic planes."""
    if r < 0 or r > n:
        return 0
    if r == 0:
        return 1
    return gaussian(n, r) * (2**(r-1)-1) * 2**(r-2) * forms(r-2, r-2)


def weight(m, r):
    return exact((2**r - 1) * 2**(3*m-7), 3 * 2**r)


def words(m):
    out = Counter({0: 1})
    for r in range(2, m, 2):
        out[weight(m, r)] = exact((2**m-1)*forms(m-1, r), 7 if r == 2 else 1)
    return out


@cache
def character(n, r, j):
    if r < 0 or r > n:
        return 0
    if not j:
        return forms(n, r)
    return (2**r * character(n-2, r, j-2)
            - (2**(r-2) * character(n-2, r-2, j-2) if r else 0))


@cache
def triples(n, r, s, l):
    if max(r, s, l) > n:
        return 0
    return exact(sum(forms(n, j) * character(n, r, j) * character(n, s, j)
                     * character(n, l, j) for j in range(0, n+1, 2)), 2**comb(n, 2))


@cache
def primitive(n, r, s, l):
    """Pairs with ranks r,s,l and trivial common radical."""
    return triples(n, r, s, l) - sum(
        gaussian(n, c)*primitive(c, r, s, l) for c in range(max(r, s, l), n))


def mass(r):
    # Seven times the reciprocal of the number of linear factors.
    return 0 if not r else (1 if r == 2 else 7)


def cosets(r, c):
    return (2**r*mass(r)+(2**c-2**r)*mass(r+2), 2**c*mass(r+2))


def distances(m):
    """Ordered pairs of distinct or equal support words, including zero."""
    rows, h, t = 2**m-1, m-1, m-2
    out = Counter({0: 49})
    for w, count in words(m).items():
        if w:
            out[w] += 98*count
    for r, s, l in product(range(0, h+1, 2), repeat=3):
        out[weight(m, l)] += rows * triples(h, r, s, l) * mass(r) * mass(s)
        for c in range(max(r, s, l), t+1):
            pairs = rows*(rows-1)*gaussian(t, c)*primitive(c, r, s, l)
            if not pairs:
                continue
            assert pairs > 0
            a_r, b_r = cosets(r, c)
            a_s, b_s = cosets(s, c)
            b = 2**(t-c)-1
            same = a_r*a_s + b*b_r*b_s
            total = (a_r+b*b_r)*(a_s+b*b_s)
            for equal, number in [(1, same), (0, total-same)]:
                if number:
                    numerator = 9*2**c - sum(2**(c-j) for j in (r, s, l)) - 6*equal
                    w = exact(2**(3*m)*7*numerator, 168*128*2**c)
                    out[w] += pairs*number
    result = Counter({w: exact(v, 49) for w, v in out.items() if v})
    n = words(m).total()
    assert result.total() == n*n and result[0] == n
    assert min(w for w in result if w) == 2**(3*m-9)
    return result


def span(basis):
    a = [0]
    for b in basis:
        a += [x ^ b for x in a]
    return a


def dot(x, y):
    return (x & y).bit_count() & 1


def independent(values):
    pivots = {}
    for value in values:
        x = value
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                yield value
                break
            x ^= pivots[k]


def wedge(a, b, pairs):
    return sum((dot(a, 1 << i)*dot(b, 1 << j) ^ dot(a, 1 << j)*dot(b, 1 << i)) << k
               for k, (i, j) in enumerate(pairs))


def plucker(x, y, z, triples):
    def minor(i, j, k):
        return ((x >> i) & ((y >> j & z >> k) ^ (z >> j & y >> k))
                ^ (x >> j) & ((y >> k & z >> i) ^ (z >> k & y >> i))
                ^ (x >> k) & ((y >> i & z >> j) ^ (z >> i & y >> j))) & 1
    return sum(minor(*t) << j for j, t in enumerate(triples))


def kernels(m, triples):
    spaces = {}
    for a, b, c in combinations(range(1, 2**m), 3):
        if a ^ b == c:
            continue
        key = plucker(a, b, c, triples)
        if key in spaces:
            continue
        v = span([a, b, c])
        helpers = list(independent(x for x in range(1, 2**m) if all(not dot(x, u) for u in v)))
        assert len(helpers) == m-3
        matrix = helpers + [sum(dot(1 << i, x) << (j+m) for j, x in enumerate(helpers))
                            for i in range(m)]
        assert sorted(v) == [x for x in range(2**len(matrix)) if not any(dot(x, r) for r in matrix)]
        spaces[key] = v
    assert len(spaces) == gaussian(m, 3) and 0 not in spaces
    return spaces


def xor_square(a):
    """Autocorrelation by two unnormalised Walsh transforms."""
    for turn in range(2):
        if turn:
            a = [x*x for x in a]
        size = 1
        while size < len(a):
            for start in range(0, len(a), 2*size):
                for i in range(start, start+size):
                    x, y = a[i], a[i+size]
                    a[i], a[i+size] = x+y, x-y
            size *= 2
    return [exact(x, len(a)) for x in a]


def check_short(spaces, fibres, counts):
    # Fixed coordinate positions among sorted binary Pluecker vectors.
    ordered = sorted(spaces)
    chosen = [ordered[89*i % len(ordered)] for i in range(64)]
    assert len(set(chosen)) == 64 and len(list(independent(chosen))) == 20
    ev = span([sum(dot(k, 1 << i) << j for j, k in enumerate(chosen)) for i in range(20)])
    assert min(x.bit_count() for x in ev[1:]) == 14
    hist = Counter()
    for word, count in zip(ev, counts):
        if count:
            hist[word.bit_count()] += count
    assert hist[0] == len(fibres) and hist.total() == len(fibres)**2
    assert min(w for w in hist if w) == 14
    print("64 readings, ordered pairs at distance 14:", hist[14])


def check(m):
    pairs = list(combinations(range(m), 2))
    ts = list(combinations(range(m), 3))
    spaces = kernels(m, ts)
    columns = [sum(dot(k, 1 << i) << j for j, k in enumerate(spaces))
               for i in range(len(ts))]
    evaluations = span(columns)
    d = comb(m-1, 2)
    fibres = Counter({0: 2**d})
    for z in range(1, 2**m):
        # Compute all entries of the surviving plane directly from kernel vectors.
        planes = []
        for v in spaces.values():
            live = [x for x in v if x and not dot(z, x)]
            assert len(live) in (3, 7)
            planes.append(0 if len(live) == 7 else wedge(*live[:2], pairs))
        generators = []
        for i, (a, b) in enumerate(pairs):
            tensor = plucker(z, 1 << a, 1 << b, ts)
            assert evaluations[tensor] == sum(dot(p, 1 << i) << j for j, p in enumerate(planes))
            generators.append(tensor)
        row = span(independent(generators))
        assert len(row) == 2**d
        fibres.update(row)
    assert fibres.total() == 2**(m+d) and fibres[0] == 2**d+2**m-1
    assert all(v == (7 if k in spaces else 1) for k, v in fibres.items() if k)
    actual = Counter(evaluations[k].bit_count() for k in fibres)
    assert actual == words(m)
    assert 16*sum(evaluations[k].bit_count()*v for k, v in fibres.items()) == 7*len(spaces)*fibres.total()
    if m == 6:
        assert ((1 << ts.index((0, 1, 2))) ^ (1 << ts.index((3, 4, 5)))) not in fibres
    counts = xor_square([int(i in fibres) for i in range(len(evaluations))])
    hist = Counter()
    for word, count in zip(evaluations, counts):
        if count:
            hist[word.bit_count()] += count
    assert hist == distances(m)
    if m == 6:
        check_short(spaces, fibres, counts)
    print(m, "kernels", len(spaces), "words", len(fibres), "weights", sorted(actual.items()),
          "distances", sorted(hist.items()))


def raw_triples():
    from check_pfaffian_coefficients import counts
    from sage.all import ZZ
    fixed, q = (101, 181, 257, 281), 7
    for p in (*fixed, q):
        assert ZZ(p).is_prime(proof=True) and ZZ(p).kronecker(431) == -1
        assert p % 4 == (3 if p == q else 1)
    groups = [[3*a*b for a, b in combinations(fixed, 2)], [p*q for p in fixed],
              [prod(fixed)*q//p for p in fixed]]
    values = counts(set().union(*groups))
    old, row, bits = [[values[n] for n in group] for group in groups]
    assert old == [-24, 0, 8, 8, 0, -4] and all(x % 4 == 0 for x in old)
    assert row == [8, -6, -2, 2] and bits == [16, 0, 32, 8]
    assert sum(exact(x, 2)*exact(y, 8) for x, y in zip(row, bits)) % 2 == 1
    print("raw triples fail", old, row, bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1:] == ["--arithmetic"]:
        raw_triples()
    elif len(sys.argv) == 2:
        dimension = int(sys.argv[1])
        assert dimension >= 3
        print("weights", sorted(words(dimension).items()))
        print("distances", sorted(distances(dimension).items()))
    else:
        for dimension in range(3, 7):
            check(dimension)
