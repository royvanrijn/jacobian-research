"""Finite algebra checks for the 431 linear 16-Selmer threshold. Python 3."""
from fractions import Fraction
from itertools import combinations
from math import comb, prod


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def masks(n, t):
    for j in range(1, t + 1):
        for pos in combinations(range(n), j):
            yield sum(1 << i for i in pos)


def evaluate(x, monomials):
    return sum(1 << j for j, mask in enumerate(monomials) if x & mask == mask)


def fibres():
    # Q of rank 10, and variants with a radical and a linear term.
    count = 0
    n = 11
    terms = [0, *masks(n, 3)]
    ev = [evaluate(x, terms) for x in range(1 << n)]
    for mod in (0, 1, 1024, 1027):
        zero = [x for x in range(1 << n)
                if (((x & (x >> 1) & 341).bit_count()
                     + (mod & x).bit_count()) % 2 == 0)]
        total = rank(ev[x] for x in zero)
        for J in (3, 5, 6, 1025, 7, 21, 1027, 1029):
            inside = [x for x in zero if x & J == J]
            outside = [ev[x] for x in zero if x & J != J]
            low = [0, *masks(n, 3 - J.bit_count())]
            assert total - rank(outside) == rank(evaluate(x, low) for x in inside)
            # Replace even lists on the fibre by another pair with the same sum.
            if J.bit_count() == 2:
                for u in (8, 24, 128, 256):
                    pairs = [ev[x] ^ ev[x ^ u] for x in inside if x ^ u in inside]
                    if u == 8 and J & 4:
                        assert not pairs
                    else:
                        assert len(pairs) > 2
                        assert rank(outside + pairs) == rank(outside) + 1
            count += 1
    return count


def subspaces(n, d):
    spaces = {frozenset([0])}
    for _ in range(d):
        spaces = {S | {x ^ y for y in S} for S in spaces
                  for x in range(1 << n) if x not in S}
    return sorted(spaces, key=sorted)


def m(t, d):
    return sum(comb(d, j) for j in range(1, t + 1))


def g(d):
    return m(2, d) + m(3, d)


def overlaps():
    n, d = 7, 3
    spaces = subspaces(n, d)
    first, second = frozenset(range(8)), frozenset(x << d for x in range(8))
    U = {x ^ y for x in first for y in second}
    rows = {t: [evaluate(x, list(masks(n, t))) for x in range(1 << n)]
            for t in (2, 3)}
    cases = strict = 0
    for W in spaces:
        a, b, c = ((len(W & S).bit_length() - 1) for S in (U, first, second))
        for t in (2, 3):
            loss = 3*m(t, d) - rank(rows[t][x] for x in W | first | second)
            bound = a + m(t, b) - b + m(t, c) - c
            assert loss <= bound
            strict += loss < bound
        cases += 1
    return cases, strict


def short_words():
    # With one small bit and five tail bits, enumerate all
    # cubic-dual functionals on each 3-space (including a word supported on that bit).
    n = 6
    terms = list(masks(n, 3))
    rows = [evaluate(x, terms) for x in range(1 << n)]
    triples = sum(1 << i for i, t in enumerate(terms) if t & 1 == 0 and t.bit_count() == 3)
    count = 0
    for U in subspaces(n, 3):
        L = 0
        for x in U:
            if (x >> 1).bit_count() <= 2:
                L |= x
        span = [0]
        for x in U - {0}:
            span += [v ^ rows[x] for v in span]
        assert len(set(span)) == 128
        for v in span:
            if v & triples:
                continue
            for i, term in enumerate(terms):
                if term & 1 == 0 and term.bit_count() == 2 and term & ~L:
                    assert not (v >> i) & 1
            if L == 0:
                assert v == 0
            count += 1
    return count


def gaussian(n, d):
    if not 0 <= d <= n:
        return 0
    return prod(2**n - 2**i for i in range(d)) // prod(2**d - 2**i for i in range(d))


def moments(n, d):
    size = gaussian(n, d)
    parts = [gaussian(d, a)*gaussian(n-d, d-a)*2**((d-a)**2) for a in range(d+1)]
    assert sum(parts) == size and d*(n-d) == g(d)
    return Fraction(size, 2**g(d)), Fraction(sum(p*2**g(a) for a, p in enumerate(parts[:-1])), size)


if __name__ == "__main__":
    print("fibre tests", fibres(), "third spaces", overlaps(), "short-word tests", short_words())
    print("n d mean relative_second_factorial_moment (uniform model)")
    for n, d in ((10, 4), (13, 5), (20, 7), (24, 8), (33, 10), (38, 11), (55, 14), (90, 19)):
        a, b = moments(n, d)
        print(n, d, f"{float(a):.9f}", f"{float(b):.9f}")
