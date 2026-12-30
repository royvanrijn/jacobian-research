"""Exact three-place pair traces for M35, CPython 3.12.3, python-flint 0.9.0."""

from itertools import combinations, product
from math import prod

from flint import fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx

from check_maeda_projectors import hecke, require, valuation


D, K = 32, 388
SIZES = (2, 4, 8, 16)
PRIMES = (751, 1543)
DIGITS = 19


def partitions(d, b):
    """Two equal Frobenius cycles, numbered from 0 and d/2."""
    n, q = d//2, d//b
    yield [list(range(a+i, a+n, q//2)) for a in (0, n) for i in range(q//2)]
    for shift in range(q):
        yield [list(range(i, n, q))+list(range(n+(i+shift) % q, d, q))
               for i in range(q)]


def unramified(coeff, p):
    """Hensel lift both Frobenius orbits in one unramified ring."""
    require(fmpz(p).is_prime(), "prime")
    n = D//2
    field = fmpz_mod_poly_ctx(p)
    x, f = field.gen(), field(coeff)
    lead, factors = f.factor()
    require(lead == 1 and len(factors) == 2 and
            all(u == 1 and g.degree() == n for g, u in factors), "factor type")
    g, other = (t for t, _ in factors)
    require(g*other == f and g != other, "squarefree factorization")
    for t in (g, other):
        require(x.pow_mod(p**n, t) == x and
                t.gcd(x.pow_mod(p**(n//2), t)-x) == 1, "irreducible degree 16")
    extension = fq_default_ctx(modulus=g, var="a")
    second = fq_default_poly_ctx(extension)(list(map(int, other.coeffs()))).roots()
    y = field(list(map(int, second[0][0].to_list())))
    ring = fmpz_mod_poly_ctx(p**DIGITS)
    G, F = ring(list(map(int, g.coeffs()))), ring(coeff)

    def lift(a):
        u = ring(list(map(int, a.coeffs())))
        inverse = f.derivative().compose_mod(a, g).inverse_mod(g)
        inv = ring(list(map(int, inverse.coeffs())))
        precision = 1
        while precision < DIGITS:
            u = (u-inv*F.compose_mod(u, G)) % G
            inv = inv*(2-inv*F.derivative().compose_mod(u, G)) % G
            precision *= 2
        require(F.compose_mod(u, G) == 0 and
                field([int(z) % p for z in u.coeffs()]) == a, "lift")
        return u

    roots, seen = [], set()
    for start in (x, y):
        a = start
        for _ in range(n):
            require(f.compose_mod(a, g) == 0, "residual root")
            seen.add(tuple(map(int, a.coeffs())))
            roots.append(lift(a))
            a = a.pow_mod(p, g)
        require(a == start, "cycle")
    require(len(seen) == D, "distinct reductions")
    require(F.compose_mod(roots[0]+p, G) != 0, "corrupted lift")
    return G, roots


def odd_lists(coeff, p):
    G, roots = unramified(coeff, p)
    out = {}
    for b in SIZES:
        out[b] = []
        for blocks in partitions(D, b):
            require(all(len(t) == b for t in blocks) and
                    sorted(sum(blocks, [])) == list(range(D)), "partition")
            z = sum(roots[i]*roots[j] for t in blocks for i, j in combinations(t, 2)) % G
            require(z.degree() <= 0, "base ring")
            out[b].append(int(z[0]))
        require(len(set(out[b])) == D//b+1, "distinct local traces")
    return out


def binary_lists(e, h):
    """Only slopes 3, 9 and 17 can contribute at these precisions."""
    require(h in (21, 22), "precision")
    require([valuation(a) for a in e[:7]] == [0, 3, 12, 21, 38, 55, 82],
            "first coefficient heights")
    modulus = 2**h
    u = (e[3]//8)*pow(e[1]//8, -1, modulus) % modulus
    require(valuation(u) == 18, "pair product")
    z = (e[4] >> 18)*pow(u >> 18, -1, modulus) % modulus
    w = (e[2]-u-z) % modulus
    require(valuation(z) == 20 and valuation(w) == 12, "two stars")
    out = {}
    for b in SIZES:
        entries = set()
        for together, first, second in product((0, 1), repeat=3):
            if first > together or 2+2*(first+second) > b:
                continue
            if b == 16 and not together:
                continue
            entries.add((together*u+first*w+second*z) % modulus)
        out[b] = sorted(entries)
    require([len(out[b]) for b in SIZES] == [2, 5, 6, 4], "dyadic sizes")
    return out


def representative(residues, mods, lower):
    """Least simultaneous lift at or above lower."""
    H = prod(mods)
    x = sum(a*(H//n)*pow(H//n, -1, n) for a, n in zip(residues, mods, strict=True))
    return lower+(x-lower) % H


def sieve(e, odd, h):
    binary = binary_lists(e, h)
    mods = (2**h, *(p**DIGITS for p in PRIMES))
    total, squares = e[1], e[1]**2-2*e[2]
    hits, counts = [], []
    for b in SIZES:
        q = D//b
        lower = -((q*squares-total**2)//(2*q))
        upper = (b-1)*squares//2
        require(prod(mods)//min(mods) <= upper-lower+1 < prod(mods), "deletion test")
        count = 0
        for residues in product(binary[b], *(table[b] for table in odd)):
            count += 1
            x = representative(residues, mods, lower)
            require(all(x % n == a for a, n in zip(residues, mods, strict=True)), "CRT")
            if x <= upper:
                hits.append((b, residues[0], x))
        counts.append(count)
    require(counts == [578, 405, 150, 36], "coverage")
    print(f"h={h} tuples={sum(counts)} hits={sorted(hits)}")
    return sorted(hits)


def controls():
    def all_partitions(points, b):
        if not points:
            yield frozenset()
            return
        i = min(points)
        for tail in combinations(points-{i}, b-1):
            t = frozenset((i, *tail))
            for rest in all_partitions(points-t, b):
                yield rest | {t}

    def rotate(blocks):
        return frozenset(frozenset(4*(i//4)+(i+1) % 4 for i in t) for t in blocks)

    for b in (2, 4):
        actual = {t for t in all_partitions(set(range(8)), b) if rotate(t) == t}
        predicted = {frozenset(map(frozenset, t)) for t in partitions(8, b)}
        require(actual == predicted and len(actual) == 8//b+1, "small two-cycle test")
    for x in range(-20, 21):
        for lo in range(-19, 20):
            y = representative((x % 4, x % 5), (4, 5), lo)
            require(y == next(i for i in range(lo, lo+20) if (i-x) % 20 == 0), "endpoints")


if __name__ == "__main__":
    controls()
    T = hecke(K, [2])[2]
    coefficients = list(map(int, T.charpoly().coeffs()))
    e = [(-1)**i*a for i, a in enumerate(reversed(coefficients))]
    require(e[1] == sum(T.entries()[::D+1]) and
            e[1]**2-2*e[2] == sum((T*T).entries()[::D+1]), "two trace identities")
    lists = [odd_lists(coefficients, p) for p in PRIMES]
    hits = sieve(e, lists, 21)
    require([(b, z) for b, z, _ in hits] == [(2, 0), (8, 659456)], "one digit short")
    require(not sieve(e, lists, 22), "simultaneous exclusion")
