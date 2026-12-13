"""Exact finite checks for square-full ratios, multiplier types and local tests."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, prod

from verify_squarefull_triple_inversion import X as LOCAL_HEIGHT, Y, primitive

X = 10**6


def valuations(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            power = 0
            while n % p == 0:
                n //= p
                power += 1
            yield p, power
        p += 1
    if n > 1:
        yield n, 1


def squarefree(n):
    return all(power == 1 for _, power in valuations(n))


def divisors(n):
    """Divisors of squarefree n with their Möbius weights."""
    primes = [p for p, _ in valuations(n)]
    for size in range(len(primes) + 1):
        for subset in combinations(primes, size):
            yield prod(subset), (-1)**size


def entries():
    result = {}
    y = 1
    while y**3 <= X:
        if squarefree(y):
            for x in range(1, isqrt(X // y**3) + 1):
                result[x*x*y**3] = (x, y)
        y += 1
    return result


def multipliers(d, bound):
    # e = f*b with f | d and (b,d) = 1, hence h_d(e) = f*b^3.
    for f, _ in divisors(d):
        b = 1
        while f*b**3 <= bound:
            if gcd(b, d) == 1 and squarefree(b):
                h = f*b**3
                for k in range(1, isqrt(bound // h) + 1):
                    yield k*k*h, k, f*b
            b += 1


def inversion(y, d):
    w = prod(y)
    total = 0
    for j, mu_j in divisors(w):
        for extra, mu_extra in divisors(w // d):
            k = d*extra
            reduced = k // gcd(k, j)
            coeff = tuple(t**3 // gcd(t, reduced)**2 for t in y)
            for ell in range(1, isqrt(LOCAL_HEIGHT) // (j*reduced) + 1):
                part = ell
                while (common := gcd(part, w)) > 1:
                    part //= common
                if part == 1:
                    height = LOCAL_HEIGHT // (j*reduced*ell)**2
                    total += mu_j * mu_extra * primitive(coeff, height)
    return total


def main():
    # Direct addition first. Index a ratio by its reduced numerator and denominator.
    data = entries()
    groups = defaultdict(dict)
    roots = coprime = squares = 0
    for a in data:
        for b in data:
            c = a+b
            if c not in data:
                continue
            g = gcd(a, b)
            x, y = zip(data[a], data[b], data[c])
            k = gcd(*x)
            roots += k == 1
            coprime += g == 1
            squares += isqrt(g)**2 == g
            groups[a//g, c//g][g] = (k, y)

    local = Counter()
    for (u, w), group in groups.items():
        d = prod(p for p, power in valuations(u*(w-u)*w) if power == 1)
        if min(group) != d*d:
            raise AssertionError((u, w, d, min(group)))
        y = group[d*d][1]
        height = d*d*w
        if not squarefree(prod(y)) or prod(y) % d:
            raise AssertionError((y, d))
        if height <= LOCAL_HEIGHT:
            local[y, d] += 1
        predicted = []
        for m, k, e in multipliers(d, X // height):
            new_y = tuple(t*e // gcd(t, e)**2 for t in y)
            predicted.append((d*d*m, (k, new_y)))
        if sorted(predicted) != sorted(group.items()):
            raise AssertionError((u, w, d, predicted, group))

    checked = 0
    for y in product(Y, repeat=3):
        if squarefree(prod(y)):
            for d, _ in divisors(prod(y)):
                count = inversion(y, d)
                if count != local[y, d]:
                    raise AssertionError((y, d, count, local[y, d]))
                checked += 1

    totals = (sum(map(len, groups.values())), roots, coprime, squares,
              len(groups), sum(len(group) == 1 for group in groups.values()))
    if totals != (30105, 8661, 1910, 17105, 4279, 2096):
        raise AssertionError(totals)
    print(f"X={X}: all, primitive roots, primitive entries, square gcd, ratios, singletons")
    print(totals)
    print("All least representatives, multipliers, root gcds and cube factors match")
    print(f"X={LOCAL_HEIGHT}: {checked} exact event counts match for y_i <= {max(Y)}")


if __name__ == "__main__":
    main()
