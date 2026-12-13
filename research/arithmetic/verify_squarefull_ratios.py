"""Exact finite checks for square-full ratios, multiplier types and local tests."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod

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


def radical(n):
    return prod(p for p, _ in valuations(n))


def check_least(q, d, y, cases):
    """Test support, cancellation and both divisor estimates using integer powers."""
    w, W = q[2], prod(y)
    L = radical(prod(q))
    H = d*d*w
    r = tuple(radical(d*d*t) for t in q)
    if L % d or W % d or W != lcm(*y) or prod(r) != d*d*L:
        raise AssertionError((q, d, W, L, r))
    for i, B in enumerate(r):
        if L % B or (L//B)**2 * (W//y[i]) > w*w:
            raise AssertionError((q, d, y, B))
    if L % W or L*L*W > w*w*H:
        raise AssertionError((q, d, W, L))
    low, middle, high = sorted(y)
    bounds = [(H, "height"), (X, "cutoff")]
    if H <= W*W <= X:
        bounds.append((W*W, "central"))
    for bound, name in bounds:
        if W**11 > bound**5:
            large = middle**11 >= bound
            cases[name + (" median" if large else " complement")] += 1
            cases[name + " with d>1"] += d > 1
            for i, t in enumerate(y):
                if t != middle:
                    continue
                B = r[i] if large else W // t
                if L % B or B**11 > bound**5:
                    raise AssertionError((q, d, y, bound, B))
                grid = B * (L//B)**4
                # G_4 < X^(-3/44), or G_4 <= X^(25/11) W^(-5).
                if large:
                    if grid**44 * bound**3 >= w**176:
                        raise AssertionError((q, d, y, B))
                elif (grid * W**5)**11 > bound**25 * w**44:
                    raise AssertionError((q, d, y, B))

        # Three factors at eta=1/240. Compare powers with common denominator 240.
        if W**240 <= bound**119:
            continue
        if W**240 >= bound**121 or middle**240 < bound**57:
            for i, B in enumerate(r):
                if y[i] == middle and (B**240 > bound**119 or
                                      (B * (L//B)**3)**240 * bound > w**720):
                    raise AssertionError((q, d, y, B))
            cases[name + " three median"] += 1
            continue
        if low**240 > bound**7 or high**240 > bound**64:
            raise AssertionError((q, d, y, bound))
        interval = [B for B, _ in divisors(L) if bound**91 <= B**240 <= bound**119]
        if interval:
            for B in interval:
                if (B * (L//B)**3)**480 * bound > w**1440:
                    raise AssertionError((q, d, y, B))
            cases[name + " three divisor"] += 1
        else:
            primes = [p for p, _ in valuations(W)]
            small = prod(p for p in primes if p**240 <= bound**27)
            if small**240 >= bound**2 or sum(p**240 > bound**27 for p in primes) > 4:
                raise AssertionError((q, d, y, bound, primes))
            cases[name + " three remaining"] += 1


def check_scaling(g, d, k, e, y, new_y, height, cases):
    """Compare with the observed triple, including both gcd cutoffs."""
    W, ell = prod(y), lcm(*new_y)
    b = e // gcd(e, d)
    if (W*b) % ell or (k*k*ell**3) % g or g % (k*k):
        raise AssertionError((g, d, k, e, y, new_y))
    simple = squarefree(prod(new_y))
    if simple != (isqrt(g)**2 == g) or (k == 1 and simple) != (g == d*d):
        raise AssertionError((g, d, k, e, new_y))
    cases["overlap"] += gcd(W, b) > 1
    if k == 1 and max(new_y)**7 > X:
        cases["tail"] += 1
        cases["tail with f>1"] += gcd(e, d) > 1
        cases["tail with b^7>X"] += b**7 > X
        if (W*b)**7 <= X or height*b**3 > X:
            raise AssertionError((g, d, k, e, new_y, height))
    for cutoff in {1, X, max(1, g-1), g, k*k, min(X, k*k*ell**3)}:
        if not (k*k*ell**3 <= cutoff) <= (g <= cutoff) <= (k*k <= cutoff):
            raise AssertionError((g, k, ell, cutoff))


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

    local, cases = Counter(), Counter()
    for (u, w), group in groups.items():
        d = prod(p for p, power in valuations(u*(w-u)*w) if power == 1)
        if min(group) != d*d:
            raise AssertionError((u, w, d, min(group)))
        y = group[d*d][1]
        height = d*d*w
        if not squarefree(prod(y)) or prod(y) % d:
            raise AssertionError((y, d))
        check_least((u, w-u, w), d, y, cases)
        if height <= LOCAL_HEIGHT:
            local[y, d] += 1
        predicted = []
        for m, k, e in multipliers(d, X // height):
            new_y = tuple(t*e // gcd(t, e)**2 for t in y)
            g = d*d*m
            predicted.append((g, (k, new_y)))
            if group.get(g) != (k, new_y):
                raise AssertionError((u, w, g, k, new_y))
            check_scaling(g, d, k, e, y, new_y, height, cases)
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
    print("Radical, divisor, multiplier and gcd checks:", dict(sorted(cases.items())))
    print(f"X={LOCAL_HEIGHT}: {checked} exact event counts match for y_i <= {max(Y)}")


if __name__ == "__main__":
    main()
