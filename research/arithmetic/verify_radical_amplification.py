"""Finite controls for the written radical and quadratic spacing arguments."""
from itertools import permutations, product
from math import gcd, prod


def factors(n):
    assert n > 0
    p = 2
    while p*p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                e += 1
                n //= p
            yield p, e
        p += 1
    if n > 1:
        yield n, 1


def rad(n):
    return prod(p for p, _ in factors(n))


def full(n, k):
    return all(e >= k for _, e in factors(n))


def chain():
    rows = [(a, w) for a in range(1, 10) for w in range(1, 10)
            if gcd(a, w) == 1 and a != w]
    size = loss = vanished = 0
    for block in product(rows, repeat=3):
        a, w = zip(*block)
        h = prod(map(max, a, w))
        p = [prod(a[:i])*prod(w[i:]) for i in range(4)]
        t = [-p[0], *(x-y for x, y in zip(p, p[1:])), p[-1]]
        g = gcd(*t)
        assert not sum(t) and all(t) and g == gcd(*p)
        assert (g == 1) == all(gcd(a[i], w[j]) == 1
                               for j in range(3) for i in range(j))
        assert all((-sum(t[:i+2]))*w[i] == (-sum(t[:i+1]))*a[i]
                   for i in range(3))
        if all(x < y for x, y in block) or all(x > y for x, y in block):
            assert max(map(abs, t)) == h
        l = rad(prod(x*y*abs(x-y) for x, y in block))
        r = rad(abs(prod(t))//g**5)
        assert l % r == 0 and g % (l//r) == 0
        size += 1
        loss += g > 1
        vanished += l > r
    assert 0 < vanished < loss
    return size, loss, vanished


def weights():
    counts = [0, 0, 0]
    slices = {}
    for u, v, p, q in product(range(1, 13), range(1, 13),
                              [i for i in range(1, 201) if full(i, 2)],
                              [i for i in range(1, 201) if full(i, 3)]):
        g = gcd(u*p, v*q)
        a, b = u*p//g, v*q//g
        c, d = u//gcd(u, g), v//gcd(v, g)
        x, y = a//c, b//d
        assert c*x == a and d*y == b and gcd(x, y) == 1
        r = gcd(rad(g), rad(x*y))
        assert r == gcd(r, x)*gcd(r, y)
        for n in (a+b, abs(a-b)):
            if not n:
                continue
            h = max(a, b, n)
            l = rad(a*b*n)
            cover = rad(n*c*d*r)
            assert l % cover == 0
            assert cover**6*(l//cover)**42 <= h**41
            if gcd(u, v) == 1:
                for prime, e in factors(n*g):
                    state = (dict(factors(g)).get(prime, 0), r % prime == 0)
                    assert not state[1] or state[0] == e
                    if e == 1:
                        forced = u*v % prime == 0
                        assert state == (int(forced), forced)
                    key = (u, v, prime, e)
                    slices.setdefault(key, set()).add(state)
                    assert len(slices[key]) <= (1 if e == 1 else e+1)
            counts[0] += 1
            counts[1] += r != 1
            counts[2] += n == 1
    assert min(counts) > 0
    return tuple(counts)


def norm():
    # Build least representatives directly from primitive q, without a
    # height filter on W. Test the reduced norm before ideal factorization.
    size = repaired = even = 0
    for w in range(2, 201):
        for u in range(1, w):
            if gcd(u, w) != 1:
                continue
            data = []
            for n in (u, w-u, w):
                d = prod(p for p, e in factors(n) if e == 1)
                b = prod(p for p, e in factors(n) if e >= 3 and e % 2)
                r = prod(p**((e-3*(e % 2))//2) for p, e in factors(n) if e >= 2)
                assert n == d*b**3*r*r
                data.append((n, d, b, r))
            for i, j, k in permutations(range(3)):
                x, d1, b1, r1 = data[i]
                y, d2, b2, r2 = data[j]
                z, d3, b3, r3 = data[k]
                s, t = d1*b1, d2*b2
                if s*t == 1:
                    continue
                sign = 1 if x+y == z else -1
                tau = 1 if x+sign*y == z else -1
                D, e = -sign*s*t, gcd(2, b3)
                M = s*e**3*d3*r3**2
                assert (d1*b1*b1*r1)**2 - D*(b2*r2)**2 == tau*M*(b3//e)**3
                assert gcd(b3//e, 2*s*t*r1*r2) == 1
                size += 1
                repaired += d1*d2*d3 > 1
                even += e == 2
    for D in (-5, 5):
        for a in (22, 24):
            r1, r2, b3 = a*(a*a+75*D), 3*a*a+25*D, a*a-25*D
            assert rad(b3) == b3 and gcd(r1, 5*r2) == 1
            assert r1*r1-D*25*r2*r2 == b3**3
        j = 2*5*(24-22)
        assert j == 20 and j % 5 == 0
    assert min(size, repaired, even) > 0
    return size, repaired, even


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("chains, nontrivial content, support loss", chain())
    print("mixed, nontrivial R, reduced target one", weights())
    print("norms, nontrivial repair, even b3", norm())
