"""Finite exact check of the signed lattice count in Appendix A (no packages)."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm, prod


@cache
def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


@cache
def mu(n):
    return int(n == 1) - sum(mu(d) for d in divisors(n) if d < n)


def add(u, v, k=1):
    return tuple(i + k*j for i, j in zip(u, v))


def mul(u, k):
    return tuple(i*k for i in u)


def reduce_basis(u, v, form):
    while True:
        if form(v) < form(u):
            u, v = v, u
        a = form(u)
        b = form(add(u, v)) - a - form(v)
        if abs(b) <= a:
            assert a >= 1
            return u, v
        v = add(v, u, -((b+a)//(2*a)))


def basis(n, G, L):
    # A primitive residue can be lifted by adding multiples of n to one entry.
    if n == 1:
        return (1, 0), (0, 1)
    for x, y in product(range(n), repeat=2):
        if gcd(x, y, n) != 1 or L((x, y)) % n or G((x, y)) % n:
            continue
        if not y:
            y = n
        while gcd(x, y) != 1:
            x += n
        b = (-pow(x, -1, y)) % y
        return ((1 + x*b)//y, b), (x, y)
    return None


def lattices(n, G, L):
    change = basis(n, G, L)
    if change is None:
        return
    u, v = change
    # In this basis G = s*(a*s+c*t) and L = b*s modulo n.
    a, b = G(u), L(u)
    c = G(add(u, v)) - a - G(v)
    for d in divisors(n):
        mod = n//d
        for h, j in product(divisors(mod), divisors(n)):
            sign = mu(h)*mu(j)
            if not sign:
                continue
            # dh | s, n | b*s, mod | a*s+c*t, j | (s,t).
            step = lcm(d*h, n//gcd(b, n), j)
            period = lcm(step, mod//gcd(a, mod))
            index = gcd(step*a, mod)
            dy = lcm(j, index//gcd(index, c))
            dx = next(i for i in range(0, period, step) if (a*i+c*dy) % mod == 0)
            yield sign, mul(u, period), add(mul(u, dx), v, dy)


def check(d, xi, u, v, height):
    d1, d2, d3 = d
    delta = 4*prod(d)
    det = sum(xi[i]*(u[i-1]*v[i-2]-v[i-1]*u[i-2]) for i in range(3))
    assert abs(det) == 1

    def q(z):
        return d1*z[0]**2+d2*z[1]**2-d3*z[2]**2

    def lift(w):
        return add(mul(u, w[0]), v, w[1])

    def G(w):
        return q(lift(w))

    def L(w):
        return q(add(lift(w), xi)) - G(w)

    def image(w):
        return add(mul(lift(w), L(w)), xi, -G(w))

    assert q(xi) == 0 and G((L((0, 1)), -L((1, 0)))) == delta
    B = isqrt(height)
    counts = Counter()
    total = 0
    for n in divisors(delta):
        for sign, p, r in lattices(n, G, L):
            total += 1

            def form(w):
                z = image(w)
                assert q(z) == 0 and gcd(*z) % n == 0
                return abs(z[2])//n

            p, r = reduce_basis(p, r, form)
            # On the reduced ellipse |(s,t)|^2 <= 2B/(k*m^2).
            for k in divisors(n):
                if not mu(k):
                    continue
                for m in range(1, isqrt(B//k)+1):
                    if not mu(m) or gcd(m, n) != 1:
                        continue
                    radius = isqrt(2*B//(k*m*m))
                    for s, t in product(range(-radius, radius+1), repeat=2):
                        if not (s or t):
                            continue
                        w = add(mul(p, s), r, t)
                        h = form(w)
                        assert s*s+t*t <= 2*h
                        if d3*(k*m*m*h)**2 <= height:
                            counts[mul(w, m)] += sign*mu(k)*mu(m)
    # Compare every surviving pair, including tangent directions and axis points.
    images = Counter()
    for w, count in counts.items():
        if count:
            z = image(w)
            h = gcd(*z)
            assert count == gcd(*w) == 1 and delta % h == 0
            images[tuple(abs(i)//h for i in z)] += 1
    direct = Counter()
    for z in range(1, isqrt(height//d3)+1):
        for x in range(isqrt(d3*z*z//d1)+1):
            y = isqrt((d3*z*z-d1*x*x)//d2)
            if q((x, y, z)) == 0 and gcd(x, y, z) == 1:
                direct[x, y, z] = 8 if x*y else 4
    assert images == direct, (d, images-direct, direct-images)
    return total, sum(images.values())


if __name__ == "__main__":
    e, f = (1, 0, 0), (0, 1, 0)
    cases = [
        ((1, 1, 1), (0, 1, 1), e, f),
        ((1, 1, 1), (3, 4, 5), (1, 1, 1), (0, 0, 1)),
        ((1, 1, 125), (2, 11, 1), e, f),
        ((1, 1, 5), (1, 2, 1), e, add(f, e, 10**6)),
        ((2, 3, 5), (1, 1, 1), e, f),
        ((4, 4, 4), (1, 0, 1), e, f),
        ((1, 8, 9), (1, 1, 1), e, f),
        ((2, 8, 2), (1, 0, 1), e, f),
    ]
    results = [check(*case, h) for case in cases for h in (1, 125, 3125, 30000)]
    print(len(results), "exact comparisons,", sum(a for a, _ in results),
          "signed lattice terms,", sum(b for _, b in results), "surviving parameter pairs")
    v = Fraction(1, 7)
    assert min(v/2, Fraction(1, 2)-3*v) == Fraction(1, 14)
    delta = Fraction(1, 2)-Fraction(7, 15)
    assert delta == Fraction(1, 30) and delta/(1+2*delta) == Fraction(1, 32)
