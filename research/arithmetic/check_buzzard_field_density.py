"""Finite controls for QF4–QF6. CPython 3.12.3, python-flint 0.9.0."""
from collections import Counter
from math import inf

from check_buzzard_fields import (
    PHI3, PHI5, X, fourier_square, reduce_poly, require, slope_factor,
    valuation as v,
)


def hull(increments):
    """Integer endpoints, starting at cut zero. Join all collinear sides."""
    vertices = [(0, 0)]
    height = 0
    for j, value in enumerate(increments, 1):
        height += value
        while len(vertices) > 1:
            a, x = vertices[-2]
            b, y = vertices[-1]
            if (y-x)*(j-b) < (height-y)*(b-a):
                break
            vertices.pop()
        vertices.append((j, height))
    return [(a+1, b, (y-x)//(b-a))
            for (a, x), (b, y) in zip(vertices, vertices[1:])]


def polygon(K, e):
    """BC1 (1) by factorial digit sums, without the merger algorithm."""
    def fac(t):
        return t-t.bit_count()

    k = 4*K+2*e
    return hull(2*i+fac(k-8*i)+fac(k-8*i-3)+v(k-12*i-2)
                -fac(k-12*i)-fac(k-6*i-1) for i in range(1, (K-e)//3+1))


def predict(K, e, a, c):
    """Use BC1 (11) just before the last congruent depth of each block."""
    size = c-a+1
    if size == 1:
        return X+1
    p = v(K-a-c)
    # Scale the depths by size+1. All merger times have denominators <= size.
    scale = size+1

    def cap(h):
        return min(scale*v(K-h), scale*p-1)

    old = hull(scale*(4*i-1+e-(i-1+e)//2)
               + sum(cap(h) for h in range(2*i+1, 3*i+e))
               - sum(cap(h) for h in range((3*i-e)//2+1, 2*i))
               for i in range(a, c+1))
    if len(old) == 1:
        return reduce_poly((X+1)**size, 1)
    m = old[0][1]
    require(old[-1][0] == size-m+1, "reflection")
    prev = predict(K, e, a, a+m-1)
    new = sum(int(prev[i])*X**(m-i)*(X**2+1)**i for i in range(m+1))
    return reduce_poly((X+1)**(size-2*m)*new, 1)


def residuals():
    count = Counter()
    for k in range(12, 322, 2):
        K, e = k//4, k//2 % 2
        d = (K-e)//3
        if not d:
            continue
        T = fourier_square(k, d, k)
        coeffs = T.charpoly().coeffs()[::-1]
        for a, c, mu in polygon(K, e):
            heights = [v(x)-mu*j for j, x in enumerate(coeffs)]
            y = min(heights)
            support = [j for j, w in enumerate(heights) if w == y]
            require((support[0], support[-1]) == (a-1, c), (k, "vertices"))
            actual = sum(X**(c-j) for j in support)
            require(actual == predict(K, e, a, c), (k, a, c, "residual factor"))
            count[c-a+1] += 1
        if k == 94:
            require((5, 6, 23) in polygon(K, e), "shifted mean")
    print("Full Fourier blocks by size:", sorted(count.items()))


def ramified(g, phi):
    residue = reduce_poly(g, 1)
    for _ in range(2):
        quotient, rem = divmod(residue, phi)
        if reduce_poly(rem, 1):
            return False
        residue = reduce_poly(quotient, 1)
    return bool(reduce_poly(residue % phi, 1)) and min(
        map(v, (g % phi).coeffs()), default=inf) == 1


def third_ramified_step():
    """Half of the reflected prefix sums for r_3 at delta=1."""
    r = 9+2**19

    def fact(t):
        return t-t.bit_count()

    for h in (0, 32):
        total = 0
        ties = []
        for j in range((r+1)//2):
            span = r-2*j
            energy = (span+fact(h+3*r-3*j)-fact(h+3*j)
                      -fact(span)-fact(span-1))
            total += 2*r+1-energy
            require(total >= 0, (h, j, "prefix"))
            if not total:
                ties.append(j+1)
        require(ties == [2, 8, 10], (h, "third-step ties"))
    print("Both 524298-index reflected prefix tests passed")


def examples():
    # k, slope, left cut, right cut, residual factor, ramification index
    for k, s, l, r, phi, index in (
        (46, 6, 0, 2, X+1, 2), (52, 9, 1, 3, X+1, 2),
        (4286, 94, 20, 26, PHI5, 1), (4292, 97, 21, 27, PHI5, 1),
        (2097518, 182, 40, 50, PHI3, 2), (2097524, 185, 41, 51, PHI3, 2),
    ):
        g, size, _ = slope_factor(k, s, l, r, bits=4)
        require(reduce_poly(g, 1) == predict(k//4, k//2 % 2, l+1, r),
                (k, "translated reduction"))
        if index == 2:
            require(ramified(g, phi), (k, "ramified lift"))
        else:
            require(reduce_poly(g, 1) == reduce_poly(phi*(X+1)**2, 1), (k, "U4"))
        print(k, "slope", s, "prefix", size, "unit factor mod 16", g)
    require(not ramified(PHI3**2, PHI3), "exact repeat")
    require(not ramified(PHI3**2+4, PHI3), "wrong valuation")
    require(not ramified(PHI3**3+2, PHI3), "wrong multiplicity")


def absorptions():
    # n=1, delta=0, h0=0. Inspect each candidate against the final hull.
    counts = Counter()
    for e in (0, 1):
        for u in range(1, 1028, 2):
            K = 5-2*e+4*u
            d = (K-e)//3
            blocks = {a: c for a, c, _ in polygon(K, e)}
            lost = []
            for q, a in enumerate(range(2-e, d, 4)):
                if blocks.get(a) == a+1:
                    counts["survived"] += 1
                    continue
                lost.append(q)
                counts["absorbed"] += 1
                t = 2*a+1
                left, right = next((b, c) for b, c in blocks.items() if b <= a < c)
                diff = left+right-t
                require(v(diff) == 2 and v(K-left-right) >= 2+2*abs(diff),
                        (e, u, q, "deep congruence"))
            if u == 1027:
                require(lost == [1, 2, 129, 130, 257, 258], (e, u, lost))
    print("First family:", dict(counts))


if __name__ == "__main__":
    residuals()
    absorptions()
    third_ramified_step()
    examples()
