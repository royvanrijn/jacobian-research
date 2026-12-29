"""Exact tests for three-term near zeros. Run from the repository root."""
from math import comb, factorial, prod

from flint import arb, ctx, fmpq, fmpq_poly, fmpz_poly

X = fmpz_poly([0, 1])
INDICES = [(i, m-k-i, k) for m in (2, 3, 4)
           for k in range(m+1) for i in range(m-k+1)]
BASE = {(i, j, k): fmpq(factorial(10*m-2*k), factorial(10*m))
        for i, j, k in INDICES for m in [i+j+k]}


def require(condition):
    if not condition:
        raise AssertionError("certificate failed")


def pair(h, g, i, j, k):
    n, d = (i+j+k)*h, g*abs(i-j)
    return fmpq(prod(n+l+1 for l in range(d)), prod(n-l for l in range(d)))


def coefficients(w):
    """Use increasing t-powers. Each input is a joint moment before multinomials."""
    def moment(a, b):
        # (U + V + tW)^a (U - V)^b
        return [comb(a, k)*sum(comb(a-k, i)*comb(b, j)*(-1)**(b-j)
                               * w[i+j, a-k-i+b-j, k]
                               for i in range(a-k+1) for j in range(b+1))
                for k in range(a+1)]

    def mul(a, b):
        return [sum(a[i]*b[j] for i in range(len(a)) for j in range(len(b))
                    if i+j == k) for k in range(len(a)+len(b)-1)]

    v, = moment(0, 2)
    u, = moment(0, 4)
    s = moment(2, 0)
    c = [v*a-3*b for a, b in zip(moment(3, 0), mul(s, moment(1, 2)))]
    d = [v*v*a-6*v*b+u*z for a, b, z in
         zip(moment(4, 0), mul(s, moment(2, 2)), mul(s, s))]
    return v, s, c, d


def sylvester(c, d):
    """Fixed degrees, including infinity. Fraction-free elimination in Z[X]."""
    r = [[0]*i+a+[0]*(n-1-i) for a, n in [(c, 4), (d, 3)] for i in range(n)]
    previous = X**0
    for j in range(6):
        pivot = r[j][j]
        require(pivot != 0)
        for k in range(j+1, 7):
            for i in range(j+1, 7):
                value = pivot*r[k][i]-r[j][i]*r[k][j]
                r[k][i], rem = divmod(value, previous)
                require(rem == 0)
        previous = pivot
    return r[-1][-1]


def integral(w):
    out = {}
    for m in (2, 3, 4):
        keys = [k for k in w if sum(k) == m]
        values = fmpq_poly([w[k] for k in keys]).numer()
        scale = values.content()
        out.update((k, values[j]//scale) for j, k in enumerate(keys))
    return out


def variations(p):
    signs = [a > 0 for a in p if a]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def next_height(w, g):
    # h = X + g. Clear the common denominator for each order separately.
    entries = {}
    for (i, j, k), a in integral(w).items():
        m, d = i+j+k, g*abs(i-j)
        n = m*(X+g)
        entries[i, j, k] = a*prod(n+l+1 for l in range(d))*prod(
            n-l for l in range(d, m*g))
    _, _, cubic, quartic = coefficients(entries)
    p = sylvester(cubic, quartic)
    require(p[0] > 0 and p.leading_coefficient() < 0 and variations(p) == 1)
    if w == BASE and g == 1:
        require(p(fmpq(79999, 10000)) > 0 > p(fmpq(799999, 100000)))
        interval = arb("7.999945 +/- 0.000045")
        for i in [0, 3]:
            require(evaluate(cubic[i].coeffs(), interval) < 0)
    lo, hi = 0, 1
    while p(hi) > 0:
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if p(mid) > 0:
            lo = mid
        else:
            hi = mid
    require(p(lo) > 0 > p(hi))
    return hi+g


def evaluate(p, x):
    s = 0
    for a in reversed(p):
        s = x*s+a
    return s


def check_point(w, places):
    v, s, c, d = coefficients(w)
    cubic, quartic = fmpq_poly(c), fmpq_poly(d)
    require(v > 0 and cubic.degree() == 3 and cubic.gcd(quartic).degree() == 0)
    a, b = fmpq(-672), fmpq(-671)
    require(cubic(a) < 0 < cubic(b))
    require(evaluate(cubic.derivative().coeffs(), arb("-671.5 +/- 0.5")) > 0)
    for _ in range(4*places+110):
        mid = (a+b)/2
        if cubic(mid) < 0:
            a = mid
        else:
            b = mid
    # Mean value bounds on the full starting interval.
    def bounds(p, scale):
        error = (b-a)*sum(j*abs(u)*672**(j-1) for j, u in enumerate(p) if j)
        y = evaluate(p, a)
        return (y-error)/scale, (y+error)/scale

    low, high = bounds(s, v)
    require(1 < low < high < 3)
    low, high = bounds(d, v*v)
    require(1 < low*10**places < high*10**places < 10)
    if places == 207:
        require(high*10**places < 2)
    normalized = arb((low+high)/2, (high-low)/2)/w[4, 0, 0]
    if places == 207:
        require(6 < normalized*10**208 < 7)
    print("exponent", places, "fourth / pure U", normalized.str(10))


def greedy():
    w = BASE
    for places in (6, 12, 25, 51, 103, 207):
        h = next_height(w, 1)
        print("height", h)
        w = {k: a*pair(h, 1, *k) for k, a in w.items()}
        check_point(w, places)
        if places == 6:
            # Direct factorial expansion for the small three-variable support.
            require(h == 9)
            for (i, j, k), a in w.items():
                m = i+j+k
                actual = factorial(10*i+8*j+9*k)*factorial(8*i+10*j+9*k)
                actual *= factorial(10*m-2*k)
                require(a*factorial(9*m)**2*factorial(10*m) == actual)
    print("next bracket ends at", next_height(w, 1))


def marked(w, test=False):
    cuts = (11, 13, 25, 27, 35, 37)

    def number(i, j, k):
        return fmpq(48*i+8*j, i+j+k)

    for alpha, key in zip(cuts[::2], [(1, 0, 3), (2, 1, 1), (3, 0, 1)]):
        require([v for v in INDICES if alpha <= number(*v) <= alpha+2] == [key])
        require(number(*key) == alpha+1)

    # Reference moments normalized by W^m, at the common local poles.
    table = {}
    for i, j, k in INDICES:
        m = i+j+k
        factor = prod(abs(1-number(a, b, k)/r) for r in cuts
                      for a, b in [(i, j), (j, i)])
        table[i, j, k] = w[i, j, k]*factor*fmpq(factorial(10*m), factorial(8*m))
    for i, j, k in [(3, 0, 1), (2, 1, 1), (1, 0, 3)]:
        table[i, j, k] = table[j, i, k] = 0
    v, s, c, d = coefficients(table)
    require(v > 0 and c[0] < 0 < c[3] and s[1] > 0)
    # Choose the linear multiple of C matching the outer terms of D.
    a, b = d[0]/c[0], d[4]/c[3]
    r = [a*c[j]+b*c[j-1]-d[j] for j in (1, 2, 3)]
    k = r[1]/s[1]
    l = (r[0]-k*s[0])/(8*v*v)
    u = k/(24*v)
    targets = [(l-3*u)/4, (l+u)/4, (r[2]-k*s[2])/(8*v*v)]
    require(all(x > 0 for x in targets))
    if test:
        for (i, j, k), value in zip([(3, 0, 1), (2, 1, 1), (1, 0, 3)], targets):
            table[i, j, k] = table[j, i, k] = value
        _, _, c, d = coefficients(table)
        require(fmpq_poly(d) == fmpq_poly([a, b])*fmpq_poly(c))


def check_cuts():
    # Evaluate the finite factorial ratios before taking local limits.
    for cut in (11, 13, 25, 27, 35, 37):
        n = 210**24
        a = n*n+6*n-cut
        b = n*n+35*n+cut-48
        for i, j, k in INDICES:
            m, z = i+j+k, 48*i+8*j
            actual = fmpq(prod(m*a+l+1 for l in range(z)),
                          prod(m*(b+48)-l for l in range(z)))
            target = abs(1-fmpq(z, m*cut))
            if z > m*cut:
                target *= fmpq(6, 35)
            error = actual-target
            require(error.numerator % 210**12 == 0 and abs(actual-1) < fmpq(1, 10**40))


def limiting():
    w = integral(BASE)
    diagonal = {k: a*X**0 if k[0] == sum(k) or k[1] == sum(k)
                else a*X**(sum(k)-2) if k[2] == sum(k) else 0*X
                for k, a in w.items()}
    p = sylvester(*coefficients(diagonal)[2:])
    require(p.degree() == 6 and p[0] > 0 and all(a >= 0 for a in p))

    def gaussian(table, q):
        return {(i, j, k): a*q**(12*(i-j)**2//(i+j+k))
                for (i, j, k), a in table.items()}

    p = sylvester(*coefficients(gaussian(w, X))[2:])
    y = p(X+1)
    require(p.degree() == 384 and variations(y) == 1)
    require(all(y[i] == 0 for i in range(10)) and y[10] < 0)
    lo, hi = fmpq(1009785, 10**6), fmpq(1009786, 10**6)
    require(p(lo) < 0 < p(hi))
    for q, sign in [(lo, 1), (hi, -1)]:
        marked(gaussian(BASE, q), test=True)
        v, s, c, d = coefficients(gaussian(BASE, q))
        a, b = fmpq(-680), fmpq(-670)
        for _ in range(65):
            mid = (a+b)/2
            if evaluate(c, mid) < 0:
                a = mid
            else:
                b = mid
        require(evaluate(c, a) < 0 < evaluate(c, b))
        error = (b-a)*sum(j*abs(u)*680**(j-1) for j, u in enumerate(d) if j)
        require(sign*evaluate(d, a) > error)
    for j in range(64):
        q = arb(lo+(hi-lo)*fmpq(2*j+1, 128), (hi-lo)/128)
        w = gaussian(BASE, q)
        v, s, c, d = coefficients(w)
        require(v > 0 and evaluate(c, -680) < 0 < evaluate(c, -670))
        deriv = [i*c[i] for i in range(1, 4)]
        for t in range(-680, -670):
            z = arb(t+0.5, 0.5)
            require(evaluate(deriv, z) > 0 and evaluate(s, z) > 0)
        marked(w)


if __name__ == "__main__":
    ctx.prec = 192
    # Known common root 1, followed by a constant perturbation.
    c = [n*X**0 for n in (-1, 0, 0, 1)]
    d = [n*X**0 for n in (-1, 0, 0, 0, 1)]
    require(sylvester(c, d) == 0)
    d[0] += 3
    require(sylvester(c, d) != 0)
    check_cuts()
    limiting()
    print("limiting and local tests passed")
    print("upper adjacent heights", [next_height(BASE, g) for g in range(1, 17)])
    greedy()
