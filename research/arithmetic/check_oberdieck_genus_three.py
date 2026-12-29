"""Exact coefficient test for the genus-three quotient series on A_6.

Fourier test through degree five, using the geometry in OBERDIECK_GENUS_THREE.md.
The modular prediction sees degrees 0 to 3 only. Also test selected source multiplicities by
Hermite forms, without the density formula. Standard library.
"""

from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod

from check_hodge_pairing import gamma, prime_degrees, socle

N = 5


def check(condition, witness):
    if not condition:
        raise ArithmeticError(witness)


def divisors(n):
    return [i for i in range(1, n + 1) if n % i == 0]


def sigma(n, k):
    return sum(i**k for i in divisors(n))


def primes(n):
    return [p for p in divisors(n) if len(divisors(p)) == 2]


def mobius(n):
    return 0 if any(n % p**2 == 0 for p in primes(n)) else (-1)**len(primes(n))


def phi(degrees):
    """Degree of the full-kernel-level principalization map, IL Prop. 26."""
    return prod(degrees)**(2*len(degrees)+1) * prod(
        1 - Q(1, p**(2*j)) for j, d in enumerate(degrees, 1) for p in primes(d)
    )


def elliptic(d):
    return sum(phi((1, 1, 1, 1, n)) * sigma(d//n, 5) for n in divisors(d))


def cohen(D):
    """Minus the level-one coefficient, Example 7.1, including D=0."""
    t = isqrt(D)
    terms = [(D-x*x)//4 for x in range(-t, t+1) if (D-x*x) % 4 == 0]
    return 24*sum(sigma(n, 1) if n else -Q(1, 24) for n in terms) + 12*D*(t*t == D)


def humbert(b, r, i):
    """Volume-scaled Humbert coefficient H_b(r,i), Theorem B.2."""
    D = r*r-4*b*i
    total = 0
    for x in divisors(r):
        if b % (x*x):
            continue
        for y in divisors(b//(x*x)):
            if (r//x) % y or i % y:
                continue
            u = (x*y)**2
            # The level-one component r/(2xy) must match its Fourier exponent.
            if D % u == 0 and (D//u - (r//(x*y))**2) % 4 == 0:
                total += mobius(x)*y*y*cohen(D//u)
    return total


def surface(d):
    total = 0
    for a in divisors(d):
        for k in divisors(d//a):
            r = d//(a*k)
            for b in range(1, r*r//4 + 1):
                for i in range(1, r*r//(4*b) + 1):
                    total += (phi((1, 1, a, a*b))*k**5*sigma(i, 3)
                              * humbert(b, r, i))
    return total


def spectra(d):
    """(e2,e3) for the possible full-rank reduced characteristic polynomials."""
    for b in range(1, d*d//3 + 1):
        for c in range(1, d**3//27 + 1):
            if d*d*b*b - 4*b**3 - 4*d**3*c - 27*c*c + 18*d*b*c >= 0:
                yield b, c


def kernel_weight(type_):
    """All isotropic kernels for the types in the table, including zero."""
    if type_ == (1, 1, 1):
        return 1
    p = type_[-1]
    m = type_.count(p)
    check(p in (2, 3) and type_ == (1,)*(3-m) + (p,)*m, type_)
    # Choose the dimension of an isotropic subspace of a symplectic 2m-space.
    return sum(
        prod(Q(p**(2*m-j)-p**j, p**r-p**j) for j in range(r))
        * phi((1,)*(3-m+r)+(p,)*(m-r)) for r in range(m+1)
    )


def threefold(d):
    # Source integrals in units of gamma_3, before the kernel weight.
    e = gamma(1)*gamma(2)/gamma(3)
    one = (1, 1, 1)
    two = (1, 1, 2)
    data = {
        3: {(3, 1): (one, -1)},
        4: {(4, 1): (one, e*cohen(5)), (5, 2): (two, -e)},
        5: {
            (5, 1): (one, e*(cohen(12)+6*humbert(2, 6, 3))),
            (6, 1): (one, Q(12, 6*336)/gamma(3)),
            (6, 2): (two, e*cohen(8)),
            (7, 2): (two, e*cohen(5)),
            (7, 3): ((1, 1, 3), -e*(1+phi((1, 2)))),
            (8, 4): ((1, 2, 2), -e),
        },
    }.get(d, {})
    check(set(spectra(d)) == set(data), (d, list(spectra(d)), data))
    for (_, n), (type_, _) in data.items():
        check(n == prod(type_), type_)
    return sum(mass*kernel_weight(type_) for type_, mass in data.values())


def geometry(d):
    if d == 0:
        return (1, 0, 0, 0)
    return (0, 504*gamma(1)*gamma(5)/gamma(6)*elliptic(d),
            gamma(2)*gamma(4)/(24*gamma(3)*gamma(6))*surface(d),
            gamma(3)/gamma(6)*threefold(d))


def multiply(*factors):
    out = [1]+[0]*N
    for f in factors:
        out = [sum(out[j]*f[i-j] for j in range(i+1)) for i in range(N+1)]
    return out


def predict(prefix):
    check(len(prefix) == 4, prefix)
    e4 = [1]+[240*sigma(d, 3) for d in range(1, N+1)]
    e6 = [1]+[-504*sigma(d, 5) for d in range(1, N+1)]
    delta = [Q(x-y, 1728) for x, y in zip(multiply(e4, e4, e4), multiply(e6, e6))]
    out = [0]*(N+1)
    coeffs = []
    for j in range(4):
        col = multiply(*([e4]*(9-3*j)+[delta]*j))
        check(col[:j+1] == [0]*j+[1], col)
        z = prefix[j]-out[j]
        coeffs.append(z)
        out = [x+z*y for x, y in zip(out, col)]
    return coeffs, out


def surface_overlattices(a, b):
    """Count (15) directly by row Hermite forms of inclusion matrices H."""
    gram = ((0, a, 0, 0), (-a, 0, 0, 0), (0, 0, 0, b), (0, 0, -b, 0))

    def eligible(h):
        # Solve H^t G' H = G by increasing pairs of column indices.
        # The unknown G'_{ij} occurs with coefficient H_{ii} H_{jj}.
        g = [[0]*4 for _ in range(4)]
        for j in range(1, 4):
            for i in range(j):
                z = gram[i][j] - sum(h[k][i]*g[k][l]*h[l][j]
                                     for k in range(i+1) for l in range(j+1))
                q, r = divmod(z, h[i][i]*h[j][j])
                if r:
                    return False
                g[i][j], g[j][i] = q, -q
        return gcd(*(v for row in g for v in row)) == 1

    def matrices(n, cols=()):
        if len(cols) == 4:
            if n == 1:
                yield tuple(zip(*cols))
            return
        i = len(cols)
        for t in divisors(n):
            for top in product(range(t), repeat=i):
                yield from matrices(n//t, cols+(top+(t,)+(0,)*(3-i),))

    return {a*b//l: sum(eligible(h) for h in matrices(l)) for l in divisors(a*b)}


def test_multiplicities():
    for m in range(1, 25):
        check(sum(sigma(l, 1)*phi((1, m//l)) for l in divisors(m)) == sigma(m, 5),
              ("elliptic saturation", m))
    for a, b in ((1, 1), (1, 4), (2, 2), (2, 4), (2, 6), (3, 3), (4, 4)):
        counts = surface_overlattices(a, b)
        if (a, b) == (2, 2):
            check(counts == {4: 0, 2: 15, 1: 15}, counts)
        mass = sum(n*phi((m,)) for m, n in counts.items())
        check(mass == sum(k**5*sigma(a*b//k**2, 3) for k in divisors(a)),
              ("surface saturation", a, b, counts))
        print("surface type", a, b, "kernel degrees and counts", counts, "mass", mass)


def main():
    test_multiplicities()
    check(socle(6, (6, 5, 4, 3, 3)) == 0, "lambda_3 pairing")
    check(socle(6, (6, 5, 4, 3, 2, 1)) == 1, "lambda_1 lambda_2 pairing")
    for p in (2, 3):
        h7 = sum(Q(m, isqrt(t)) for m, t in prime_degrees(p))
        check(h7 == kernel_weight((p, p, p)), (p, h7))
    check([cohen(i) for i in (0, 1, 4, 5, 8, 9, 12, 13, 17, 21)]
          == [-1, 10, 70, 48, 120, 250, 240, 240, 480, 480], "Humbert inputs")
    check((humbert(4, 4, 1), humbert(2, 4, 2), humbert(2, 6, 3))
          == (0, -5, 240), "isotropic components and discriminant twelve")
    coeffs, expected = predict([sum(geometry(d)) for d in range(4)])
    print("basis coefficients", *coeffs)
    print("d   elliptic   surface   threefold   normalized sum   q^d scalar")
    for d in range(N+1):
        actual = sum(geometry(d))
        print(d, elliptic(d), surface(d), threefold(d), actual, actual*2*gamma(3))
        check(actual == expected[d], (d, actual, expected[d]))
    check(expected[4] == 6218175600 + 57093088*expected[1]
          + 194184*expected[2] - 72*expected[3], "fourth coefficient")
    # Omitting the nontrivial source gluing or halving ordered rank three fails.
    check(sum(geometry(5))-6*240*gamma(1)*gamma(2)/gamma(6) != expected[5],
          "missing source gluing")
    check(sum(geometry(4))-geometry(4)[3]/2 != expected[4], "unordered branch")


if __name__ == "__main__":
    main()
