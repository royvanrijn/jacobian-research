"""Exact finite arithmetic for M71–M75. CPython 3.12.3, standard library."""

from fractions import Fraction as Q
from functools import cache
from math import comb, isqrt


def require(ok, *data):
    if not ok:
        raise ArithmeticError(*data)


def residue(x, modulus=8):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, modulus) % modulus


def character(p, a):
    """The primitive quadratic character of odd prime conductor p."""
    c = pow(a, (p - 1) // 2, p)
    return -1 if c == p - 1 else c


def moments(p):
    # Taylor coefficients at x=1, cancel x-1 in numerator and denominator.
    f = []
    for j in range(9):
        num = sum(character(p, a) * comb(a, j + 1) for a in range(1, 2*p, 2))
        f.append(-Q(num + sum(comb(2*p, j + 1 - i) * c for i, c in enumerate(f)), 2*p))

    def derivative(g):
        return [i*g[i] + (i+1)*g[i+1] for i in range(len(g)-1)]

    if p == 17:
        f = derivative(f)
    values = []
    while f:
        values.append(f[0])
        f = [y-x for x, y in zip(f, derivative(derivative(f)))]
    return values


def eisenstein():
    a, b = moments(7), moments(31)
    require(a == [0, Q(48, 7), Q(-3456, 7), Q(525312, 7), Q(-146202624, 7)], a)
    require(b == [0, 288, -389376, 1169344512, -6414903558144], b)
    for j, v in enumerate([13, 12, 16], 2):
        require(residue((b[j]-42*a[j])/2**v, 2) == 1, j)
    c = moments(17)
    require(c[:2] == [4, -1152], c)
    # w=8. Undo deletion of even terms, then divide by zeta(-7).
    ratio = sum(comb(3, j)*x for j, x in enumerate(c)) * 240 / (1-2**7)
    require(ratio == Q(28752861120, 17), ratio)
    return ratio


@cache
def count(e, n):
    if not e:
        return int(n == 0)
    if e % 2:
        return sum(count(e-1, n-i*i) for i in range(1, isqrt(n)+1, 2))
    return 0 if n % 2 else count(e//2, n//2)


def tangent():
    for i, (e, expected) in enumerate([(15, [3, 8, 7, 18, 10, 23]), (23, [2, 5, 2, 5, 5, 16])]):
        require([count(e, n) for n in (63, 175, 135, 375, 207, 575)] == expected, e)
        for j, p in enumerate((3, 5)):
            for n in (7, 15, 23):
                t = count(e, p*p*n) + int(n % p != 0)*count(e, n)
                require(t % 2 == (i == j and count(7, n) % 2), p, n, e)
    require([count(e, 31) for e in (7, 15, 23)] == [2, 1, 1])
    require([count(e, 17) for e in (9, 17)] == [1, 1])


def sigma(n, r):
    return sum(i**r for i in range(1, n+1) if n % i == 0)


def product(sign):
    a = [1] + [0]*4
    for i in range(1, 5):
        a = [sum(a[n-i*j]*comb(24, j)*sign**j for j in range(n//i+1)) for n in range(5)]
    return [0]+a


def calibration(ratio):
    f = product(1)
    require(f[1:] == [1, 24, 300, 2624, 18126], f)
    def square(n):
        return sum(f[i]*f[n-i] for i in range(1, n))
    entries = [f[3], square(6)-f[2]*square(3)]
    require(entries == [300, 251052], entries)
    for j, c in enumerate(entries, 1):
        require(residue((c-Q(4, 3))/(128*j*j)) == 5, j)
    delta = product(-1)
    for p, expected in [(3, -112127), (5, 4)]:
        ap = delta[p] + 240*sum(delta[p-i]*sigma(i, 3) for i in range(1, p))
        z = Q(ap-1-p**15, 128)
        require(z == expected if p == 3 else residue(z) == expected, p, z)

    def bracket(n):
        return sum((2*m-6*i*i)*(-504*sigma(m, 5) if m else 1)
                   for i in range(-isqrt(n), isqrt(n)+1) if (n-i*i) % 4 == 0
                   for m in [(n-i*i)//4])

    require((bracket(1), bracket(17)) == (-12, -467712))
    require(residue((Q(bracket(17), bracket(1))-ratio)/128) == 1)



def components(d):
    """Factor a fundamental discriminant into coprime prime discriminants."""
    require(d != 0, "zero discriminant")
    odd = abs(d)
    while odd % 2 == 0:
        odd //= 2
    even = d // (odd if odd % 4 == 1 else -odd)
    require(even in (1, -4, 8, -8), "not fundamental", d)
    factors = []
    m = odd
    p = 3
    while p*p <= m:
        if m % p == 0:
            factors.append(p)
            m //= p
            require(m % p, "not fundamental", d)
        p += 2
    if m > 1:
        factors.append(m)
    return odd, even, factors


@cache
def bernoulli(n):
    if n == 0:
        return Q(1)
    return -sum(comb(n+1, j)*bernoulli(j) for j in range(n))/(n+1)


@cache
def power_sums(d):
    _, even, factors = components(d)
    sums = [0]*34
    for a in range(1, abs(d)+1):
        if even != 1 and a % 2 == 0:
            continue
        value = (-1)**((a-1)//2) if even < 0 else 1
        if abs(even) == 8:
            value *= (-1)**((a*a-1)//8)
        for p in factors:
            value *= character(p, a)
        for j in range(34):
            sums[j] += value
            value *= a
    return tuple(sums)


def special(d, w):
    """L(1-w, chi_d) by the generalized Bernoulli formula."""
    require(2 <= w <= 33 and w % 2 == int(d < 0), d, w)
    m = abs(d)
    sums = power_sums(d)
    return -sum(comb(w, j)*bernoulli(j)*m**j*sums[w-j] for j in range(w+1))/(w*m)


def classes(d):
    odd, _, _ = components(d)
    ref = (d // odd)*(odd % 8)
    return {w % 32: residue(special(d, w)/special(ref, w), 128)
            for w in range(2 + int(d < 0), 34, 2)}


def even_twists():
    for d, ref, w, ratio, v in [
            (124, 28, 2, 10, 1), (-248, -56, 3, Q(1346, 33), 1),
            (248, 56, 2, Q(42, 5), 1), (-68, -4, 3, 1272, 3),
            (-68, -4, 5, Q(1735176, 5), 3), (-136, -8, 3, Q(3388, 3), 2),
            (136, 8, 2, 92, 2)]:
        actual = special(d, w)/special(ref, w)
        require(actual == ratio and residue(actual/2**v, 2) == 1, d, w, actual)
    for d, v in [(-31, 1), (124, 1), (-248, 1), (248, 1), (-68, 3), (-136, 2), (136, 2)]:
        rows = classes(d)
        require(len(rows) == 16 and all(x % (2 << v) == 1 << v for x in rows.values()), d)
    require(set(classes(-31).values()) == {42})
    require({w for w, x in classes(17).items() if x == 0} == {0, 16})
    require(set(classes(1).values()) == {1})
    for d in (0, -1, 4, -9, 45, 80):
        try:
            components(d)
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted invalid discriminant", d)


def report(d):
    rows = classes(d)
    print(f"D={d}   w mod 32 -> Eisenstein ratio mod 128")
    print("  ".join(f"{w}->{x}" for w, x in sorted(rows.items())))
    left = sorted(w for w, x in rows.items() if not x)
    if left:
        print("Undecided by M75 for w mod 32 in", left)
    else:
        print("M75 gives complete nonvanishing in all admissible weights.")


if __name__ == "__main__":
    import sys

    even_twists()
    tangent()
    calibration(eisenstein())
    print("M71–M75 arithmetic passed. Moments, tangent, diagonal, calibration and weight classes agree.")
    for value in sys.argv[1:]:
        report(int(value))
