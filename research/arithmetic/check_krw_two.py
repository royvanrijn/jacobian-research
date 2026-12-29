"""Finite differences, prime-to-two packets and classical controls for KR1–KR4.

CPython 3.12.3, python-flint 0.9.0. All series and matrix arithmetic is exact.
"""

from functools import cache
from math import comb, factorial, inf

from flint import fmpz_mat as Matrix, fmpz_poly as Poly


def require(ok, *data):
    if not ok:
        raise ArithmeticError(*data)


def v(n):
    n = int(n)
    return (n & -n).bit_length() - 1 if n else inf


def inverse(a, n):
    require(a[0] == 1, "unit constant")
    b = Poly([1])
    for _ in range(n.bit_length()):
        b = (b * (2 - (b * a).truncate(n))).truncate(n)
    require((a * b).truncate(n) == 1, "series inverse")
    return b


def power(a, t, n):
    out = Poly([1])
    while t:
        if t % 2:
            out = (out * a).truncate(n)
        a = (a * a).truncate(n)
        t //= 2
    return out


def eisenstein(n, t, c):
    a = [0] * n
    for i in range(1, n):
        for j in range(i, n, i):
            a[j] += i**t
    return Poly([1] + [c * x for x in a[1:]])


def hecke(k, initial, ratio, m, indices):
    """Triangular q basis, columns initial * ratio^j with j starting at 1."""
    n = max(indices) * m + 1
    cols = []
    for _ in range(m):
        initial = (initial * ratio).truncate(n)
        cols.append(initial)
    rows = range(1, m + 1)
    change = Matrix([[f[i] for f in cols] for i in rows]).inv(integer=True)
    results = []
    for h in indices:
        terms = [(d, d**(k - 1)) for d in range(1, h + 1) if h % d == 0]
        results.append(change * Matrix([
            [sum(c * f[h * i // (d * d)] for d, c in terms if i % d == 0)
             for f in cols] for i in rows]))
    return results


@cache
def level_two(K, e):
    """Unscaled B^K A^e F^j. Use the infinite product for F."""
    n = 5 * (K - 1) + 1
    q = Poly([0, 1])
    prod = Poly([1])
    for i in range(1, n):
        prod = (prod * (1 + q**i)).truncate(n)
    F = (q * power(prod, 24, n)).truncate(n)
    B = (eisenstein(n, 3, 240) * inverse(1 + 256 * F, n)).truncate(n)
    A = (eisenstein(n, 5, -504) * inverse(B * (1 - 512 * F), n)).truncate(n)
    initial = power(B, K, n)
    if e:
        initial = (initial * A).truncate(n)
    return hecke(4 * K + 2 * e, initial, F, K - 1, (3, 5))


def coefficients(ell, e, bump=0):
    """Coefficients of the falling products about (4,4), after division by 2^b."""
    b = {3: 7, 5: 9}[ell]
    table = {}
    count = 0
    for d in range(-3, 4):
        def entry(x, y):
            K = 8 + x + y
            j = 4 + x
            z = int(level_two(K, e)[(ell - 3) // 2][j + d - 1, j - 1])
            if d == 0:
                z -= 1 + ell**(4 * K + 2 * e - 1)
                if x == y == 0:
                    z += bump
            return z

        for r in range(10):
            for s in range(10 - r):
                f = factorial(r) * factorial(s)
                t = v(f)
                if max(6 * abs(d), 4 * r + 6 * d, 4 * s - 6 * d) - t >= b + 2:
                    continue
                count += 1
                c = sum((-1)**(r+s-x-y) * comb(r, x) * comb(s, y) * entry(x, y)
                        for x in range(r + 1) for y in range(s + 1))
                num = c << max(-6 * d, 0)
                den_v = b + t + max(6 * d, 0)
                require(v(num) >= den_v, "divisibility", ell, e, d, r, s)
                val = ((num >> den_v) * pow(f >> t, -1, 4)) % 4
                if val:
                    table[d, r, s] = val
    expected = {(0, 1, 1): 1 if (ell, e) == (3, 1) else 3,
                (0, 1, 2): 2, (0, 2, 1): 2, (-1, 3, 0): 2, (1, 0, 3): 2}
    if e:
        expected.update({(-1, 2, 0): 2, (1, 0, 2): 2})
    require(table == expected, "falling coefficients", ell, e, table)
    print(f"T{ell} e={e}: {count} differences, {len(table)} nonzero scaled coefficients mod 4")


def signatures():
    covered, twists = set(), set()
    for k in range(12, 159, 2):
        K, e = divmod(k // 2, 2)
        for j in range(1, (K - e) // 3 + 1):
            a = (1 + pow(3, k-1, 512) + 128 * (2*e-1) * j * (K-j)) % 512
            b = (1 + pow(5, k-1, 512)) % 512
            covered.add((k % 128, a, b))
            for i in range(128):
                twists.add(((k+2*i) % 128, a * pow(3, i, 512) % 512,
                            b * pow(5, i, 512) % 512))
        if k == 126:
            before = twists.copy()
        if k == 128:
            after = twists.copy()
        if k == 156:
            small = covered.copy()
    require(len(covered) == 128 and covered - small == {(30, 404, 86)}, "ordinary bound")
    require(covered <= after and covered - before == {
        (0, 172, 206), (0, 300, 206), (2, 4, 6), (2, 388, 6)}, "twist bound")
    print("128 prime-to-two systems mod 512, sharp weight bounds 158 and 128 up to twist")


def classical(k, slope, y, degree, residues):
    """Direct level-one control using T_2 and the deformation T_2 + Y*T_{2 ell}."""
    K, e = divmod(k // 2, 2)
    dim = (K - e) // 3
    m = min(dim, 20)
    bits = 21
    if m < dim:
        j = (slope + 5) // 4
        require(4*(m+1) + 2*j*j - (slope+3)*j >= y + bits, "tail")
    n = 10 * m + 1
    e4 = eisenstein(n, 3, 240)
    e6 = eisenstein(n, 5, -504)
    cube = power(e4, 3, n)
    delta, rem = divmod(cube - power(e6, 2, n), Poly([1728]))
    require(not rem and delta[1] == 1, "Delta")
    initial = power(e4, K-e, n)
    if e:
        initial = (initial * e6).truncate(n)
    A, H3, H5 = hecke(k, initial, delta * inverse(cube, n), m, (2, 6, 10))
    c = A.charpoly().coeffs()[::-1]

    def scale(u, j):
        shift = j*slope + y
        require(v(u) >= shift, "slope scaling")
        return int(u) >> shift if shift >= 0 else int(u) << -shift

    # In the cyclotomic unramified ring take a root reducing to X.
    X = Poly([0, 1])
    phi = Poly([1] * (degree + 1))

    def red(f):
        return Poly([int(a) % (1 << bits) for a in (f % phi).coeffs()])

    def unit_inverse(u):
        z = Poly([1])
        for _ in range(degree - 1):
            z = red(z*z*u*u)
        for _ in range(bits.bit_length()):
            z = red(z*(2-z*u))
        require(red(z*u) == 1, "unit")
        return z

    f = Poly([scale(u, j) for j, u in enumerate(c)][::-1])
    x = X
    for _ in range(bits.bit_length()):
        x = red(x - red(f(x))*unit_inverse(red(f.derivative()(x))))
    require(not red(f(x)) and all(int(t) % 2 == 0 for t in (x-X).coeffs()), "simple root")
    inv = unit_inverse(red(x * f.derivative()(x)))
    values = {}
    for ell, H, residue in zip((3, 5), (H3, H5), residues, strict=True):
        trace = []
        z = H
        for _ in range(m):
            trace.append(sum(z[j, j] for j in range(m)))
            z = A*z
        num = Poly([scale(sum(c[j] * trace[i-j] for j in range(i+1)), i+1)
                    for i in range(m)][::-1])
        w = red(num(x)*inv)
        values[ell] = w
        diff = red(w(X**(2**(degree//2))) - w)
        val = min(map(v, diff.coeffs()), default=bits)
        require(val == (9 if degree == 2 else 17) + ell - 3, "full degree", k, ell)
        require(v(diff[0]) == val and all(v(t) > val for t in diff.coeffs()[1:]),
                "normalized difference", k, ell)
        require(min(map(v, w.coeffs()[1:]), default=bits) == 9 + ell - 3,
                "first nonrational digit", k, ell)
        require(w[0] % 512 == residue and all(int(t) % 512 == 0 for t in w.coeffs()[1:]),
                "residue", k, ell)
        print(f"k={k} T{ell} mod 512 = {residue}, first full digit {val}")

    return values


def merger(k, old, new):
    """Match the degree-two residue with the first corner in degree four."""
    X = Poly([0, 1])
    phi = Poly([1] * 5)

    def red(f):
        return Poly([int(a) % (1 << 12) for a in (f % phi).coeffs()])

    # Lift the corner residue X + X^{-1} to its Teichmüller cube root.
    beta = red(X + X**4)
    for _ in range(3):
        beta = red(beta**16)
    require(not red(beta**2 + beta + 1), "cube root")
    for ell, pos in ((3, 9), (5, 11)):
        for root, target in ((beta, 1), (red(beta**2), 0)):
            diff = red(new[ell] - old[ell](root) - (target << pos))
            require(all(v(t) > pos for t in diff.coeffs()), "corner", k, ell, target)
        print(f"k={k} to {k+12288} T{ell} direct difference 2^{pos}, inverse 0 mod 2^{pos+1}")


if __name__ == "__main__":
    for prime in (3, 5):
        for parity in (0, 1):
            coefficients(prime, parity)
    try:
        coefficients(3, 1, bump=1)
    except ArithmeticError as exc:
        require(exc.args[0] == "divisibility", "wrong rejection")
    else:
        raise ArithmeticError("damaged diagonal accepted")
    print("Damaged diagonal rejected")
    signatures()
    classical(30, 6, 0, 2, (148, 86))
    classical(36, 9, -6, 2, (156, 510))
    classical(4158, 30, -80, 4, (20, 470))
    classical(4164, 33, -110, 4, (28, 382))
    merger(62, classical(62, 6, 0, 2, (20, 470)), classical(12350, 30, -80, 4, (20, 470)))
    merger(68, classical(68, 9, -6, 2, (28, 382)), classical(12356, 33, -110, 4, (28, 382)))
