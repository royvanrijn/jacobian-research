"""Mersenne weights 94 and 24574. CPython 3.12.3, python-flint 0.9.0."""
from flint import fmpz, fmpz_mod_poly_ctx, nmod_mat, nmod_poly

from check_buzzard_fields import fourier_square, require
from check_maeda_intermediate import factors


SHAPES = {65599: (1, 46, 59, 1941), 65629: (2, 2, 18, 36, 782, 1207)}


def hecke_polynomial(d, p):
    """T_2 in weight 12d+10. Store cusp forms by rows."""
    require(p > 3 and fmpz(p).is_prime(), "prime for Fourier series")
    n = 2*d+1

    def eisenstein(s, c):
        r = [1]+[0]*(n-1)
        for i in range(1, n):
            z = c*i**s
            for j in range(i, n, i):
                r[j] += z
        return nmod_poly([x % p for x in r], p)

    e4, e6 = eisenstein(3, 240), eisenstein(5, -504)
    cube = e4.pow_trunc(3, n)
    delta = (cube-e6.mul_low(e6, n))/1728
    ratio = delta.mul_low(cube.inverse_series_trunc(n), n)
    form = e4.pow_trunc(3*d+1, n).mul_low(e6, n)
    basis, images = [], []
    correction = pow(2, 12*d+9, p)
    for j in range(1, d+1):
        form = form.mul_low(ratio, n)
        x = list(map(int, form.coeffs()))
        x += [0]*(n-len(x))
        require(x[j] == 1 and not any(x[:j]), "leading term")
        basis.append(x[1:d+1])
        y = x[2::2]
        for i in range(2, d+1, 2):
            y[i-1] = (y[i-1]+correction*x[i//2]) % p
        images.append(y)
    # B^{-1}T is similar to the matrix T B^{-1} of the row action.
    return nmod_mat(basis, p).solve(nmod_mat(images, p)).charpoly()


def sign_certificate():
    f = fourier_square(94, 7, 94).charpoly()
    disc = -f.resultant(f.derivative())
    odd = disc >> 469
    require(odd > 0 and odd % 2 and odd << 469 == disc, "odd part")
    prime = 2+8901*odd
    require(prime.bit_length() == 1512 and prime.is_prime(), "certificate prime")
    ring = fmpz_mod_poly_ctx(prime)
    g, x = ring(f.coeffs()), ring.gen()
    require(g.degree() == 7 and g.gcd(g.derivative()).is_one(), "separable")
    y, degrees = x, []
    for _ in range(3):
        y = y.pow_mod(prime, g)
        degrees.append(g.gcd(y-x).degree())
    require(degrees == [0, 0, 3], "type (3,4)")
    print("94: v2 =", 469, "prime bits =", prime.bit_length(), "gcd degrees", degrees)


def sums(cycles):
    out = {0}
    for c in cycles:
        out |= {s+c for s in out}
    return out


def check_shape(f, p, expected):
    require(f.degree() == sum(expected) and f.gcd(f.derivative()) == 1, "squarefree")
    terms = factors(f, p)
    require(all(e == 1 for _, e in terms) and
            tuple(sorted(h.degree() for h, _ in terms)) == expected, "factor degrees")


def composite_certificate():
    d = 2047
    for p, cycles in SHAPES.items():
        check_shape(hecke_polynomial(d, p), p, cycles)
        print("24574:", p, cycles, flush=True)
    a, b = SHAPES.values()
    require(sums(a) & sums(b) == {0, d}, "common orbit size")
    sizes = {i for i in range(2, d) if d % i == 0}
    require(sizes == {23, 89} and a[0] == 1 and
            sizes.isdisjoint(1+s for s in sums(a[1:])), "fixed block")


def controls():
    for p in SHAPES:
        require(hecke_polynomial(1, p) == nmod_poly([288, 1], p), "weight 22")
        for d in (7, 31):
            k = 12*d+10
            f = fourier_square(k, d, k).charpoly()
            require(hecke_polynomial(d, p) ==
                    nmod_poly([int(c % p) for c in f.coeffs()], p), "integral comparison")
    x = nmod_poly([0, 1], 7)
    check_shape(x*(x*x+1), 7, (1, 2))
    for f, shape in ((x*x, (1, 1)), (x*(x*x+1), (3,))):
        try:
            check_shape(f, 7, shape)
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted corrupt certificate")


if __name__ == "__main__":
    controls()
    sign_certificate()
    composite_certificate()
