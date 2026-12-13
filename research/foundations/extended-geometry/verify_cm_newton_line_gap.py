"""Legendre Hodge vector at a dyadic unit. Run with CPython 3.12."""
from fractions import Fraction


class CubicRootField(tuple):
    """a+b*t for a primitive cube root t."""

    def __new__(cls, a, b=0):
        return super().__new__(cls, (Fraction(a), Fraction(b)))

    def __add__(self, other):
        return CubicRootField(self[0]+other[0], self[1]+other[1])

    def __neg__(self):
        return CubicRootField(-self[0], -self[1])

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, CubicRootField):
            return CubicRootField(self[0]*other, self[1]*other)
        a, b = self
        c, d = other
        return CubicRootField(a*c-b*d, a*d+b*c-b*d)

    def inverse(self):
        a, b = self
        return CubicRootField(a-b, -b) * (1/(a*a-a*b+b*b))

    def scaled_residue(self):
        assert all(x.denominator % 2 and x.numerator % 2 == 0 for x in self)
        return tuple(x.numerator//2 % 2 for x in self)


zero, one, t = (CubicRootField(0), CubicRootField(1), CubicRootField(0, 1))
powers = [one, t, t*t]


def solve(n):
    # lambda=t^2+4Z. 2L dY/dZ = 4 ( -v, -L u+2 L' v ).
    lam = t*t
    deriv = [one-lam*2, CubicRootField(-8)]
    L = [lam*(one-lam), deriv[0]*4, CubicRootField(-16)]
    inv = L[0].inverse()
    u, v = [one], [zero]
    for j in range(n):
        a, b = -v[j]*2, zero
        for k in range(min(j, 2)+1):
            b -= L[k]*u[j-k]*2
            if k <= 1:
                b += deriv[k]*v[j-k]*4
            if k:
                a -= L[k]*u[j+1-k]*(j+1-k)
                b -= L[k]*v[j+1-k]*(j+1-k)
        u.append(a*inv*Fraction(1, j+1))
        v.append(b*inv*Fraction(1, j+1))
    return u, v


def check(n):
    u, v = solve(n)
    u[0] -= one
    # In characteristic two, (t*z+z^2)^(2^k) has two terms.
    # Check all powers, including those that must disappear.
    first, second = [zero]*(n+1), [zero]*(n+1)
    for j in range(1, n+1):
        for vec, dst in ((u, first), (v, second)):
            r = CubicRootField(*vec[j].scaled_residue())
            if r == zero:
                continue
            assert j & (j-1) == 0
            dst[j] += powers[j % 3]*r
            if 2*j <= n:
                dst[2*j] += r
    def support(vec):
        return [i for i, x in enumerate(vec) if any(c % 2 for c in x)]
    assert support(first) == [2**j for j in range(1, n.bit_length())]
    assert support(second) == [1, 2]
    print(n, support(first), support(second))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    check(256)
