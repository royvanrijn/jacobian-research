"""Finite exact arithmetic for FC and FL, Python 3.12 standard library."""
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod


def small_shift():
    count = 0
    for a in range(1, 64):
        for N in range(2*a+1, 3*a+1, 2):
            for U in range(2*a-2, N-2, 2):
                count += 1
                L = N-U
                R = F(2*a-1, 2)*prod(F(2*L-2*i+1, 2*(U+i)) for i in range(1, 4))
                if R <= F(1, 4):
                    continue
                square = 1+1/(4*R-1)
                if square.denominator == 1 and isqrt(square.numerator)**2 == square:
                    raise ArithmeticError((a, N, U, R))
    print("FC shift 3, triples excluded:", count)


def two_step(x, n):
    return prod(x+2*i for i in range(n))


def equation(a, L, b, p, u, v, j, k, diff):
    z0 = (a-1)*L
    z = z0+b
    x = L-2*b
    ell = j+k
    base = 2*z0+L+3
    d = ell*b+p*b+u*x+v*b
    factor = two_step(base+2*p*z0, d)*two_step(base+2*ell*b, ell*(L//2-b))
    coeff = F(0)
    for i in range(b+1 if diff else 1):
        s = j*b-2*i
        T = x+2*k*b+4*i
        coeff += (comb(b, i)*F(-1, 4)**i*prod(z+r for r in range(1, s+1))
                  * prod(range(1, T, 2)))
    return coeff*F(factor, factorial(x)*factorial(b))


def eliminate(a, case):
    A, B = (equation(a, 2, b, *case) for b in range(2))
    C, D, E = (equation(a, 4, b, *case) for b in range(3))
    return C*B**2-D*A*B+E*A**2


def cancel():
    for p, u, v in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)]:
        for j, k in ([(0, 0), (1, 0), (0, 1)] if p+u+v else [(2, 0)]):
            case = (p, u, v, j, k, not (p+u+v))
            values = [eliminate(a, case) for a in range(1, 30)]
            diffs = []
            row = values
            while row:
                diffs.append(row[0])
                row = [y-x for x, y in zip(row, row[1:])]
            if not diffs[0] or any(t*diffs[0] < 0 for t in diffs):
                raise ArithmeticError((case, diffs))
            degree = max(i for i, t in enumerate(diffs) if t)
            print("FL", case, "degree", degree, "initial", diffs[0])


if __name__ == "__main__":
    small_shift()
    cancel()
