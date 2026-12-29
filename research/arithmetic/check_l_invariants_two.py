"""Exact controls for signed L-invariant slopes. CPython 3.12.3, python-flint 0.9.0."""
from fractions import Fraction as Q
from math import comb, factorial, inf

from flint import fmpz_mod_ctx, fmpz_mod_mat

from check_ghost_two import Poly, check, entry, ghost, omega, slopes, v


def thresholds(K, e, d):
    heights = [0]
    for i in range(d+1, (K+1)//2):
        r = K-2*i
        E = r+sum(v(q) for q in range(i-r+e, i+2*r+e))-v(factorial(r)*factorial(r-1))
        heights.append(heights[-1]-E)
    return [-a for a in slopes(heights, inf)]


def characteristic(K, e, size, order, bits):
    """det(1-XU) through t^order for Z=K+t. Newton identities via traces."""
    ctx = fmpz_mod_ctx(2**bits)
    U = [[[0]*size for _ in range(size)] for _ in range(order+1)]
    for i in range(1, size+1):
        for j in range(1, min(2*i, size)+1):
            p = entry(i, j, Poly([K, 1]), e)
            for h in range(order+1):
                x = p[h]
                check(int(x.denominator) % 2, "nonintegral coefficient", i, j, h)
                U[h][i-1][j-1] = int(x.numerator)*pow(int(x.denominator), -1, 2**bits)
    U = [fmpz_mod_mat(m, ctx) for m in U]
    power = U
    traces = [None]
    coeff = [[1]+[0]*order]
    for n in range(1, size+1):
        if n > 1:
            power = [sum((power[h-l]*U[l] for l in range(1, h+1)), power[h]*U[0])
                     for h in range(order+1)]
        traces.append([sum(int(M[i, i]) for i in range(size)) for M in power])
        twos = 1 << v(n)
        modulus = 2**(bits-v(factorial(n)))
        inv = pow(n//twos, -1, modulus)
        row = []
        for h in range(order+1):
            total = -sum(coeff[n-l][h-j]*traces[l][j]
                         for l in range(1, n+1) for j in range(h+1))
            check(total % twos == 0, "Newton division", n, h)
            row.append((total//twos)*inv % modulus)
        coeff.append(row)
    return coeff


def verify(k, size, table=None):
    K, e = divmod(k//2, 2)
    d, c, R = (K-e)//3, k//2-1, K.bit_length()-1
    n = K-1-2*d
    m = (n+1)//2
    tau = thresholds(K, e, d)
    deep = [-t-2 for t in tau if t > R]
    H = ghost(Poly(k//2), omega, d)-c*d
    bits = c*size+size+32
    coeff = characteristic(K, e, size, m, bits)
    # Omitted principal minors, using the Gauss valuation v(t)=4.
    def lower(i):
        return Q(63, 16)*(i*(i-1)//2+size+1)-(c+1)*i

    check(lower(c+2) > lower(c+1), "tail derivative")
    tail = min(lower(i) for i in range(1, c+2))
    margin = inf
    for sign in [1, -1]:
        a = (n+sign*((-1)**(e+1) if K % 2 == 0 else 0))//2
        b = n-a
        heights = []
        for j in range(a+1):
            # Coefficient of t^j y^(a-j) at X=sign*(1-y), scaled by 2^(c*size).
            val = sum(row[j]*sign**i*(-1)**(a-j)*comb(i, a-j)*2**(c*(size-i))
                      for i, row in enumerate(coeff))
            observed = v(val)-c*size
            precision = min(tail-4*j, bits-v(factorial(size))-c*size)
            check(precision > observed, "insufficient precision", k, sign, j)
            margin = min(margin, precision-observed)
            heights.append(observed-H-b-j)
        check(heights[0] == 0, "wrong normalization", k, sign)
        actual = slopes(heights, inf)
        check(len(actual) == a and [x for x in actual if x < -R-2] == deep,
              "deep slopes", k, sign, actual, tau)
        if table is not None:
            check(actual == table[sign], "table", k, sign, actual)
        if deep:
            wrong = [h+min(j, b) for j, h in enumerate(heights)]
            check(slopes(wrong, inf)[:len(deep)] != deep, "lost opposite sign factor")
        print(f"k={k}, U sign {sign:+}, signed slopes {', '.join(map(str, actual))}")
    print(f"depths {', '.join(map(str, tau))}, minimum margin {margin}")


if __name__ == "__main__":
    # ABGT Table 1 orders valuations oppositely and labels by Fricke sign.
    verify(14, 12, {1: [-4], -1: [-4]})
    verify(26, 16, {1: [-7, -2], -1: [-7]})
    verify(38, 20, {1: [-10, -6], -1: [-10, -6]})
    verify(62, 28, {1: [-12, -12, -6], -1: [-12, -12, -6]})
    # Freeze the unequal fifth valuations as a regression test.
    verify(116, 48, {1: [-21, -21, -15, -12, 1], -1: [-21, -21, -15, -12, -3]})
