"""Exact controls for signed L-invariant slopes and residues. CPython 3.12.3, python-flint 0.9.0."""
from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from math import comb, factorial, inf, prod

from flint import fmpq, fmpq_mat, fmpz_mod_ctx, fmpz_mod_mat, nmod_mat, nmod_poly

from check_ghost_two import Poly, check, entry, ghost, omega, slopes, v


def thresholds(K, e, d):
    heights = [0]
    for i in range(d+1, (K+1)//2):
        r = K-2*i
        # BP2 (1) with v(q!) = q - wt(q).
        q = i-r+e-1
        E = (2*r+1+q.bit_count()-(q+3*r).bit_count()
             + r.bit_count()+(r-1).bit_count())
        heights.append(heights[-1]-E)
    return [-a for a in slopes(heights, inf)]


def corner(K, e, first, length, depth):
    """Reduction of 2^(depth-c) B_I'(K) on the left block at one merger."""
    c = 2*K+e-1
    indices = range(first, first+length)
    check(2*indices[-1] < K and 3*first+e > K, "left block")

    def rising(x, n, step=1):
        return prod(x+j*step for j in range(n))

    def derivative(i):
        # BC1 (4). Only the unique factor K-Z can contribute a derivative.
        offsets = range(2*i+1, 3*i+e)
        check(K in offsets, "missing zero", K, i)
        num = -factorial(i)*rising(2*i+1-2*K, i, 2)*prod(h-K for h in offsets if h != K)
        den = factorial(2*i)*rising(3*i+1-e-2*K, i-1+e)
        return fmpq(num, den)*fmpq(2)**(5*i+e-1+int(depth)-c)

    def triangular(i, j, upper):
        # BC1 (5), with the odd step-two denominator from M16 (27).
        r = j-i
        if r <= 0 or (upper and r > i):
            return int(i == j)
        h, z = (i, 2*K) if upper else (i-K, K)
        end = j if upper != bool(e) else i
        return fmpq(2**r*rising(h-r+1, 2*r)*rising(3*i+1-z, r-1)*(3*end-z),
                    factorial(r)*rising(2*i+1-K, r)*rising(2*i+1-2*K*upper, r, 2))

    L = fmpq_mat([[triangular(j, i, False) for j in indices] for i in indices])
    D = fmpq_mat([[derivative(i) if i == j else 0 for j in indices] for i in indices])
    R = fmpq_mat([[triangular(i, j, True) for j in indices] for i in indices])
    block = L*D*R
    check(all(x.denominator % 2 for x in block.entries()), "nonintegral corner", K, first)
    M = nmod_mat([[int(x.numerator) % 2 for x in row] for row in block.tolist()], 2)
    check(M.det(), "singular corner", K, first)
    return M


def faces(K, e, d, tau, min_width=1):
    """First index (zero based within each sign), depth and reduced matrix."""
    j = 0
    for depth, group in groupby(tau):
        if depth <= K.bit_length()-1:
            break
        check(depth.denominator == 1, "nonintegral depth", K, e, depth)
        length = sum(1 for _ in group)
        if length >= min_width:
            yield j, depth, corner(K, e, d+j+1, length, depth)
        j += length


def quartic():
    x = nmod_poly([0, 1], 2)
    phi = x**4+x**3+x**2+x+1
    # Degree four, no root and no irreducible quadratic divisor.
    check(phi(0) and phi(1) and phi % (x**2+x+1), "reducible quartic")
    for k in (12350, 12356):
        K, e = divmod(k//2, 2)
        d = (K-e)//3
        tau = thresholds(K, e, d)
        j, p, M = next(faces(K, e, d, tau))
        check((j, p, M.nrows(), len(tau), tau[6]) == (0, 2058, 6, 515, 2042), "first face", k)
        ones = {(i, 5-i) for i in range(6)} | {(0, 0), (0, 1), (1, 0)}
        check(all(int(M[i, j]) == int((i, j) in ones) for i in range(6) for j in range(6)),
              "reflected corner", k)
        f = M.charpoly()
        check(f == (x+1)**2*phi and f % phi**2, "simple quartic", k)
        print(f"k={k}, first six per sign at {-p-2}, factor {f}, next depth {tau[6]}")


def first_weights():
    """Test LF3 through the first quartic. Skip faces too short for the target."""
    first = {}
    counts = Counter()
    for k in range(12, 12351, 2):
        K, e = divmod(k//2, 2)
        d = (K-e)//3
        tau = thresholds(K, e, d)
        for j, p, M in faces(K, e, d, tau, 2 if k <= 62 else 4):
            if M.nrows() >= 4:
                counts[M.nrows()] += 1
            for factor, _ in M.charpoly().factor()[1]:
                if factor.degree() >= 2:
                    first.setdefault(factor.degree(), k)
    check(counts == {4: 1556, 5: 3, 6: 1}, "long faces", counts)
    check(first == {2: 62, 4: 12350}, "first weights", first)
    print(f"Through 12350, long faces by width {dict(counts)}, first weights {first}")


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
    blocks = list(faces(K, e, d, tau))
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
        for left, p, M in blocks:
            # F_2 has just one nonzero scalar. Test every point on the chord.
            width = M.nrows()
            h = heights[left]
            f = nmod_poly([int(heights[left+j] == h-j*(p+2))
                           for j in range(width+1)][::-1], 2)
            check(f == M.charpoly(), "signed face", k, sign, p, f)
            if width > 1:
                print(f"k={k}, U sign {sign:+}, at {-p-2}, factor {f}")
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
    # Interior repeated faces. Both require the earlier T factor in LF1 (5).
    verify(94, 32)
    verify(142, 48)
    quartic()
    first_weights()
