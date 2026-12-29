"""Weights 50, 398 and the T3 difference control for CONTI_GRAF_TWO.md.
CPython 3.12.3, python-flint 0.9.0. All calculations are exact.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, factorial, inf, lcm

from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly, nmod_poly

from check_ghost_two import Poly, check, entry, ghost, omega, slopes, v
from check_krw_two import coefficients, level_two
from check_l_invariants_two import characteristic, thresholds

# Each tuple gives the centre modulo 2^25 and the two Hensel valuations.
ROOTS = {
    1: [(20853060, 42, 16), (18637636, 41, 16), (30794436, 40, 14)],
    -1: [(11415876, 32, 7), (21291716, 33, 7)],
}


def certify(poly, data):
    check(len(data) == poly.degree(), "coverage")
    for x, u, w in data:
        check((v(poly(x)), v(poly.derivative()(x))) == (u, w), "Hensel input")
        check(u > 2*w and u-w >= 25, "Hensel precision")
    for a, b in combinations(data, 2):
        check(v(a[0]-b[0]) < 25, "overlap")


def restrictions(K):
    # Weight 4K+2, unscaled B^K A F^j. G2 in 4F for U, KR1's q series for T3.
    mat = [[entry(i, j, Poly(K), 1)[0]*fmpq(4)**(i-j)
            for j in range(1, K)] for i in range(1, K)]
    check(all(x.denominator == 1 for row in mat for x in row), "U denominator")
    T = level_two(K, 1)[0]
    for sign in (1, -1):
        kernel, size = fmpz_mat([
            [int(x)-sign*2**(2*K)*(i == j) for j, x in enumerate(row)]
            for i, row in enumerate(mat)]).nullspace()
        V = fmpq_mat([[kernel[i, j] for j in range(size)] for i in range(K-1)])
        check(V.rank() == size, "rank")
        A = (V.transpose()*V).inv()*V.transpose()*T*V
        check(V*A == T*V, "T3 restriction")
        p = A.charpoly()
        check(all(x.denominator == 1 for x in p.coeffs()), "T3 denominator")
        yield V, A, fmpz_poly([int(x) for x in p.coeffs()])


def coordinates(V, A, p, x):
    # Apply p(T)/(T-root) to a basis vector, in polynomial form over Z.
    size = V.ncols()
    matrices = [V]
    for j in range(size-1, 0, -1):
        matrices.append(matrices[-1]*A+p[j]*V)
    den = lcm(*(int(B.numer_denom()[1]) for B in matrices))
    integers = [B*den for B in matrices]
    check(all(t.denominator == 1 for B in integers for t in B.entries()), "clearing")
    U = [fmpz_poly([int(B[i, 0]) for B in reversed(integers)]) for i in range(11)]
    w = v(p.derivative()(x))
    values = [int(f(x)) for f in U]
    r = v(values[0])
    check(r < inf and v(p(x)) > 2*w and v(p(x))-w >= r+24 and min(map(v, values)) == r,
          "normalized vector precision")
    inv = pow(values[0] >> r, -1, 2**24)
    return [((y >> r)*inv) % 2**24 for y in values]


def split():
    even = []
    vectors = []
    centres = [3067606124274732646792190566046367790151987845702496580,
               4364326206597277289826807411118518403558125317647118660]
    for sign, (V, A, p), centre in zip((1, -1), restrictions(12), centres, strict=True):
        data = ROOTS[sign]
        certify(p, data)
        check(centre % 2**25 == data[0][0], "refined root")
        vectors.append(coordinates(V, A, p, centre))
        print(f"U sign {sign:+}, T3 polynomial {p}")
        if sign == 1:
            try:
                certify(p, data[:2]+data[:1])
            except AssertionError as exc:
                check(exc.args[0] == ("overlap",), "wrong rejection")
            else:
                raise AssertionError("duplicated root accepted")
        even.append([x for x, _, _ in data if (x-1-3**49) % 256 == 0])
    pairs = [(x, y) for x in even[0] for y in even[1] if v(x-y) >= 13]
    check(pairs == [(20853060, 11415876)], "deep pair", pairs)
    x, y = pairs[0]
    check(x % 8192 == y % 8192 == 4420 and v(x-y) == 20, "T3 comparison")
    check(vectors == [[1, 144, z, 5566464, 12582912] + [0]*6 for z in (4083200, 11423232)],
          "Fourier coordinates", vectors)
    check(min(v(a-b) for a, b in zip(*vectors)) == 20, "full congruence depth")
    print("Full weight-50 Fourier congruence has exact depth 20")
    print("Both split, T3 = 4420 mod 8192 on the deep pair, difference valuation 20")


def signed_units():
    # As in BP2, but retain the scaled polynomial and lift the unique unit.
    D, c, order = 26, 24, 3
    H = ghost(Poly(25), omega, 3)-3*c
    bits = c*D+D+32
    coeff = characteristic(12, 1, D, order, bits)
    arithmetic = bits-v(factorial(D))-c*D

    def lower(i):
        return Fraction(63, 16)*(i*(i-1)//2+D+1)-(c+1)*i

    check(lower(c+2) > lower(c+1), "tail minimum")
    tail = min(lower(i) for i in range(1, c+2))-4*order
    check((H, arithmetic, tail) == (-47, 35, 2), "precision")
    units = []
    for sign, a in [(1, 3), (-1, 2)]:
        b = 5-a
        heights, pol = [], []
        for j in range(a+1):
            value = sum(row[j]*sign**i*(-1)**(a-j)*comb(i, a-j)*2**(c*(D-i))
                        for i, row in enumerate(coeff))
            obs = v(value)-c*D
            scale = H+b-11*j
            check(obs < min(arithmetic, tail) and obs >= scale, "observed valuation")
            check(min(arithmetic, tail) >= scale+16, "unit precision")
            heights.append(obs-H-b-j)
            pol.append((-1)**j*(value >> (c*D+scale)) % 65536)
        expected = [-12, -9] + ([-3] if a == 3 else [])
        check(slopes(heights, 100) == expected, "signed slopes")
        f = fmpz_poly(pol[::-1])
        check(f(1) % 2 == 0 and f.derivative()(1) % 2 == 1, "unit lift")
        x = 1
        for bit in range(1, 16):
            if f(x) % (2 << bit):
                x += 1 << bit
        check(f(x) % 65536 == 0, "root")
        units.append(x)
        print(f"U sign {sign:+}, slopes {expected}, 4096 L = {x} mod 65536")
    check(units == [44401, 38287] and v(sum(units))-12 == -4, "cancellation")


def double():
    # A T3 test of (10) at a double valuation with p > E and two rational lines.
    check(thresholds(99, 1, 32)[:3] == [69, 69, 63], "weight 398 depths")
    f, g = (p for _, _, p in restrictions(99))
    check(f.degree() == g.degree() == 17, "weight 398 dimensions")
    x = fmpz_poly([0, 1])
    def count_local(poly, depth=0):
        check(depth < 32, "root search cutoff")
        total = 0
        for bit in (0, 1):
            if poly(bit) % 2:
                continue
            if poly.derivative()(bit) % 2:
                total += 1
            else:
                q = poly(2*x+bit)
                shift = min(v(c) for c in q.coeffs())
                total += count_local(fmpz_poly([int(c) >> shift for c in q.coeffs()]),
                                     depth+1)
        return total

    check(all(421 % n for n in range(2, 21)), "auxiliary prime")
    for p in (f, g):
        mod = nmod_poly([int(c) % 421 for c in p.coeffs()], 421)
        X = nmod_poly([0, 1], 421)
        Y = X
        for i in range(17):
            Y = pow(Y, 421, mod)
            if not i:
                check((Y-X).gcd(mod).degree() == 0, "linear factor")
        check(Y == X, "Frobenius")
        check(count_local(p) == 11, "rational line count")
    print("Both degree-17 T3 polynomials irreducible mod 421, 11 Q2 roots each")
    # R(y) = Res_x(f(x),g(x + 2^72 y)). Its j-th falling coefficient
    # has valuation >= 72j, so j >= 45 cannot affect the reported minimum.
    values = [int(f.resultant(g(x+(i << 72)))) for i in range(45)]
    heights = []
    while values:
        heights.append(v(values[0])-v(factorial(len(heights))))
        values = [b-a for a, b in zip(values, values[1:])]
    check(heights[:3] == [3177, 3163, 3163] and min(heights[3:]) > 3163,
          "cross differences", heights)

    def root(p, a):
        # The seed is for generation only. Certify the resulting Hensel ball.
        d = v(p.derivative()(a))
        check(v(p(a)) > d, "seed")
        b = (a-(int(p(a)) >> d)*pow(int(p.derivative()(a)) >> d, -1, 2**192)) % 2**192
        t, w = v(p(b)), v(p.derivative()(b))
        check(t > 2*w and t-w >= 90, "simple rational root")
        return b

    plus = [root(f, a) for a in (41616877071119877901446838996,
                                 16882634469546760818039621332)]
    minus = [root(g, a) for a in (78186278651552603121721309908,
                                  4906410837534436898812888788)]
    table = [[v(a-b) for b in minus] for a in plus]
    check(table == [[79, 10], [10, 79]], "T3 pairs", table)
    print("Weight 398, exactly two cross differences of valuation >= 72, matrix", table)


if __name__ == "__main__":
    for parity in (0, 1):
        coefficients(3, parity)
    split()
    signed_units()
    double()
