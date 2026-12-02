"""Exact cubic-q marked-norm chart and Hermite interpolation certificates.

Run with SageMath 10.9 from the repository root. This certifies the displayed
local calculations, the rational one-row chart, and its infinity convention.
It does not produce a rational three-row deformation or a simple Jacobian.
"""
from sage.all import (QQ, PolynomialRing, PowerSeriesRing, block_matrix, gcd,
                      matrix, vector, zero_matrix)

R = PolynomialRing(QQ, "t")
t = R.gen()
F = t**8-6*t**7-t**6+18*t**5+93*t**4-36*t**3-4*t**2+48*t+16
ROWS = [
    (t*t+5*t+7,
     t**6+2*t**5-13*t**4-52*t**3-49*t*t+38*t+22, (t+1)**2, QQ(-300)),
    (t*t+2,
     t**6-3*t**5-3*t**4-12*t**3+6*t*t-12*t-8, t*t, QQ(-200)),
    (t*t-4*t-2,
     t**6-7*t**5+5*t**4+20*t**3+50*t*t-52*t+40, (t-2)**2, QQ(24)),
]
EXPECTED_DETERMINANTS = [9917964518400000000, 22649241600000000,
                         -831979165027663872]
EXPECTED_R = [-20*t**3-140*t*t-370*t-370, -5*t*t+10, t*t-4*t+10]
EXPECTED_K = [t*t-8*t+28, t*t-3*t-7, t*t+t+1]


def coefficients(poly, length):
    return vector(QQ, [poly[j] for j in range(length)])


def hermite_row(ell, r, k):
    """Return f,g,q,c; ell and k are monic quadratics, deg(r)<=3.

    This only requires that c be invertible in the coefficient ring. The
    operations also work over truncated power series used for derivatives.
    """
    mod = ell**2
    q_numerator = r*r % mod
    c = q_numerator[2]
    q = q_numerator / c
    g = (r**3 % mod) / c + mod*k
    numerator = g*g-c*q**3
    f = numerator // mod
    assert f*mod == numerator
    return f, g, q, c


def check_linearization():
    M = matrix(QQ, 36, 44)
    auxiliary = []
    for i, (ell, g, q, c) in enumerate(ROWS):
        assert g*g-F*ell*ell == c*q**3
        assert gcd(g, ell*q) == 1
        # Order: ell0,ell1,g0,...,g5,q0,q1,u,c, with
        # q=u*t^3+t^2+q1*t+q0. Coefficients t^0,...,t^11.
        deriv = ([-2*F*ell, -2*F*ell*t] + [2*g*t**j for j in range(6)]
                 + [-3*c*q*q*t**j for j in (0, 1, 3)] + [-q**3])
        B = matrix([coefficients(d, 12) for d in deriv]).transpose()
        assert B.det() == EXPECTED_DETERMINANTS[i]
        auxiliary.append(B)
        for j in range(8):
            M[12*i:12*(i+1), j] = matrix(
                coefficients(-ell*ell*t**j, 12)).transpose()
        M[12*i:12*(i+1), 8+12*i:20+12*i] = B
    K = M.right_kernel().basis_matrix()
    assert M.rank() == 36 and K.nrows() == 8 and K[:, :8].rank() == 8
    print("Auxiliary determinants:", EXPECTED_DETERMINANTS)
    print("PASS: coefficient Jacobian 36x44, rank36; kernel8, f-projection8.")


def seed_chart():
    data = []
    for i, (ell, g, q, c) in enumerate(ROWS):
        mod = ell**2
        r = (g*q.inverse_mod(mod)) % mod
        assert r == EXPECTED_R[i]
        assert (r*r-c*q) % mod == (r**3-c*g) % mod == 0
        k = (g-(r**3 % mod)/c) // mod
        assert k == EXPECTED_K[i]
        ff, gg, qq, cc = hermite_row(ell, r, k)
        assert (ff, gg, qq, cc) == (F, g, q, c)
        data.append((ell, r, k))
    return data


def check_chart_derivatives(data):
    S = PowerSeriesRing(QQ, "s", default_prec=2)
    s = S.gen().add_bigoh(2)
    T = PolynomialRing(S, "t")
    z = T.gen()
    maps = []
    for ell, r, k in data:
        base = [T(a.list()) for a in (ell, r, k)]
        cols = []
        for j in range(8):
            moving = list(base)
            block, power = ((0, j) if j < 2 else
                            (1, j-2) if j < 6 else (2, j-6))
            moving[block] += s*z**power
            f, _, _, _ = hermite_row(*moving)
            assert all(f[j][0] == F[j] for j in range(9))
            cols.append(vector(QQ, [f[j][1] for j in range(8)]))
        D = matrix(cols).transpose()
        assert D.rank() == 8
        maps.append(D)
    Z = zero_matrix(QQ, 8, 8)
    matching = block_matrix([[maps[0], -maps[1], Z],
                             [maps[0], Z, -maps[2]]])
    K = matching.right_kernel().basis_matrix()
    assert matching.dimensions() == (16, 24) and matching.rank() == 16
    assert K.nrows() == 8 and (K[:, :8]*maps[0].transpose()).rank() == 8
    fixed_ell = block_matrix([[maps[0][:, 2:], -maps[1][:, 2:], Z[:, 2:]],
                              [maps[0][:, 2:], Z[:, 2:], -maps[2][:, 2:]]])
    assert fixed_ell.dimensions() == (16, 18) and fixed_ell.rank() == 16
    # The concrete r0 shift below changes moduli already to first order.
    # These are the three binary-octic PGL2 directions, normalized to keep
    # the t^8 coefficient equal to one.
    orbit = [F.derivative(), t*F.derivative()-8*F,
             (8*t-F[7])*F-t*t*F.derivative()]
    orbit_matrix = matrix([coefficients(p, 8) for p in orbit]).transpose()
    assert orbit_matrix.rank() == 3
    assert orbit_matrix.augment(maps[0][:, 2]).rank() == 4
    print("PASS: three rational one-row charts; matching Jacobian16x24 rank16;")
    print("      fixed-ell matching Jacobian16x18 rank16.")
    print("PASS: the one-row r0-shift family changes geometric moduli.")


def infinity_series(f, ell, g, precision=9):
    """Return z^6(g+ell*y) on the infinity-minus sheet, z=1/t."""
    S = PowerSeriesRing(f.base_ring(), "z", default_prec=precision)
    z = S.gen().add_bigoh(precision)
    ff = sum(f[j]*z**(8-j) for j in range(9))
    yy = ff.sqrt()
    assert yy[0] == 1
    return (sum(g[j]*z**(6-j) for j in range(7))
            -sum(ell[j]*z**(2-j) for j in range(3))*yy)


def check_infinity(data):
    for ell, g, q, c in ROWS:
        h = infinity_series(F, ell, g)
        assert h.valuation() == 6 and h[6] == c/2
    # A concrete rational curve on ONE row chart. Its cubic root at infinity
    # moves; its other two rows have not been lifted rationally.
    A = PolynomialRing(QQ, "s")
    s = A.gen()
    K = A.fraction_field()
    T = PolynomialRing(K, "t")
    ell, r, k = [T(p.list()) for p in data[0]]
    f, g, q, c = hermite_row(ell, r+s, k)
    assert c == -300-280*s and q[3] == 2*s/(15+14*s)
    assert f.is_squarefree()
    h = infinity_series(f, ell, g)
    assert h.valuation() == 3 and h[3] == c*q[3]**3/2
    # At s=0 the section z^3(g+ell*y) has a triple zero at infinity-minus:
    # z^6(g+ell*y) changes valuation from3 to6. This is the boundary divisor.
    f0 = R([a(s=0) for a in f])
    g0 = R([a(s=0) for a in g])
    assert f0 == F and g0 == ROWS[0][1]
    assert infinity_series(f0, ROWS[0][0], g0).valuation() == 6
    print("PASS: infinity-minus valuations0 at seed and -3 generically;")
    print("      one-row cubic root coefficient u=2s/(15+14s).")


if __name__ == "__main__":
    check_linearization()
    data = seed_chart()
    check_chart_derivatives(data)
    check_infinity(data)
    print("Internal exact checks passed; the rational three-row target remains open.")
