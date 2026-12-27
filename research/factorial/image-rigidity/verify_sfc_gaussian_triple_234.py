"""Interval and integer certificate for the confluent Gaussian triple, orders 2, 3, 4."""

from math import comb

from flint import acb_mat, acb_poly, arb, arb_mat, ctx, fmpz_mat, fmpz_poly

if not __debug__:
    raise RuntimeError("The certificate requires assertions")


def normalized_resultant(a, b):
    """Evaluate (3) at positive nodes by the chart (4)."""
    x, y, z = [(-t * t / 24).exp() for t in (a, b, a + b)]
    X, Y, Z = x**6, y**6, z**6
    d = 1 - X**2
    r = Z - X * Y
    det = d * (1 - Y**2) - r * r
    w = acb_poly([0, 2 * (d / det).sqrt()])
    u = acb_poly([1, 0, -1]) * (1 / d.sqrt()) - w * (r / d)
    v = acb_poly([1j, 0, 1j]) - u * X - w * Y
    U, V, W = u * u, v * v, w * w
    f = (
        U * u
        + V * v
        + W * w
        + 3 * (u * v * (u + v) * x**8 + v * w * (v + w) * y**8 + u * w * (u + w) * z**8)
        + 6 * u * v * w * (x * y * z) ** 4
    )
    g = (
        U * U
        + V * V
        + W * W
        + 4 * (u * v * (U + V) * x**9 + v * w * (V + W) * y**9 + u * w * (U + W) * z**9)
        + 6 * (U * V * x**12 + V * W * y**12 + U * W * z**12)
        + 12
        * u
        * v
        * w
        * (x * y * z) ** 3
        * (u * (x * z) ** 3 + v * (x * y) ** 3 + w * (y * z) ** 3)
    )
    M = acb_mat(14, 14)
    for shift, h, t in [(0, f, 8), (8, g, 6)]:
        c = [h[i] for i in range(15 - t)]
        for i in range(t):
            for j, l in enumerate(c):
                M[shift + i, i + j] = l
    value = M.det()
    assert value.imag.contains(0)
    R = value.real
    return R * (det * (1 + 1 / a**2) * (1 + 1 / b**2) * (1 + 1 / (a + b) ** 2)) ** 12


def grid():
    """Interpolate on the zeros of T_512 in each variable."""
    N = 512
    ctx.prec = 352
    cos = [(arb(i) / (2 * N)).cos_pi() for i in range(4 * N)]
    pts = [4 * (1 + cos[2 * i + 1]) for i in range(N)]
    g = arb_mat(N, N)
    for i, a in enumerate(pts):
        for j in range(i, N):
            g[i, j] = g[j, i] = normalized_resultant(a, pts[j])
    trans = arb_mat(
        [
            [cos[(2 * i + 1) * k % (4 * N)] * (2 if k else 1) / N for i in range(N)]
            for k in range(N)
        ]
    )
    ctx.prec = 192
    M = trans * g * trans.transpose()
    return M


def exact(M):
    """Round once, bounding the uniform error by a coefficient sum."""
    d, bits = 128, 100
    ctx.prec = 192
    V = fmpz_mat(d + 1, d + 1)
    error = arb(0)
    for i in range(M.nrows()):
        for j in range(M.ncols()):
            v = M[i, j]
            if max(i, j) <= d:
                V[i, j] = (v.mid() * 2**bits).floor().unique_fmpz()
                v -= arb(V[i, j]) * arb((1, -bits))
            error += abs(v)
    assert error < arb((1, -48))
    return V


def basis(d, m):
    """Columns are (m(1+t))^d T_k(y/(m(1+t))) in ascending order."""
    t = fmpz_poly([0, 1])
    l = m * (1 + t)
    ell = [l**j for j in range(d + 1)]
    rows = []
    for j in range(m):
        y = (2 * j - m) + (2 * j + 2 - m) * t
        prev, cur = fmpz_poly([]), fmpz_poly([1])
        vals = []
        for k in range(d + 1):
            poly = cur * ell[d - k]
            vals.append(poly.coeffs() + [0] * (d + 1 - poly.length()))
            if k == 0:
                prev, cur = cur, y
            else:
                prev, cur = cur, 2 * y * cur - ell[2] * prev
        rows.extend(fmpz_mat(vals).transpose().tolist())
    return fmpz_mat(rows)


def square():
    # Exponential bound used in the ellipse and the interpolation tail.
    assert arb(81).exp() < 2**117
    assert 3**12 * 24**24 < 2**130
    assert 2 * 2**284 * 5**512 * 8 * 1025**2 * 2**38 < 3 * 8**512
    M = exact(grid())
    M[0, 0] -= 2**70
    A = basis(128, 4)
    product = A * M * A.transpose()
    assert product.nrows() == 516 and product.ncols() == 516
    assert all(x > 0 for x in product.entries())
    print(
        "Square: 512 x 512 nodes, rounding and truncation below 2^-48, 266256 positive integers"
    )


def powers(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


def pair(u):
    x = u**6
    # Cancel 1-u in B and (1-u^3)^2 in E.
    g = sum(u**j for j in range(8)) / sum(u**j for j in range(6))
    a = 2 * (1 + 3 * u**8) / ((2 + 2 * x) * (2 + 2 * x).sqrt())
    b = 3 * g / (2 + 2 * x).sqrt()
    c = (1 + 4 * u**9 + 3 * x * x) / (2 * (1 + x) ** 2)
    v = u**3
    e = (1 + 2 * v + 3 * v**2) / (2 * (1 + v) ** 2)
    return [
        {(2, 0): arb(1), (0, 2): arb(1)},
        {(3, 0): a, (1, 2): b},
        {(4, 0): c, (2, 2): arb(3), (0, 4): e},
    ]


def residual(u):
    """Upper bound for ||T R - I||_infinity in the large-gap proof."""
    T = arb_mat(36, 36)
    indices = powers(7)
    k = 0
    for m, row in enumerate(pair(u), 2):
        for alpha in powers(7 - m):
            if m != 2 and alpha[2] > 1:
                continue
            if m == 4 and alpha == (2, 0, 1):
                continue
            for i, j, l in powers(m):
                if l == 0:
                    v = row.get((i, j), arb(0))
                elif l == m:
                    v = arb(1)
                else:
                    v = arb(0, (comb(m, i) * comb(m - i, j), -18))
                T[indices.index((i + alpha[0], j + alpha[1], l + alpha[2])), k] = v
            k += 1
    assert k == 36
    R = T.mid().inv()
    S = T * R
    return max(
        sum(abs(S[i, j] - int(i == j)) for j in range(36)).upper() for i in range(36)
    )


def exterior():
    ctx.prec = 100
    for m in (2, 3, 4):
        assert 16 ** (m - 1) * (-arb(32) * (m - 1) / m).exp() < arb((1, -18))
    n = 1024
    for k in range(n):
        assert residual(arb(2 * k + 1, 1) / (2 * n)) < arb(3) / 4
    print("Exterior: 1024 intervals, every residual norm below 3/4")


if __name__ == "__main__":
    exterior()
    square()
