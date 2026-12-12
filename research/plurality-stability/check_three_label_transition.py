"""Ball proof of the balanced three-label exponential centroid transition.

Run with assertions enabled and python-flint 0.8.0. All inputs are below.
See THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md for the reductions and bounds.
"""

from collections import Counter
from flint import arb_series as Series
from flint import arb as R, arb_poly, ctx
from functools import lru_cache
import math

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 220
pi = R.pi()
K = 1 / (2 * pi)
p0 = K.sqrt()


def k(r):
    return K * (-r * r / 2).exp()


def P(x):
    return (1 + (x / R(2).sqrt()).erf()) / 2


def ray(r, u):
    sn, cs = u.sin_cos()
    f = p0 * (-((r * sn) ** 2) / 2).exp() * P(-r * cs)
    return sn, cs, f, k(r) - r * cs * f


@lru_cache(maxsize=32)
def table(rnum, rden):
    r = R(rnum) / rden
    assert 0 <= rnum <= 3 * rden and rden > 0
    kap = k(r)
    # Integrate the first N terms of the ray-density expansion in cos(theta).
    # I_i = integral_0^r k(s) s^i ds, J_i = integral_0^infty exp(-x^2/2)x^i dx/i!.

    N = 96
    I = [(P(r) - R(1) / 2) * p0, K - kap]
    J = [1 / (2 * p0), R(1)]
    for i in range(2, N):
        I.append((i - 1) * I[-2] - kap * r ** (i - 1))
        J.append(J[-2] / i)
    co = [(-1) ** i * I[i] * J[i] for i in range(N)]
    pol = arb_poly(co)
    fl = list(reversed([float(x) for x in co]))

    def quant(num, den):
        if not num:
            return R(0)
        if num * 2 == den:
            return pi
        assert 0 < 2 * num < den
        if not rnum:
            return 2 * pi * num / den
        # Float bisection proposes a point only. Bound its actual residual
        # including the analytic tail, then use min_theta g(r,theta).
        v = num / den
        lo, hi = 0.0, math.pi
        for _ in range(51):
            mid = (lo + hi) / 2
            c = math.cos(mid)
            a = 0.0
            for x in fl:
                a = c * a + x
            if mid / math.tau - math.sin(mid) * a < v:
                lo = mid
            else:
                hi = mid
        z = R(mid)
        assert 0 < z < pi and kap - r * p0 * P(-r) > 0
        diff = (K * z - z.sin() * pol(z.cos()) - R(num) / den).abs_upper() + R(
            2**24
        ) / 2**N
        return z + R(0, diff / (kap - r * p0 * P(-r)))

    return quant


@lru_cache(maxsize=65536)
def q(i, M, j, N):
    """Angle with mass j/(6N) at radius i/M."""
    g = math.gcd(i, M)
    h = math.gcd(j, N)
    if g != 1 or h != 1:
        return q(i // g, M // g, j // h, N // h)
    return table(i, M)(j, 6 * N)


def strip(i, M, N):
    # For every u in [j/(6N),(j+1)/(6N)], enclose the angles
    # at radii throughout [i/M,(i+1)/M] by the two monotone corners.
    a0 = R(i) / M
    r = a0.union(R(i + 1) / M)

    def angle(j):
        return q(i, M, j, N).union(q(i + 1, M, j + 1, N))

    dd = ee = R(0)
    for j in range(N):
        if R(j) / (6 * N) > P(-a0) / 2:
            break
        t = angle(j)
        a = angle(2 * N + j)
        b = angle(2 * N - j - 1)
        if b + t > pi:
            break
        st, ct, l, g = ray(r, t)
        sa, ca, F, ga = ray(r, a)
        sb, cb, G, gb = ray(r, b)
        if not (ga > 0 and gb > 0 and g > 0):
            return False
        d = sa + sb
        e = ((ct * l - ca * F) / ga + (ct * l - cb * G) / gb) / (2 * g)
        # Enclose the average over the prefix through u, including any
        # fractional final cell. Both running sums use the same cell width.
        D = d if not j else (dd / j).union((dd + d) / (j + 1))
        E = e if not j else (ee / j).union((ee + e) / (j + 1))
        dd += d
        ee += e
        h = (a + b) / 2
        S, C = h.sin_cos()
        C = -C
        # e=t-(a-b)/2 = r*u*E
        ru = r * R(2 * j + 1, 1) / (12 * N)
        w = (ru * E).intersection(t - (a - b) / 2)
        X = E * w.sinc()
        y = w.cos()
        L = F + G
        num = D * S * y + L * C * X
        sm = L * S * y + ru * D * C * w.sin()
        delta = 2 * l * L * S * X - D * (L + 2 * l * C * y)
        if not (num > 0 and sm > 0):
            return False
        # Stationarity forces c >= cap. Use either a second stationarity
        # identity or the two large contributions available from slabs.
        if delta <= 0:
            continue
        cap = (2 * num / (sm * delta.upper())).lower()
        if not (cap.is_finite() and cap > 0 and l > 0 and G > 0):
            return False
        x = F * F + l * l - 2 * F * l * (a - t).cos()
        z = G * G + l * l - 2 * G * l * (b + t).cos()
        w0 = (F - G) ** 2 + 4 * F * G * S * S
        if x - w0 > 0 and cap * (x - w0) > (2 * G / l).log():
            continue
        H = R("0.13220479")
        if sum((cap * (v - H).upper().min(R(0))).exp() for v in [x, z, w0]) < 2:
            continue
        return False
    return True


def angular(i, M, N):
    if strip(i, M, N):
        acount[M] += 1
        return
    assert M < 6400, (i, M, N)
    angular(2 * i, M * 2, N * 2)
    angular(2 * i + 1, M * 2, N * 2)


def jet(r, b):
    # Taylor coefficients along the balanced symmetric branch.
    R0 = Series([r, 1], 4)
    coeff = [b]
    for j in range(1, 5):
        S, co, F, g = ray(R0, Series(coeff, 4))
        if j < 4:
            coeff.append((S * F / g)[j - 1] / j)
    C = -co
    l = p0 * P(-R0)
    T = l * l + F * F + 2 * F * l * C
    Q = 4 * F * F * S * S
    P0 = (2 * C * F / l).log()
    D = T - Q
    J = P0.derivative() * D - P0 * D.derivative()
    return J, P0, D, T, Q


def signs(i, M):
    r = (R(i) / M).union(R(i + 1) / M)
    b = q(i, M, 2, 1).union(q(i + 1, M, 2, 1))
    J, *_ = jet(r, b)
    if i * 10 < M:
        return J[2] < 0
    if i * 5 >= 3 * M and (i + 1) * 5 <= 4 * M:
        return J[1] > 0
    if i * 5 < 3 * M:
        return J[0] < 0
    return J[0] > 0


acount, scount = Counter(), Counter()


def symmetric(i, M):
    if signs(i, M):
        scount[M] += 1
        return
    assert M < 100000, (i, M)
    symmetric(2 * i, M * 2)
    symmetric(2 * i + 1, M * 2)


def crossing(r, b):
    J, L, D, T, Q = jet(r, b)
    c = L[0] / D[0]
    u = 3 / (8 * pi)
    gap = 2 * (c * (T[0] - u)).exp() + (c * (Q[0] - u)).exp() - 3
    return J[0], c, gap


def root_box(lo, hi, idx):
    # Radii are rationals with denominator 10^11.
    assert lo < hi
    den = 10**11
    a, b = R(lo) / den, R(hi) / den
    qa, qb = q(lo, den, 2, 1), q(hi, den, 2, 1)
    assert crossing(a, qa)[idx] < 0 < crossing(b, qb)[idx]
    return a.union(b), qa.union(qb)


def drift(r, b, c):
    # The O(1/m) correction and the derivative, normalized by exp(c*u).
    S, co, F, g = ray(r, b)
    C = -co
    l = p0 * P(-r)
    A, B = l + C * F, S * F
    y = S * (r * F - C * g)
    side = A * A * C * S * g + 2 * A * B * S * S * g + B * B * y
    bottom = -8 * B * B * y
    t, z = A * A + B * B, 4 * B * B
    u = 3 / (8 * pi)

    def term(v, x):
        return (c * (v - u)).exp() * (2 * c * c * x / 3 - c * v - 2 * c * c * v * v)

    value = 2 * term(t, side) + term(z, bottom)
    slope = 2 * (c * (t - u)).exp() * (t - u) + (c * (z - u)).exp() * (z - u)
    return value, slope


def inside(name, x, lo, hi):
    assert R(lo) < x < R(hi), (name, x)
    print(lo, "<", name, "<", hi)


def main():
    # Basic controls and constants used in the analytic tail.
    h = R("0.43072730")
    assert P(h) > R(2) / 3 and K * (-h * h).exp() > R("0.13220479")
    assert P(-R(2)) < R("0.024") and P(-R(1) / 2) < R("0.31")
    assert p0 * (-R(1) / 8).exp() * P((R(15) / 4).sqrt()) > R("0.34")
    assert p0 < R("0.4") and 2 / p0 < 6
    assert (R(15)).log() < R("2.8")
    assert 3 * p0 * (R(27) / 2).exp() < 2**23
    assert q(0, 1, 2, 1).overlaps(2 * pi / 3)
    # The horizontal ray has mass Phi(-r)/2 at radius r.
    assert q(1, 1, 1, 2) > pi / 2 and q(1, 1, 1, 3) < pi / 2
    for i in range(200):
        angular(i, 100, 80)
    for i in range(300):
        symmetric(i, 100)
    for name, count, start in [("angular", acount, 200), ("symmetric", scount, 300)]:
        from fractions import Fraction

        assert sum(Fraction(n, M) for M, n in count.items()) == Fraction(start, 100)
        print(name, "accepted strips by reciprocal width", dict(sorted(count.items())))
    J, L, D, T, Q = jet(R(0), 2 * pi / 3)
    assert D[0].contains(0) and L[0].contains(0) and D[1] > 0
    assert T[0].overlaps(3 / (8 * pi)) and Q[0].overlaps(3 / (8 * pi))
    inside("central stability limit", L[1] / D[1], "37.73158994", "37.73158995")
    r0, b0 = root_box(69647118217, 69647118221, 0)
    inside("minimum stationary c", crossing(r0, b0)[1], "28.43812570", "28.43812575")
    r, b = root_box(107476336491, 107476336495, 2)
    mid = crossing(r, b)[1]
    # The stationary c is increasing here. Use endpoint values for sharper bounds.
    low = crossing(R(107476336491) / 10**11, q(107476336491, 10**11, 2, 1))[1]
    high = crossing(R(107476336495) / 10**11, q(107476336495, 10**11, 2, 1))[1]
    c = low.union(high).intersection(mid)
    inside("transition radius", r, "1.0747633649", "1.0747633650")
    inside("transition c", c, "29.660739599", "29.660739600")
    center, _ = drift(R(0), 2 * pi / 3, c)
    shifted, slope = drift(r, b, c)
    assert slope > 0 and center > shifted
    inside("window correction", (center - shifted) / slope, "305.1838", "305.1841")
    print("All directed comparisons passed.")


if __name__ == "__main__":
    main()
