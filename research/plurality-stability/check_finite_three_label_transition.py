"""Directed enclosures for the finite three-label switch, Sections 7 and 9.

Run with assertions enabled and python-flint 0.8.0. Uses the limiting root
certificate in check_three_label_transition.py. All inputs are in these files.
"""

from check_three_label_transition import (
    R,
    pi,
    P,
    p0,
    k,
    ray,
    crossing,
    root_box,
    drift,
    inside,
)

p = R(1) / 3


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def apply(matrix, x):
    a, b, d = matrix
    return (a * x[0] + b * x[1], b * x[0] + d * x[1])


def moments(f, g, offset):
    # Ray coordinate u >= 0 with density proportional to exp(-u^2/2+offset*u).
    m = [f, g]
    for j in range(2, 5):
        m.append(offset * m[-1] + (j - 1) * m[-2])
    return m


def data(r, angle, c, lam):
    S, co, F, g = ray(r, angle)
    C = -co
    l = p0 * P(-r)
    A, B = l + C * F, S * F
    Y = S * (r * F - C * g)
    side, bottom = (A, B), (R(0), -2 * B)
    tau, normal = (S, -C), (C, S)
    vertex = (R(0), r)
    I = moments(F, g, r * C)
    V = moments(l, k(r) - r * l, -r)

    def flux(b, direction, inward, m):
        z, u = dot(b, vertex), dot(b, direction)
        return dot(b, inward) * (
            (z * z - dot(b, b)) * m[0] + 2 * z * u * m[1] + u * u * m[2]
        )

    hr = flux(side, tau, normal, I) + flux(side, (0, 1), (1, 0), V)
    hb = -2 * flux(bottom, tau, normal, I)

    def cell(b, D, hermite):
        t = dot(b, b)
        E = (c * t).exp()
        u = 2 * c * t
        M = tuple(
            c * (p * y - z)
            for y, z in zip(D, (b[0] ** 2, b[0] * b[1], b[1] ** 2), strict=True)
        )
        Mb = apply(M, b)
        G = 2 * c * dot(b, Mb) - c * t
        trace_square = M[0] ** 2 + 2 * M[1] ** 2 + M[2] ** 2
        second = (
            (2 * c) ** 3 * p * p * hermite / 6
            - (u + 2) * 2 * c * c * p * dot(b, apply(D, b))
            + u**3 / 3
            + u * u
            + G * G / 2
            + trace_square
            + 4 * c * dot(Mb, Mb)
        )
        fixed = E * (second + lam * (t * G + 2 * G / c + t) + lam**2 * t * t / 2)
        # Nonconstant coefficients of W^[1] + lambda * partial_c ell along the ray.
        z, d = dot(b, vertex), dot(b, tau)
        linear = E * ((G - u - 1 + lam * t) * d + 2 * dot(Mb, tau) + 2 * p * c * z * d)
        quadratic = E * p * c * d * d
        return fixed, E, linear, quadratic

    right = cell(side, (C * S * g, S * S * g, Y), hr)
    low = cell(bottom, (-2 * C * S * g, R(0), -2 * Y), hb)
    fixed = 2 * right[0] + low[0]
    Er, Eb = right[1], low[1]
    length = Er * A / C
    assert (length * S).overlaps((Er + 2 * Eb) * B)

    # a_right = j*tau and a_bottom = j*(0,2C).
    def response(E, b, v):
        return E * (dot(v, tau) + 2 * c * dot(b, tau) * dot(b, v))

    feedback = response(Er, side, tau) - response(Eb, bottom, (0, 2 * C))
    linear, quadratic = right[2] - low[2], right[3] - low[3]
    assert quadratic.overlaps(p * c * (Er * dot(side, tau)) ** 2 * (1 / Er - 1 / Eb))
    var = I[2] - I[1] ** 2 / F
    cov = I[3] - I[1] * I[2] / F
    var2 = I[4] - I[2] ** 2 / F
    assert length - feedback * var > 0
    j = (linear * var + quadratic * cov) / (length - feedback * var)
    gain = (
        2
        * c
        * (
            linear * j
            + quadratic * ((linear + feedback * j) * cov + quadratic * var2) / length
        )
    )
    curvature = -2 * quadratic / length
    return fixed, gain, curvature


def main():
    r, angle = root_box(107476336491, 107476336495, 2)
    _, c, _ = crossing(r, angle)
    center, _ = drift(R(0), 2 * pi / 3, c)
    shifted, slope = drift(r, angle, c)
    lam = (center - shifted) / slope
    inside("first correction", lam, "305.1838", "305.1841")
    f0, g0, h0 = data(R(0), 2 * pi / 3, c, lam)
    f1, g1, h1 = data(r, angle, c, lam)
    assert g0.contains(0) and h0.contains(0)
    denom = slope * (c * 3 / (8 * pi)).exp()
    assert denom > 0
    inside("curvature coefficient", h1, "0.21608104", "0.21608106")
    inside("normalized gain over the fixed displaced fan", g1, "52.740", "52.742")
    inside("fixed shapes only", (f0 - f1) / denom, "3293.38", "3293.42")
    inside("second correction", (f0 - f1 - g1) / denom, "3232.67", "3232.71")
    print("All directed comparisons passed.")


if __name__ == "__main__":
    main()
