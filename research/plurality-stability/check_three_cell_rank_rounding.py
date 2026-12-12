"""Directed bounds in RR3, RR12 and RR15–RR16. Run with the repository .venv."""
from flint import arb, ctx

ctx.prec = 144
one = arb(1)
root2 = arb(2).sqrt()
phi0 = 1 / (2 * arb.pi()).sqrt()


def quantile(u):
    return root2 * (2 * u - 1).erfinv()


def density(z):
    return phi0 * (-z * z / 2).exp()


def primitive(u):
    z = quantile(u)
    return density(z) + u * z


def t_lower(m):
    return (quantile(one / 2 - m) - quantile(m)).max(0)


def verify():
    t0 = 4 * arb(3).log() / 3
    t1 = t0 + 500 * arb(2).log() / 199
    assert 3 * primitive(one / 3) < 2 * one / 3
    assert phi0 < one * 399 / 1000
    assert 1 / (2 * phi0) < one * 1254 / 1000
    assert t_lower(one / 3000) > t1
    # Geometric panels in m. The final upper endpoint is exactly 1/3.
    high = one / 3
    worst = arb(0)
    count = 0
    while not high < one / 3000:
        low = high * 999 / 1000
        t = t_lower(high)
        f = ((3 - (3 * t / 4).exp()) / 2).max(0)
        q = (2 * (-199 * (t - t0).max(0) / 500).exp() - 1).max(0)
        lip = arb(0) if t > t0 else 9 * one / 8
        j = density(quantile(high))
        g = primitive(low)
        # q bounds 1-lambda. The two gap lengths use different upper bounds.
        cost = (q / 2 + 2 * (f / 2 + 2 * lip * phi0) / (3 * low)
                + 2 * (2 * phi0 + j) / low**2
                * (q * high / (4 * phi0) + 2 * f * (phi0 - g) / 3))
        assert cost < 72, (low, high, cost)
        worst = worst.max(cost)
        high = low
        count += 1
    print(f"RR3: {count} directed panels, maximum upper estimate {worst}, below 72")


def verify_degree():
    # RR12 lower polynomial in t. Compute each coefficient before grouping.
    pi, r3 = arb.pi(), arb(3).sqrt()
    beta2 = 3 / (2 * pi**2) - 1 / (2 * pi * r3)
    assert 60 * one / 1000 < beta2 < 601 * one / 10000
    assert 3 / (2 * pi) * 65 / 1000 < 32 * one / 1000
    assert 7 * one / 6 * 32 / 1000 < 2 * beta2 / 3

    def product(a, b):
        out = [arb(0)] * (len(a) + len(b) - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                out[i+j] += u * v
        return out

    x = [0, 2, -1]
    xx = product(x, x)
    lower = [one, -one, one, -one / 2, one / 8]  # 1 - x/2 + x^2/8
    coeff = product(product([one, -one], lower),
                    [one / (3 * r3), one / (2 * pi * r3)])
    for i, a in enumerate(x):
        coeff[i] += a * (one / (3 * pi) + 65 * one / 1000)
    for i, a in enumerate(xx):
        coeff[i] -= a / (9 * pi)
    # The constant cancels identically.
    for a, bound in zip(coeff[1:], [49, -112, 36, -53, 33, -12], strict=True):
        assert 1000 * a > bound

    for b0, h0, multiple in [(5, 5, 6017), (13, 4, 6108), (30, 2, 6069)]:
        b, h = one * b0 / 100, one * h0 / 100
        cost = (-b**2 / 2).exp() * r3 / 81 * (1 - 3*h)**2 * (1 + 6*h)
        assert 3 * cost > one * multiple / 100000
        print(f"RR15: b={b0}/100 h={h0}/100, three coverings cost {3*cost}")
    r = 899 * one / 1000
    assert (1 - r**2).sqrt() / r < 49 * one / 100
    h = one / 20
    radius = h + h * 49 / (200 * phi0)
    diameter = 4 * pi * phi0 / h**2 * (radius**2 / 2).exp() * 601 / 10000
    assert diameter < 121
    print(f"RR16: diameter factor {diameter}, below 121")


if __name__ == "__main__":
    verify()
    verify_degree()
