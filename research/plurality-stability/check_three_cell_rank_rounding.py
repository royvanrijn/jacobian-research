"""Directed one-dimensional bound in RR3. Run with the repository .venv."""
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


if __name__ == "__main__":
    verify()
