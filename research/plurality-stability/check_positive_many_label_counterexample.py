"""Directed lower bounds for the one-reserved-label gain in MANY_LABEL_TRANSITIONS.md."""
from math import factorial

from flint import acb, arb, ctx


def check(labels, thousandths, target, order=16):
    k = labels - 1
    r = arb(thousandths) / 1000
    left, right = arb(1106) / 100, arb(20)
    root2 = arb(2).sqrt()
    quantile = root2 * (2 * (-arb(labels).log() / k).exp() - 1).erfinv()
    assert left < quantile < right

    def survival(x):
        return (x / root2).erfc() / 2

    delta = survival(left * (2 / (1 + r)).sqrt())
    stretch = (1 + delta / (1 - survival(left))**2)**k
    shift = labels * delta
    outside = 2 * (1 - survival(left))**labels + 2 * labels * survival(right)
    b = r / (2 * (1 - r*r))
    scale = (-left**2 / (1 + r)).exp() / (2 * arb.pi() * (1 - r*r).sqrt())

    def moment(j, kind, tail=False):
        # Entire integrands. All exponents on the complex variable are integers.
        def integrand(x, analytic):
            u = survival(x)
            value = (1 - u)**(k - 1)
            if kind == "low":
                value *= labels
            if kind == "price":
                value *= labels * u * (1 - u / 2)
            exponent = -(x*x - left*left) / (2 * (1 + r))
            if not tail:
                exponent -= b * (x - left)**2
            return value * (x - left)**j * exponent.exp()

        ends = (left, quantile) if kind == "low" else (quantile, right)
        ans = acb.integral(integrand, *ends, rel_tol=1e-12, abs_tol=1e-18)
        assert ans.is_finite() and ans.imag.contains(0)
        return ans.real

    def debit(high, low):
        return (1 + shift) * high**2 + 2 * high * low + low**2 / labels

    positive, negative = arb(0), arb(0)
    for j in range(order):
        weight = (2 * b)**j / factorial(j)
        high = moment(j, "high")
        positive += 2 * weight * high * moment(j, "price")
        negative += weight * debit(high, moment(j, "low"))
    tail = (2 * b)**order / factorial(order) * debit(
        moment(order, "high", True), moment(order, "low", True))
    bound = scale * (positive - stretch * (negative + tail)) - outside
    print("labels", labels, "rho", r, "cutoff", quantile)
    print("positive", positive, "negative", negative, "series tail", tail)
    print("stretch", stretch, "outside", outside, "gain lower expression", bound)
    assert bound > arb(target)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 220
    check(138 * 10**28, 519, "3.89e-46")
    check(18 * 10**29, 500, "6.44e-46")
