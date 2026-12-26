"""Directed scalar inequalities for RE1-RE3. Requires python-flint."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 150


def phi_cdf(x):
    return (-x / A(2).sqrt()).erfc() / 2


def mills(x):
    return (2 * A.pi()).sqrt() * (x * x / 2).exp() * phi_cdf(-x)


def upper():
    t = A(".085")
    assert phi_cdf(A(".431")) > A(2) / 3
    assert (A(".07") / A("1.93")).sqrt() * A(".431") < t
    assert (-(t**2) / (4 * A(".43"))).exp() > A(".99")
    k = A(".734")
    assert A(".999") * A(".735") > k
    b = 1 / k**2
    c = (1 + b).sqrt()
    factor = A("1.998")

    # The left term decreases on every panel, as does each right term.
    for i in range(600):
        left = A(i) / 100
        right = A(i + 1) / 100
        low = factor / c * mills((b * right + t) / c)
        assert low > mills(left - t)
        assert low > mills(-t) - A(".99") * left

    # For y >= 6 the second right term is negative. Use the Mills
    # lower and upper bounds in the first comparison, clearing factors.
    assert mills(-t) < A(".99") * 6
    quad = b * (factor - b)
    linear = factor * t * (1 - b) - 2 * b * t
    const = -factor * t**2 - c**2 - t**2
    assert quad > 0 and 12 * quad + linear > 0
    assert 36 * quad + 6 * linear + const > 0
    print("Upper slope test passed on 600 panels and the infinite tail")


def lower():
    k = 1 / A(3).sqrt()
    cap, floor = A(".735"), A(".42")
    assert (cap - k) < A(".16") and (k - floor) < A(".16")
    assert A(".16") < A(".25") * A(".65")
    assert (2 / A.pi()).sqrt() / (1 + k**2).sqrt() + A(".1") < 1
    assert (cap - k) < A(".2")
    assert A(".2") * (A(".07") / A("1.93")).sqrt() < A(".04")
    assert 1 - cap**2 > floor and A(".03") > cap * A(".04")
    assert A(".04") * mills(A(".04")) > A(".01")
    assert 2 * floor * mills(A("-.03")) < mills(A(".04"))
    print("Lower slope and SB1 entry passed")


if __name__ == "__main__":
    upper()
    lower()
