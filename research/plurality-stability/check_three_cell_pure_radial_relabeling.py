'''Directed radial pair integrals for the balanced relabeling obstruction.'''
from fractions import Fraction as Q

from flint import arb, ctx


def enclose(number):
    number = Q(number)
    return arb(number.numerator) / number.denominator


def gamma_survival(rate, survival, degree):
    if survival == 0:
        return [arb(0)] * (degree + 1)
    if survival == 1:
        return [arb(1)] * (degree + 1)
    x = -enclose(survival).log() / (1 - rate * rate)
    term = (-x).exp()
    total = term
    values = [total]
    for k in range(1, degree + 1):
        term = term * x / k
        total += term
        values.append(total)
    return values


def panel_masses(left_rate, right_rate, low, high, degree):
    def survival_hull(survival):
        left = gamma_survival(left_rate, survival, degree)
        right = gamma_survival(right_rate, survival, degree)
        return [a.union(b) for a, b in zip(left, right, strict=True)]

    return [b - a for a, b in zip(survival_hull(low), survival_hull(high), strict=True)]


def score(left_rate, right_rate, degree):
    endpoints = ((Q(".85"), Q(".86")), (Q(".18"), Q(".19")),
                 (Q(".90"), Q(1)), (Q(0), Q(".10")))
    panels = [panel_masses(left_rate, right_rate, a, b, degree) for a, b in endpoints]
    rate = left_rate.union(right_rate)
    weight = 1 - rate**2
    self_pair, cross_pair = arb(0), arb(0)
    for d, e, f, g in zip(*panels, strict=True):
        difference = d - e
        self_pair += weight * difference * difference
        cross_pair += weight * difference * (f - g)
        weight *= rate**2
    tail = arb(0, (rate**(2 * (degree + 1))).upper())
    return self_pair + tail, cross_pair + tail


def main():
    ctx.prec = 128
    start, stop, step = Q(".892"), Q(".944"), Q(1, 40000)
    count = int((stop - start) / step)
    assert count * step == stop - start
    low_self, low_cross, high_cross = arb(1), arb(1), arb(0)
    for k in range(count):
        c, j = score(enclose(start + k * step), enclose(start + (k + 1) * step), 145)
        assert c > enclose(Q(".00044")), (k, c)
        assert j > enclose(Q(".0039")), (k, j)
        assert j < enclose(Q(".0043")), (k, j)
        low_self = min(low_self, c.lower())
        low_cross = min(low_cross, j.lower())
        high_cross = max(high_cross, j.upper())
    print(count, "slabs, C > ", low_self.str(10),
          "J in", low_cross.str(10), high_cross.str(10))


if __name__ == "__main__":
    main()
