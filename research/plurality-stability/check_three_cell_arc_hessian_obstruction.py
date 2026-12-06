"""Certify a positive balanced width direction of the aligned-arc Hessian.

Requires python-flint. All interval endpoints and witness coefficients are
rational, and the domain is covered by directed bisection.
"""
from fractions import Fraction
from flint import arb, ctx

EXPONENTS = ("1/30", "1/3", "1", "3", "12", "40", "160", "640", "3000")
NUMERATORS = (279, 501, 373, 1205, 2096, 3565, 9521, 10727, 71733)
START = Fraction(241,250)


def jac(a, b, c, dc):
    """Integral xy exp(-a*x*x-b*y*y+c*x*y), and its rate derivative."""
    norm = 2 * (a*b).sqrt()
    u = c / norm
    gap = 1-u*u
    if not gap > 0:
        raise ArithmeticError("Gaussian quadratic is not certified positive")
    root = gap.sqrt()
    phase = arb.pi()/2 + u.asin()
    value = 1/gap + u*phase/(gap*root)
    deriv = 3*u/gap**2 + (1+2*u*u)*phase/(gap**2*root)
    return value/(4*a*b), dc*deriv/(4*a*b*norm)


def pair(rate, exps, co, speed):
    coeff = arb(speed)
    diagonal = [arb(0), arb(0)]
    cross = [arb(0), arb(0)]
    for i, exponent_i in enumerate(exps):
        for j in range(i, len(exps)):
            exponent_j = exps[j]
            factor = 1 if i == j else 2
            scale = co[i] * co[j] * factor
            v = jac(1 + exponent_i + exponent_j, arb(1), coeff * rate, coeff)
            w = jac(1 + exponent_i, 1 + exponent_j, coeff * rate, coeff)
            for k in range(2):
                diagonal[k] += scale * v[k]
                cross[k] += scale * w[k]
    return diagonal,cross


def evaluate(rate):
    d = 1-rate**2
    exps = [arb(s) for s in EXPONENTS]
    co = [arb(n)/100000 for n in NUMERATORS]
    mean = sum((k*d/(d+h) for k,h in zip(co,exps)),arb(0))
    mean_deriv = sum((-2*rate*k*h/(d+h)**2 for k,h in zip(co,exps)),arb(0))
    md,mc = pair(rate, exps, co, -1)
    pd,pc = pair(rate, exps, co, 2)
    one = [arb(0),arb(0)]
    for k,h in zip(co,exps):
        term = jac(1+h, arb(1), -rate, arb(-1))
        for q in range(2):
            one[q] += k*term[q]
    constant = jac(arb(1), arb(1), -rate, arb(-1))
    value = (2 * (md[0] + mc[0] - pd[0] + pc[0])
             - 8 * mean * one[0] + 4 * mean**2 * constant[0])
    deriv = (2 * (md[1] + mc[1] - pd[1] + pc[1])
             - 8 * (mean_deriv * one[0] + mean * one[1])
             + 8 * mean * mean_deriv * constant[0] + 4 * mean**2 * constant[1])
    correction = tuple(2 * (pd[j] - pc[j] - md[j] + mc[j]) / 3 for j in range(2))
    return value,deriv,*correction


def ball(a, b=None):
    if b is None:
        return arb(a.numerator)/a.denominator
    return ball(a).union(ball(b))


def derivative_cover(left, coefficients, slope_floor):
    sizes = {}
    pending = [(left, Fraction(1), 0)]
    while pending:
        lo, hi, depth = pending.pop()
        _, deriv, _, correction_deriv = evaluate(ball(lo, hi))
        difference = deriv - coefficients * correction_deriv
        if difference > slope_floor:
            sizes[depth] = sizes.get(depth, 0) + 1
        elif depth == 15:
            raise ArithmeticError(f"Unverified derivative on [{lo}, {hi}]: {difference}")
        else:
            mid = (lo + hi) / 2
            pending.extend(((mid, hi, depth + 1), (lo, mid, depth + 1)))
    return sizes


def verify():
    ctx.prec = 100
    base = evaluate(ball(START))[0]
    if not base > arb("3.5e-7"):
        raise ArithmeticError("Starting-point margin failed")
    print("start value:", base)
    print("certified derivative > .0001", derivative_cover(START, arb(0), arb("1e-4")))
    upper_start = Fraction(199, 200)
    value, _, correction, _ = evaluate(ball(upper_start))
    fraction = arb(3)/5
    gap = value - fraction*correction
    if not gap > arb("2.4e-7"):
        raise ArithmeticError("Correction-fraction margin failed")
    print("margin after 60% compensation at .995:", gap)
    print("derivative of this margin > 0", derivative_cover(upper_start, fraction, arb(0)))
    for r in (START,Fraction(97,100),Fraction(99,100),Fraction(199,200),Fraction(1)):
        value, _, correction, _ = evaluate(ball(r))
        print("rate:",r,"quadratic coefficient / d:",value,"required correction fraction:",value/correction)


if __name__ == "__main__":
    verify()
