'''Directed lower bound for the quadratic-head residual lattice error.'''
from fractions import Fraction

from flint import arb, ctx

ctx.prec = 100
TERMS = 8
ZERO = Fraction(0)
ONE = Fraction(1)
W2_MIN = Fraction(7, 100)
W2_MAX = Fraction(2, 25)
TARGET = arb(17) / 1000


def as_arb(value):
    return arb(value.numerator) / value.denominator


def ball(low, high):
    return as_arb(low).union(as_arb(high))


def square(x):
    return x ** 2 if not x.contains(0) else arb(0).union(abs(x).upper() ** 2)


def main():
    pi = arb.pi()
    k = 6 * pi
    root_two = arb(2).sqrt()
    tail_power = arb(2) / (3 * arb(TERMS)**(arb(3)/2))
    tail_unit = arb(1) / TERMS

    def residual_lower(w2, radial_fraction_phase, label_phase):
        magnitude = (3 * w2 / 2).sqrt()
        angle = pi * radial_fraction_phase / 2
        a = magnitude * angle.cos()
        b = magnitude * angle.sin() / root_two
        result = arb(0)
        for label in range(3):
            c = a * (pi * (label_phase - 2*label) / 3).cos()
            l1, l2 = (c-b)/3, (c+b)/3
            q1, q2 = 2*k*l1, 2*k*l2
            partial = arb(0)
            for n in range(1, TERMS+1):
                u, v = n*q1, n*q2
                modulus = ((1+square(u))*(1+square(v))).sqrt().sqrt()
                phase = (u.atan()+v.atan()-u-v)/2
                partial += ((-1)**n) * phase.cos() / (modulus*n*n)
            # Absolute tail. 1 + 2 k^2 n^2 W_{2,i} bounds
            # (1+n^2 q1^2)(1+n^2 q2^2) from below.
            w = (square(q1)+square(q2)).lower()
            tail = tail_unit
            if w > 0:
                improved = tail_power / w.sqrt().sqrt()
                if improved < tail:
                    tail = improved
            result += partial - tail
        return arb(1)/36 + result/(9*pi*pi)

    stack = [((W2_MIN, W2_MAX), (ZERO, ONE), (ZERO, ONE))]
    accepted = 0
    worst = arb(1)
    while stack:
        box = stack.pop()
        value = residual_lower(*(ball(*coordinate) for coordinate in box))
        if value > TARGET:
            worst = min(worst, value.lower())
            accepted += 1
            continue
        widths = [(b-a)*s for (a,b),s in zip(box, (8,1,1))]
        axis = max(range(3), key=widths.__getitem__)
        assert widths[axis] > Fraction(1,2048), (box,value)
        a,b = box[axis]
        midpoint=(a+b)/2
        stack.append(box[:axis]+((a,midpoint),)+box[axis+1:])
        stack.append(box[:axis]+((midpoint,b),)+box[axis+1:])
    assert (TARGET.sqrt()-(arb(1)/1000).sqrt())**2 > arb(97)/10000
    print("Passing boxes:",accepted," minimum lower bound:",worst)
    print("w2 in [.07,.08], p1 zero: lattice error > .017")
    print("w2 in [.07,.08], w1 at most .001: higher tail > .0097")


if __name__ == "__main__":
    main()
