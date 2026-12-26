#!/usr/bin/env python3
"""Small exact regression tests for prescribed-boundary frequency pruning."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial

SCALE = 1 << 84


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def valuation(n, p):
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def roots(m):
    """Fixed-point m-th roots, complex error at most 4/SCALE each."""
    def atan_inv(a):
        return sum(Fraction((-1)**i, (2*i+1)*a**(2*i+1)) for i in range(25))

    pi = 16*atan_inv(5) - 4*atan_inv(239)
    require(Fraction(20, 51*5**51) < Fraction(1, 100*SCALE), "Machin remainder")
    require(Fraction(4**52, factorial(52)) < Fraction(1, 100*SCALE), "Taylor remainder")
    # Evaluate through degree 51 at a rational angle of magnitude <4.
    # Use integer polynomial numerators to avoid intermediate rounding.
    denom = 1 << 112
    fac = [factorial(51)//factorial(i) for i in range(52)]
    unit = denom**51 * factorial(51)
    values = []
    for k in range(m):
        angle = round(2*pi*(k if 2*k <= m else k-m)*denom/m)
        require(abs(angle) <= 4*denom, "angle")
        re = im = 0
        power = 1
        for j in range(52):
            term = (fac[j] * power) << (112*(51-j))
            if j % 2:
                im += term
            else:
                re += term
            power *= -angle if j % 2 else angle
        values.append((re*SCALE//unit, im*SCALE//unit))
    return values


def masks(weights, m):
    out = [0]
    for w in weights:
        out += [(x+w) % m for x in out]
    return out


class Spectrum:
    """Search low digits first. Enclose real parts after signed inversion."""

    def __init__(self, p, m, weights):
        self.p, self.m = p, m
        self.roots = roots(m)
        self.kept = []
        self.pruned = 0
        self.internal = 0
        require(m <= 3125 and len(weights) <= 15, "fixed precision test range")
        levels = [1]
        while levels[-1] < m:
            levels.append(levels[-1]*p)
        require(levels[-1] == m, "prime power")
        current = [0]
        for mod in levels[1:]:
            visible = [w for w in weights if w % (m//mod) == 0]
            nxt = []
            for digit in range(p):
                for v in current:
                    k = v + digit*(mod//p)
                    a, b = SCALE, 0
                    for w in visible:
                        x, y = self.roots[k*w % m]
                        x += SCALE
                        a, b = (a*x-b*y)//(2*SCALE), (b*x+a*y)//(2*SCALE)
                    # Error after t products <= 6*t/SCALE by induction:
                    # old error times (1+2/SCALE), plus (2+sqrt(2))/SCALE.
                    # Compare an upper bound on the magnitude with 1/(512m).
                    if (abs(a)+abs(b)+96)*512*m < SCALE:
                        self.pruned += m//mod
                        self.internal += int(mod != m)
                    else:
                        nxt.append(k)
                        if mod == m:
                            self.kept.append((k, a, b))
            current = nxt
        require(self.pruned+len(self.kept) == m, "tree coverage")

    @lru_cache(maxsize=None)
    def value(self, y, coarse=False):
        m, table = self.m, self.roots
        total = 0
        for k, a, b in self.kept:
            if coarse and k % self.p:
                continue
            x, z = table[k*y % m]
            total += a*x + b*z
        # The omitted absolute mass is <= 1/512. Each retained real part
        # is evaluated with error < 128/SCALE, including its target phase.
        require(m*128*512 < SCALE, "rounding")
        return Fraction(total, SCALE*SCALE)


def replay(p, depth, unit):
    n = p**depth * unit
    start = n-3*p
    layers = []
    for i in range(3):
        a = start+i*p
        top = valuation(factorial(n-1)//factorial(a), p)+depth
        m = p**top
        weights = [factorial(k)//factorial(a) % m for k in range(a, n)]
        spectrum = Spectrum(p, m, weights)
        layers.append((spectrum, masks(weights[:p], m)))
    full = layers[0][0]
    q = full.m//p
    actual = [factorial(k)//factorial(start) for k in range(start, n)]
    counts = Counter(masks(actual, full.m))
    lower = Counter()
    for y, count in counts.items():
        lower[y % q] += count
    require(len(lower) == q, "coarse cover")
    eps = Fraction(1, 256)
    size = 1 << len(actual)
    require(2*eps < Fraction(full.m, size), "positive gap")
    results = 0
    for b in range(q):
        coarse = full.value(b, True)
        require(abs(coarse-Fraction(q*lower[b], size)) < eps < coarse, "lower estimate")
        for z in range(p):
            y = b+q*z
            mhat = full.value(y)
            require(abs(mhat-Fraction(full.m*counts[y], size)) < eps, "signed estimate")
            truth = Fraction(p*counts[y], lower[b])
            require((mhat-eps)/(coarse+eps) <= truth <= (mhat+eps)/(coarse-eps),
                    "matched enclosure")
            request, witness = y, 0
            for i, (spec, values) in enumerate(layers):
                if i == 2:
                    if request in values:
                        witness |= values.index(request) << (i*p)
                    else:
                        witness = None
                    break
                after = layers[i+1][0]
                ratio = factorial(start+(i+1)*p)//factorial(start+i*p)
                require(valuation(ratio, p) == 1, "interior jump")
                inverse = pow(ratio//p, -1, after.m)
                children = []
                for mask, x in enumerate(values):
                    diff = request-x
                    if diff % p == 0:
                        v = diff//p*inverse % after.m
                        children.append((after.value(v), mask, v))
                if not children:
                    witness = None
                    break
                _, mask, request = max(children)
                witness |= mask << (i*p)
            require((witness is not None) == (counts[y] > 0), "extraction")
            if witness is not None:
                total = sum(w for j, w in enumerate(actual) if (witness >> j) & 1)
                require(total % full.m == y, "physical witness")
                results += 1
    print(f"p={p} r={depth} u={unit}  witnesses={results}/{full.m}"
          f"  pruned leaves={full.pruned}  internal cuts={full.internal}")
    return full.internal


if __name__ == "__main__":
    runs = [(3, 3, 1), (3, 3, 3), (5, 2, 1), (5, 3, 1), (5, 3, 5)]
    require(sum(replay(*s) for s in runs) > 0, "no internal pruning")
