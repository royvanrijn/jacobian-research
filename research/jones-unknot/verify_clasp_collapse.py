"""Direct bracket check of the signed diagrams in Carmi–Cohen v1, pp. 41, 45–47.

Run with Python 3.12 and no third-party packages. Inputs are generated below.
The bracket evaluation does not use the clasp or twist skein recurrences.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import comb


def diagram(twist, clasps):
    """Two positive exterior braid crossings. None selects the bare residual twist.

    Each quadruple is cyclically ordered. Opposite ports cross. The oriented
    smoothing pairs ports 0–1 and 2–3. Equal labels are the two ends of an edge.
    The two exterior strands point up. At the left clasp the loop goes left
    across the upper crossing and right across the lower one, reversed at
    the right clasp. Ports t and b run along the twist from left to right.
    """
    n = len(twist)
    assert n % 2 == 1
    if clasps is None:
        a, b, c, d = "t0", "b0", f"t{n}", f"b{n}"
    else:
        a, b, c, d = "A", "B", "C", "D"
        y, yp, w, wp = clasps
        yield y, (a, "t0", "l", "left")
        yield yp, ("l", "left", b, "b0")
    for i, sign in enumerate(twist):
        yield sign, (f"t{i}", f"b{i}", f"b{i+1}", f"t{i+1}")
    if clasps is not None:
        yield w, (c, f"t{n}", "r", "right")
        yield wp, ("r", "right", d, f"b{n}")
    yield 1, (a, "e", "f", c)
    yield 1, ("e", b, d, "f")


@cache
def attach(pairs, ports):
    """Glue two resolution arcs to a matching of the exposed edges."""
    mate = dict(pairs)
    mate.update((v, u) for u, v in pairs)
    loops = 0
    for u, v in (ports[:2], ports[2:]):
        if mate.get(u) == v:
            del mate[u], mate[v]
            loops += 1
        else:
            a, b = mate.pop(u, u), mate.pop(v, v)
            mate[a], mate[b] = b, a
    return tuple(sorted((u, v) for u, v in mate.items() if u < v)), loops


def jones(twist, clasps=None):
    """Sum A^(#A-#B) delta^(circles-1), normalize by writhe, put x=A^-2."""
    crossings = list(diagram(twist, clasps))
    assert set(Counter(u for _, ports in crossings for u in ports).values()) == {2}
    writhe = sum(s for s, _ in crossings)
    states = {((), 0, 0): 1}
    for sign, ports in crossings:
        new = Counter()
        for (pairs, degree, circles), count in states.items():
            for shift, arcs in ((sign, ports), (-sign, ports[1:] + ports[:1])):
                boundary, extra = attach(pairs, arcs)
                new[boundary, degree + shift, circles + extra] += count
        states = new
    result = Counter()
    for (boundary, degree, circles), count in states.items():
        assert not boundary and circles > 0
        k = circles - 1
        for i in range(k + 1):
            exponent = degree - 3 * writhe + 4 * i - 2 * k
            assert exponent % 2 == 0
            sign = -1 if (k + writhe) % 2 else 1
            result[-exponent // 2] += count * sign * comb(k, i)
    return {e: v for e, v in result.items() if v}


def add(*terms):
    out = Counter()
    for term in terms:
        out.update(term)
    return {e: v for e, v in out.items() if v}


def mul(f, g):
    return add(*({a + b: v * w for b, w in g.items()} for a, v in f.items()))


def expected(residual, clasps):
    """Skein formula to compare with the direct state sum."""
    def coeff(s, t):
        if s != t:
            return {0: 1}, {}
        return {4*s: 1}, {2*s+1: s, 2*s-1: -s}

    a, b = coeff(*clasps[:2])
    c, d = coeff(*clasps[2:])
    delta = {1: -1, -1: -1}
    hopf = {1: -1, 5: -1}
    return add(mul(add(mul(mul(a, c), delta), mul(a, d), mul(b, c)), hopf),
               mul(mul(b, d), residual))


def jvp_top(f):
    """Compute both polynomials in the basis (1,x) and return (q,a_q,b_q)."""
    a, b = {}, {}
    for exponent, value in f.items():
        u, v = {0: value}, {}
        for _ in range(abs(exponent)):
            if exponent > 0:
                u, v = v, add(u, mul({1: 1}, v))
            else:
                u, v = add(v, mul({1: -1}, u)), u
        a, b = add(a, u), add(b, v)
    q = max(a.keys() | b.keys())
    return q, a.get(q, 0), b.get(q, 0)


def verify(length):
    # RII reduces an arbitrary twist word to its signed sum. Keep one
    # length-preserving representative for every possible sum.
    words = [(1,) * i + (-1,) * (length-i) for i in range(length+1)]
    residuals = [jones(z) for z in words]
    m = (length - 1) // 2
    assert residuals[m] == {0: 1}
    assert residuals[m+1] == {2: 1, 6: 1, 8: -1}
    diff = add(residuals[m+1], {0: -1})
    for j in range(-m, m+1):
        assert residuals[m+j+1] == add(residuals[m+j], mul({4*j: 1}, diff))

    high = []
    for clasps in product((-1, 1), repeat=4):
        for z, residual in zip(words, residuals, strict=True):
            actual = jones(z, clasps)
            assert actual == expected(residual, clasps)
            top = jvp_top(actual)
            if top[0] >= 2*length+11:
                high.append((clasps, sum(z), top))
    assert high == [((1,)*4, length, (2*length+11, 0, -1))]
    assert jvp_top(residuals[-1]) == (2*length+5, 0, -1)
    # This is the purported isotopy of pp. 45–46, tested at fixed clasps.
    plus = (1,)*4
    before = jones(words[-1], plus)
    after = jones((-1,) + (1,)*(length-1), plus)
    assert before != after
    # In the last drawing the auxiliary circle runs the other way.
    # Return it to the original orientation: all four clasp signs change,
    # and writhe normalization contributes x^12 to go back.
    reversed_clasps = jones(words[-2], (-1,)*4)
    assert before == mul({12: 1}, reversed_clasps)
    if length == 3:
        def at_i(poly):
            assert all(e % 2 == 0 for e in poly)
            return sum(c if e % 4 == 0 else -c for e, c in poly.items())
        assert (at_i(before), at_i(after)) == (20, 4)
        print("At x=i the L=3 values are 20 and 4.")
    assert before == add(after, mul({4*m+6: 1, 4*m+4: -2, 4*m+2: 1}, diff))
    print(f"L={length}: {16*len(words)} signed representatives, unique maximum "
          f"(q,a,b)={high[0][2]}, residual all-positive {jvp_top(residuals[-1])}, "
          "claimed isotopy fails")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all checks are enabled.")
    for size in (3, 5, 23):
        verify(size)
