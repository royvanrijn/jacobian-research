"""Geometric square test in UNIFORM_SPLIT_SPECIALIZATION.md. SageMath 10.9."""

from sage.all import GF, PolynomialRing, ZZ, prime_range
from verify_long_branch_units import quad_units, smooth
from verify_long_twist_obstructions import ap, pull, rational, roots, sextics, spectrum, x


def candidates(f, S):
    # All five fixed points must be avoided outside S. Start with one rational
    # and one conjugate pair, in the coordinates of the LT8 unit calculation.
    r = rational(f)[0]
    q = next(q for q, _ in f.factor() if q.degree() == 2)
    g = pull(q, r*x+1, x).monic()
    (d, a, b), _ = roots(g)
    assert g == (x-a)**2 - d*b*b and b
    assert smooth(a.denominator(), S) and smooth(b.numerator(), S)
    assert smooth(b.denominator(), S) and smooth(f.denominator(), S)
    for y in quad_units(S, int(d)):
        w = a+b*y
        if not w:
            yield None  # infinity
            continue
        t = r+1/w
        # The value on primitive coordinates, clearing only S-denominators.
        value = ZZ(f(t)*t.denominator()**5*f.denominator())
        if value and smooth(value, S):
            yield t


def allows_square(f, t, p):
    """Skip bad residues. Test a necessary condition at each good residue."""
    if not f.denominator() % p:
        return True
    F = PolynomialRing(GF(p), 'x')(f)
    if not F.is_squarefree():
        return True
    if t is None or t.denominator() % p == 0:
        r = next(i for i in range(6) if F(i))
        g = pull(f, r*x+1, x)*x  # the reduced sextic after X -> r+1/X
    else:
        if not F(GF(p)(t)):
            return True
        g = f*(x-t)
    assert g.degree() == 6
    data = spectrum(g, p)
    assert data is not None
    a = ap(p)
    pairs = [(2, 1), (-2, 1), (1, 1), (-1, 1), (0, 1), (0, -1)]
    return any(data == (s*a, p*(s*s-2*e)+e*a*a) for s, e in pairs)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert (ap(11), ap(13)) == (-4, 2)
    models = list(sextics())
    assert len(models) == 38
    marks, count, infinity = 0, 0, 0
    reject = {}
    primes = list(map(int, prime_range(7, 30)))
    for h in models:
        if not rational(h):
            continue
        g = h(rational(h)[-1]*x).monic()
        assert g(-x) == g and g.degree() == 6 and g(0) and g.is_squarefree()
        S = tuple(sorted({2, 3, 5} | set(map(int, g.discriminant().support()))))
        assert smooth(g.denominator(), S) and len(S) <= 5 and max(S) <= 149
        for r in rational(g):
            if r < 0:
                continue
            marks += 1
            f = g//(x-r)
            values = set(candidates(f, S))
            assert r in values and None in values
            assert all(allows_square(f, r, p) for p in primes)
            values.remove(r)
            infinity += int(None in values)
            count += len(values)
            for t in values:
                for p in primes:
                    if not allows_square(f, t, p):
                        reject[p] = reject.get(p, 0)+1
                        break
                else:
                    raise AssertionError((g, r, t))
    assert (marks, count, infinity) == (26, 279, 26)
    print("Positive marks, distinct replacements by mark, infinities:", marks, count, infinity)
    print("First exclusions:", sorted(reject.items()))


if __name__ == "__main__":
    main()
