"""Small exact tables for the complementary abelian surface at genus six."""


def ordinate_counts(p, coefficients):
    a2, a4, a6 = coefficients
    return "".join(str(sum(
        (y*y + x*y + y - x**3 - a2*x*x - a4*x - a6) % p == 0
        for y in range(p))) for x in range(p))


def polynomials(p):
    """Enumerate sums and products of the two reciprocal-pair traces."""
    x = p + 1
    for s in range(-2*x, 2*x + 1, 2):
        for u in range(-x*x, x*x + 1, 2):
            if (x*x - x*s + u) % 8:
                continue
            if s*s < 4*u:
                continue
            # One root at +/-x, or both roots in the Weil interval.
            if x*x - x*abs(s) + u == 0:
                t = abs(s) - x
                if abs(t) == x or t*t <= 4*p:
                    yield s, u
            elif (s*s <= 16*p and u + 4*p >= 0
                  and (u + 4*p)**2 >= 4*p*s*s):
                yield s, u


def table(p):
    e, a = traces[p]
    return {(s, u, e*e - s*e + u, a*a - s*a + u)
            for s, u in polynomials(p)}


def away(n, p):
    while n % p == 0:
        n //= p
    return n


if not __debug__:
    raise RuntimeError("use Python with assertions enabled")
traces = {}
for p, expected in {
    2: (-1, -1), 3: (3, -1), 5: (-3, -3), 7: (2, -2),
    11: (1, -3), 19: (7, 3), 23: (1, -7), 29: (-7, 1),
}.items():
    rows = tuple(ordinate_counts(p, model) for model in (
        (-1, -9, -8), (1, -7139512, -280704426840)))
    if p <= 11:
        assert rows == {
            2: ("21", "21"), 3: ("000", "202"), 5: ("22202", "22220"),
            7: ("2002010", "2012022"), 11: ("00220220020", "20220022022"),
        }[p]
    traces[p] = tuple(p - sum(map(int, row)) for row in rows)
    assert traces[p] == expected


def choices(value):
    # At 3 take the prime-to-three part. At 5 the product bound is 81.
    return {i * 3**j for i in range(1, abs(value) + 1) for j in range(5)
            if value % i == 0 and i % 3 and i * 3**j >= 5}


assert max(abs(e) for _, _, e, _ in table(5)) == 81
assert (0, -16, -7, -15) in table(3)  # two graph roots
assert (-2, 0, 15, -1) in table(3)    # two Weil roots
# A graph root 30 paired with -14 at 29 would exceed the Weil interval.
assert (16, -420) not in set(polynomials(29))
pairs = {(d, f) for _, _, e, a in table(3)
         for d in choices(e) for f in choices(a) if away(d*f, 5) <= 81}
assert len(pairs) == 43
print("3 and bound at 5", len(pairs))
for p, count in ((11, 13), (19, 8), (23, 7), (29, 6)):
    values = table(p)
    pairs = {(d, f) for d, f in pairs if any(
        e % away(d, p) == a % away(f, p) == 0
        for _, _, e, a in values)}
    assert len(pairs) == count
    print(p, len(pairs))
assert pairs == {(5, 5), (5, 9), (5, 15), (7, 5), (7, 9), (9, 7)}
print("Genus six: six odd determinant pairs before the degree-form test.")


def reduced_forms(determinant):
    result = set()
    a = 2
    while 3*a*a <= 4*determinant:
        for b in range(a//2 + 1):
            c, rem = divmod(determinant + b*b, a)
            if not rem and c >= a:
                result.add((a, c, a+c-2*b))
        a += 1
    return result


assert reduced_forms(3) == {(2, 2, 2)}
assert reduced_forms(5) == {(2, 3, 3)}
assert reduced_forms(7) == {(2, 4, 4)}
assert reduced_forms(9) == {(2, 5, 5), (3, 3, 6)}
assert reduced_forms(15) == {(2, 8, 8), (3, 5, 8), (4, 4, 6)}
matched = {(d, f, u, v) for d, f in pairs for u in reduced_forms(d)
           for v in reduced_forms(f)
           if sorted(x % 4 for x in u) == sorted(-x % 4 for x in v)}
assert matched == {(5, 9, (2, 3, 3), (2, 5, 5))}
assert {(a, b, d, e) for a in range(5) for b in range(5)
        for d in range(5) for e in range(5)
        if a + 3*b == b + d + 2*e == 4 and a + 3*d <= 8} == {
            (4, 0, 0, 2), (1, 1, 1, 1)}
assert [(d, e) for d in range(5) for e in range(5)
        if d + 2*e == 4 and (d - e) % 2 == 0 and 3*d <= 9] == [(0, 2)]
print("Degree forms and quartic incidence tables passed.")
