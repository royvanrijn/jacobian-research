"""Finite cross-checks for ABELIAN_THREEFOLD_TENSOR_TESTS.md (standard library)."""

from collections import Counter, defaultdict
from math import gcd, isqrt


def spectrum(order, x, y):
    return Counter((sign * x + j * y) % order for sign in (-1, 1) for j in (-1, 0, 1))


def rational(order, roots):
    return all(roots == Counter({(a * i) % order: m for i, m in roots.items()})
               for a in range(1, order + 1) if gcd(a, order) == 1)


def check_spectra():
    # The totient bound in the note gives order <= 30, before the tensor test.
    pairs = defaultdict(set)
    shapes = defaultdict(set)
    for e in range(1, 31):
        for x in range(e):
            for y in range(e):
                if gcd(e, x, y) != 1:
                    continue
                roots = spectrum(e, x, y)
                if not rational(e, roots):
                    continue
                m, n = e // gcd(e, x), e // gcd(e, y)
                pairs[m].add(n)
                shape = tuple(sorted(e // gcd(e, z) for z in roots.elements()))
                shapes[shape].add((m, n))
                if n == 7:
                    assert e == m and m in (7, 14) and len(roots) == 6
                    assert (5 * x) % e in {(x + y) % e, (x - y) % e}
                    assert len({pow(5, j, e) for j in range(6)}) == 6
                if n in (8, 12):
                    assert m == 4 and len(roots) == 6 and n == e
                    k = 3 if n == 8 else 7
                    assert (k + 1) * x % e == 0
                    sides = {(x + y) % e, (x - y) % e}
                    assert {k * t % e for t in sides} == sides

    small = {1, 2, 3, 4, 6}
    expected = {m: small for m in small}
    expected.update({4: small | {8, 12}, 5: {5}, 10: {5}, 7: {7}, 14: {7},
                     9: {3}, 12: {3}, 18: {3}})
    assert pairs == expected
    assert {s for s in shapes if s.count(1) == 4} == {(1, 1, 1, 1, 2, 2)}
    assert shapes[1, 1, 1, 1, 2, 2] == {(2, 2)}
    for m in (2, 3, 6):
        assert shapes[(m,) * 6] == {(m, 1)}
    assert shapes[(4,) * 6] == {(4, 1), (4, 2)}
    assert shapes[4, 4, 8, 8, 8, 8] == {(4, 8)}
    assert shapes[3, 3, 4, 4, 6, 6] == {(4, 12)}
    for m in (5, 10):
        assert shapes[(m // 5,) * 2 + (m,) * 4] == {(m, 5)}
    for m in (7, 9, 14, 18):
        assert shapes[(m,) * 6] == {(m, 7 if m % 7 == 0 else 3)}
    assert not rational(8, spectrum(8, 1, 2))
    print(sum(map(len, pairs.values())), "order pairs,", len(shapes), "rational spectra")
    return set.union(*pairs.values())


def check_boundary(orders):
    candidates = set()
    for q in range(11, 128):
        if any(q % d == 0 for d in range(2, isqrt(q) + 1)):
            continue
        for n in orders:
            if q ** (n - 1) < 60**n or q % n not in (1, n - 1):
                continue
            candidates.add((q, n))
    assert candidates == {(97, 12), (107, 12), (109, 12), (113, 8), (127, 7), (127, 8)}
    # Keep only nonsplit Frobenius with no parity obstruction.
    left = {(q, n) for q, n in candidates if q % n != 1 and (n % 2 or (q + 1) % (2 * n) == 0)}
    assert left == {(127, 8)}
    print("first remaining pair through 127:", sorted(left))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_boundary(check_spectra())
