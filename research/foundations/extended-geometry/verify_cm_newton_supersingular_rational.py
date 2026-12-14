"""Exact example in CM_NEWTON_SUPERSINGULAR_RATIONAL.md. Run with Python 3."""

from itertools import product


def compose(g, h):
    return tuple(g[i] for i in h)


def balanced(g, cm_type):
    """Blake's orbit test for the four embeddings."""
    remaining = set(range(4))
    while remaining:
        i = remaining.pop()
        orbit = {i}
        j = g[i]
        while j != i:
            orbit.add(j)
            remaining.remove(j)
            j = g[j]
        if len(orbit & cm_type) * 2 != len(orbit):
            return False
    return True


def check_dihedral():
    # Order the roots as alpha, beta, -alpha, -beta.
    group = {
        tuple((s * i + t) % 4 for i in range(4)) for s in (-1, 1) for t in range(4)
    }
    assert len(group) == 8
    for i, j in product((0, 2), (1, 3)):
        some, every = set(), set()
        for g in group:
            cls = {
                h for h in group if any(compose(u, g) == compose(h, u) for u in group)
            }
            outcomes = {balanced(h, {i, j}) for h in cls}
            if True in outcomes:
                some.add(g)
            if False not in outcomes:
                every.add(g)
        assert every == {tuple((i + t) % 4 for i in range(4)) for t in (1, 2, 3)}
        # g(0) odd interchanges the squares. Equal signs fix alpha*beta.
        assert some - every == {g for g in group if g[0] % 2 and g[0] // 2 == g[1] // 2}
        assert len(some) == 5 and len(every) == 3
    print("All four CM types: some 5/8, every 3/8, mixed 2/8")


def gcd_degree(f, g, p):
    def trim(h):
        while h and not h[-1]:
            h.pop()
        return h

    f, g = trim(f[:]), trim(g[:])
    while g:
        while len(f) >= len(g):
            q = f[-1] * pow(g[-1], -1, p)
            for i, c in enumerate(reversed(g)):
                f[-1 - i] = (f[-1 - i] - q * c) % p
            trim(f)
        f, g = g, f
    return len(f) - 1


def check_split_example():
    p = 13
    chi = [0 if i == 0 else 1 if pow(i, 6, p) == 1 else -1 for i in range(p)]
    assert chi[2] == -1 and chi[17 % p] == 1
    for a, expected in [(5, (-8, 34)), (7, (0, 26))]:
        assert (a * a + a - 4) % p == 0
        # Bouyer–Streng Table 2b [8,10,17], increasing order of degree.
        f = [8 - 4 * a, 16 * a - 16, 32 - 9 * a, 10 * a + 8, 3 * a + 14, 2 * a + 4, 1]
        f = [x % p for x in f]
        assert gcd_degree(f, [i * f[i] % p for i in range(1, 7)], p) == 0
        # Two rational points at infinity. The second field uses w^2=2.
        n1, n2 = 2, 2
        for i, j in product(range(p), repeat=2):
            u, v = 0, 0
            for b in reversed(f):
                u, v = (u * i + 2 * v * j + b) % p, (u * j + v * i) % p
            n2 += 1 + chi[(u * u - 2 * v * v) % p]
            if j == 0:
                n1 += 1 + chi[u]
        trace = p + 1 - n1
        twice_c = trace**2 - (p**2 + 1 - n2)
        assert (trace, twice_c) == (expected[0], 2 * expected[1])
        print(f"a={a}, counts {n1}, {n2}, trace {trace}, middle {twice_c // 2}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_dihedral()
    check_split_example()
