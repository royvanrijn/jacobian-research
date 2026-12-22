#!/usr/bin/env python3
"""Finite checks for HECKE_PRIME_SHORTER.md. Pure Python 3, no prime sampling."""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random


def pairing(rows, x, y):
    """Binary pairing, with rows represented by bit masks."""
    return sum((row & y).bit_count() for i, row in enumerate(rows) if x >> i & 1) % 2


def alternating_forms(n):
    edges = list(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        rows = [0] * n
        for bit, (i, j) in enumerate(edges):
            if mask >> bit & 1:
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
        yield rows


def orthogonal_lifts():
    # Project onto the first two bits. A full-rank map to a plane
    # always has this form in suitable bases, even on a proper radical.
    successes = failures = 0
    for n in range(2, 6):
        for rows in alternating_forms(n):
            translated = [rows[0] ^ 2, rows[1] ^ 1, *rows[2:]]

            def fibres(matrix):
                def available(x):
                    return all(pairing(matrix, x, 1 << i) == 0 for i in range(2, n))

                return [[x for x in range(a, 1 << n, 4) if available(x)] for a in (1, 2)]

            lifts = fibres(rows)
            assert lifts == fibres(translated)
            if not all(lifts):
                failures += 1
                continue
            values = {pairing(rows, x, y) for x, y in product(*lifts)}
            assert len(values) == 1
            assert {pairing(translated, x, y) for x, y in product(*lifts)} == {1 - next(iter(values))}
            successes += 1
    assert successes and failures
    print(f"orthogonal lifts: {successes} available and reversed, {failures} unavailable on both sides")


def norm_and_asymmetry():
    # Every basis input, every subset. A missing translation acts as
    # identity, and so its difference kills the whole summand.
    cases = 0
    for d in range(7):
        full = (1 << d) - 1
        for subset in range(1 << d):
            indices = [i for i in range(1 << d) if i & subset == i]
            for origin in indices:
                terms = {origin}
                for bit in range(d):
                    step = subset & (1 << bit)
                    terms = terms.symmetric_difference({i ^ step for i in terms})
                assert terms == (set(indices) if subset == full else set())
                cases += 1
    # For one pair, both projected evaluations can take arbitrary
    # values in V. Check the cross term against all lifts of h2.
    def e(v, w):
        return pairing([2, 1], v, w)

    for x, y, a, b, v in product(range(4), repeat=5):
        for lam, mu in product(range(2), repeat=2):
            q0 = e(a, b) ^ e(x ^ a, y ^ b)
            q1 = e(a ^ lam * v, b ^ mu * v) ^ e(x ^ a ^ lam * v, y ^ b ^ mu * v)
            assert q0 ^ q1 == lam * e(v, y) ^ mu * e(v, x)
    print(f"norm: {cases} subset and basis tests, 4096 cross terms")


def primitive_identity():
    """Test d epsilon = y cup b in (4) of HECKE_PRIME_SPIN.md.

    Transport coefficients to one frame on a tetrahedron. X and Y are
    vertex potentials for x4,y4. Gamma4 = Y cup x4 + dC. The two
    binary cochains are U = X cup chi + dV and S = Y cup U + C cup chi
    + dZ. Choose all lifts of their edge values independently.
    """
    rng = Random(431)

    def e(v, w):
        return sum(v[i] * w[i+1] - v[i+1] * w[i] for i in range(0, len(v), 2)) % 4

    def tetrahedron(n):
        def vectors(mod):
            return [[rng.randrange(mod) for _ in range(n)] for _ in range(4)]

        X, Y, V = vectors(4), vectors(4), vectors(2)
        C = [rng.randrange(4) for _ in range(4)]
        c, Z = [[rng.randrange(2) for _ in range(4)] for _ in range(2)]
        x, y, chi, gamma, U, S, f = {}, {}, {}, {}, {}, {}, {}
        for i, j in combinations(range(4), 2):
            edge = (i, j)
            x[edge] = [(a - b) % 4 for a, b in zip(X[j], X[i])]
            y[edge] = [(a - b) % 4 for a, b in zip(Y[j], Y[i])]
            chi[edge] = c[i] ^ c[j]
            gamma[edge] = (e(Y[i], x[edge]) + C[j] - C[i]) % 4
            U[edge] = [(a * chi[edge] + b - d) % 2 + 2 * rng.randrange(2)
                       for a, b, d in zip(X[i], V[j], V[i])]
            binary = (e(Y[i], U[edge]) + C[i] * chi[edge] + Z[j] - Z[i]) % 2
            S[edge] = binary + 2 * rng.randrange(2)
            f[edge] = [(u + chi[edge] * v) % 4 for u, v in zip(U[edge], x[edge])]

        b, eps = {}, {}
        for i, j, k in combinations(range(4), 3):
            a, t, w = (i, j), (j, k), (i, k)
            assert (gamma[a] + gamma[t] - gamma[w] - e(y[a], x[t])) % 4 == 0
            # Compute df directly under the sum and second coordinate action.
            twice_b = [(f[a][z] + (-1)**chi[a] * f[t][z] + chi[a] * x[t][z] - f[w][z]) % 4
                       for z in range(n)]
            assert all(q % 2 == 0 for q in twice_b)
            b[i, j, k] = [q // 2 for q in twice_b]
            numerator = (-e(y[a], U[t]) - gamma[a] * chi[t] + S[a] + S[t] - S[w]) % 4
            assert numerator % 2 == 0
            eps[i, j, k] = (numerator // 2 + S[a] * chi[t] + e(y[a], U[t]) * (1 + chi[t])) % 2
        assert sum(eps.values()) % 2 == e(y[0, 1], b[1, 2, 3]) % 2

    for dim in (2, 4, 8, 16):
        for _ in range(4096):
            tetrahedron(dim)
    print("primitive: 16384 tetrahedra, dimensions 2, 4, 8 and 16")


def cycle():
    # Wedge coordinates of the two opposite planes and the full cycle.
    def wedge(a, b):
        return sum((((a >> i & b >> j) ^ (a >> j & b >> i)) & 1) << t
                   for t, (i, j) in enumerate(combinations(range(4), 2)))

    basis = [wedge(1, 4), wedge(2, 8), wedge(5, 10)]

    def restriction(ambient):
        return tuple((ambient & v).bit_count() % 2 for v in basis)

    labels = [restriction(ambient) for ambient in range(64)]
    assert all(labels.count(bits) == 8 for bits in product(range(2), repeat=3))
    exact = sum(second == (0, 0, 0) and third == (1, 1, 1)
                for second, third in product(labels, repeat=2))
    assert Fraction(exact, len(labels)**2) == Fraction(1, 64)
    print("cycle: 8 preimages per triple, 64 of 4096 ambient pairs give the target")


def reversal():
    for n in range(1, 10):
        mixed = Fraction(0)
        for k in range(1, n + 1):
            mask = (1 << k) - 1
            classes = {min(x, x ^ mask) for x in range(1 << k)}
            assert len(classes) == 1 << (k - 1)
            for character in range(1, 1 << k):
                if character.bit_count() % 2 == 0:
                    assert sum((-1)**((x & character).bit_count()) for x in classes) == 0
            mixed += Fraction(comb(n, k), 1 << n) * Fraction(len(classes)-1, len(classes))
        assert mixed == 1 - 2*Fraction(3, 4)**n + Fraction(1, 2)**n
        if n == 2:
            assert mixed == Fraction(1, 8)
    print("reversal: even characters and mixed-event counts through 9 multipliers")


if __name__ == "__main__":
    primitive_identity()
    orthogonal_lifts()
    norm_and_asymmetry()
    cycle()
    reversal()
