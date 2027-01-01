"""Internal controls for Theorem 6 in HECKE_SHA_SHAPE_CODES.md."""

from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
import sys


def add(*vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def mul(a, v):
    return tuple(a * x for x in v)


def pair(v, w):
    return v[0] * w[1] - v[1] * w[0]


def tetrahedra():
    # Trivialize the original modules at four vertices. Solve the right
    # cochain equations by vertex potentials, then perturb the lifts.
    rng = Random(431)
    edges = list(combinations(range(4), 2))
    triangles = list(combinations(range(4), 3))
    for height in range(1, 6):
        m = 2 ** (height - 1)
        n = 2 * m
        seen = set()
        for iteration in range(2048):
            def vectors():
                return [tuple(rng.randrange(2*n) for _ in range(2)) for _ in range(4)]

            a, b, v = vectors(), vectors(), vectors()
            c, w = [[rng.randrange(n) for _ in range(4)] for _ in range(2)]
            x, y, f, u, z, chi, sign, gamma, twisted = ({} for _ in range(9))
            for ij in edges:
                i, j = ij
                chi[ij] = ((iteration >> i) ^ (iteration >> j)) & 1
                t = sign[ij] = 1 - 2*chi[ij]
                x[ij] = add(a[j], mul(-1, a[i]))
                y[ij] = add(b[j], mul(-1, b[i]))
                gamma[ij] = pair(b[i], x[ij]) + c[j] - c[i]
                u0 = add(mul(chi[ij], a[i]), v[j], mul(-t, v[i]))
                z0 = -pair(b[i], u0) - c[i]*chi[ij] + w[j] - t*w[i]
                u[ij] = tuple(value % m + m*rng.randrange(2) for value in u0)
                z[ij] = z0 % m + m*rng.randrange(2)
                f[ij] = tuple(value % n + n*rng.randrange(2) for value in x[ij])
                twisted[ij] = mul(t, add(f[ij], mul(2, u[ij])))

            defect, primitive = {}, {}
            for ijk in triangles:
                i, j, k = ijk
                r, s, t = (i, j), (j, k), (i, k)
                assert gamma[r] + gamma[s] - gamma[t] == pair(y[r], x[s])
                old = add(f[r], f[s], mul(-1, f[t]))
                new = add(twisted[r], mul(sign[r], twisted[s]), mul(-1, twisted[t]))
                dif = add(new, mul(-1, old))
                assert all(d % n == 0 for d in old + new)
                defect[ijk] = tuple((d // n) % 2 for d in dif)
                middle = add(mul(sign[s], u[r]), u[s], mul(-1, u[t]), mul(-chi[s], x[r]))
                assert all(d % m == 0 for d in middle)
                assert tuple((d // m) % 2 for d in middle) == defect[ijk]
                central = (sign[s]*z[r] + z[s] - z[t] + pair(y[r], u[s])
                           + gamma[r]*chi[s])
                assert central % m == 0
                primitive[ijk] = (central // m) % 2
            rhs = pair(y[0, 1], defect[1, 2, 3]) % 2
            assert sum(primitive.values()) % 2 == rhs
            seen.add(rhs)
        assert seen == {0, 1}
    print("10240 tetrahedra at heights 1 through 5, both differential values")


def local_terms():
    # Transported scalars on one triangle. r = e(Y(g),gA), s = e(Y(g),g n(h)).
    # The unramified primitive satisfies dz = -s. Test both inertia parities.
    cases = changed = 0
    for m in (1, 2, 4, 8):
        n = 2*m
        for z, r, s, bit, chi in product(range(n), range(n), range(n), range(2), range(2)):
            gamma = (2*z + m*bit - r) % n
            value = (-s - 2*z*chi + s + r*chi + gamma*chi) % n
            assert value == m*bit*chi
            if chi and r == m:
                assert ((gamma - 2*z) % n) // m != bit
                changed += 1
            cases += 1
    print(cases, "local terms,", changed, "controls reversing the bit without the correction")


def norm_lifts():
    # k records a fourth root of a, t the sign on a square root of the
    # norm solution. Composition on roots gives the bit a(g)*chi(h).
    group = list(product(range(4), range(2), range(2)))

    def compose(g, h):
        k, t, e = g
        l, u, d = h
        return (k+l) % 4, t ^ u ^ ((k % 2)*d), e ^ d

    def lift(g):
        return (g[0]+2*g[1]) % 4

    for g, h in product(group, repeat=2):
        assert lift(compose(g, h)) == ((1-2*h[2])*lift(g)+lift(h)) % 4
    for g, h, k in product(group, repeat=3):
        assert compose(compose(g, h), k) == compose(g, compose(h, k))
    print("256 norm composition tests and 4096 associativity tests")


def affine_orbits():
    # For two and three basis inputs use every i<j, with one middle vector
    # per distinct i. Generate the residual orbit by the two coordinate
    # evaluations on each basis element, with arbitrary initial scalar shifts.
    def e(v, w):
        return ((v & 1)*(w >> 1)) ^ ((v >> 1)*(w & 1))

    for k in (2, 3, 4):
        pairs = list(combinations(range(k), 2))
        zeros = ((0,)*(k-1), (0,)*len(pairs))
        for seed in range(2):
            orbit = {zeros}
            queue = [zeros]
            while queue:
                v, c = queue.pop()
                for s, t in product(range(k), (1, 2)):
                    x = tuple(t if j == s else 0 for j in range(k))
                    a = tuple(val ^ x[i] for i, val in enumerate(v))
                    d = tuple(val ^ e(x[j], v[i]) ^ seed
                              for val, (i, j) in zip(c, pairs, strict=True))
                    if (a, d) not in orbit:
                        orbit.add((a, d))
                        queue.append((a, d))
            assert len(orbit) == 2**(2*(k-1)+len(pairs))
        print("basis size", k, "affine orbit", len(orbit))

    # Modulo four enumerate all lifts of a prescribed binary translation
    # basis for one wedge. Verify generation without taking determinants.
    for high in product(range(8), repeat=3):
        basis = [tuple((i == j) + 2*((mask >> j) & 1) for j in range(3))
                 for i, mask in enumerate(high)]
        span = {tuple(x % 4 for x in add(*(mul(t, v) for t, v in zip(coeffs, basis))))
                for coeffs in product(range(4), repeat=3)}
        assert len(span) == 64
    print("512 lifted bases, 64 translations each")


def examples():
    # Use the all-prime offset certificate from THETA_THREE_CYCLES.md.
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "combinatorics/replay"))
    from check_theta_three_cycles import CORE, indices
    from check_code_theta import direct_counts
    from sage.all import ZZ

    assert CORE == (13, 181, 241, 653)
    rows = {
        23: (4, 24, 20, 28, -8, 4, -128),
        463: (0, 0, 0, 8, 96, -48, -704),
        887: (44, -16, 4, 0, -12, -8, -320),
    }
    targets = {n for q in rows for n in indices(CORE, q)}
    values = direct_counts(sorted(targets))
    for q, expected in rows.items():
        assert ZZ(q).is_prime(proof=True) and q % 4 == 3
        assert all((x**3-x-8) % q for x in range(q))
        row = tuple(values[n] for n in indices(CORE, q))
        assert row == expected
        matrix = [0]*4
        for (i, j), c in zip(combinations(range(4), 2), row[:6], strict=True):
            assert c % 4 == 0
            matrix[i] |= (c//4 % 2) << j
            matrix[j] |= (c//4 % 2) << i
        kernel = [x for x in range(16) if all((x & m).bit_count() % 2 == 0 for m in matrix)]
        length = 2*ZZ(row[-1]).valuation(2)-4
        assert (len(kernel), length) == {23: (4, 10), 463: (16, 8), 887: (4, 8)}[q]
        print(q, q*prod(CORE), row, "first radical size", len(kernel), "length", length)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tetrahedra()
    local_terms()
    norm_lifts()
    affine_orbits()
    if sys.argv[1:] == ["--examples"]:
        examples()
    elif sys.argv[1:]:
        raise SystemExit("Use --examples with sage -python for the lattice counts")
