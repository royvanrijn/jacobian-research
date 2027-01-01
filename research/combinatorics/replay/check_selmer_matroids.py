"""Exact controls for SELMER_MATROIDS.md. Run from the root with sage -python."""
from itertools import combinations
from math import gcd, prod

from sage.all import ZZ

from check_code_theta import direct_counts


def point_bits(pool, q, a, b, h):
    """Check a point on the short twist and return its marked inertia vector."""
    modulus = prod(pool)
    d = -q * modulus
    assert h > 0 and gcd(h, modulus) == 1
    assert b*b == a**3 - 139*d*d*a*h**4 - 634*d**3*h**6
    return sum(1 << i for i, p in enumerate(pool) if a % p == 0)


def apply(rows, x):
    return sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))


def alternating(bits):
    a, b, c = bits
    return (2*a + 4*b, a + 4*c, b + 2*c)


def certificate():
    pool = (13, 73, 137)
    control = (13, 181, 241)
    rows = {
        (pool, 3): (0, 0, 24),
        (pool, 23): (-4, 4, 0),
        (pool, 647): (-36, -24, 4),
        (control, 23): (4, 24, 28),
        (control, 463): (0, 0, 8),
    }
    targets = {}
    for (primes, q), values in rows.items():
        assert len(set(primes)) == 3
        assert all(ZZ(p).is_prime(proof=True) and p % 4 == 1 and
                   ZZ(p).kronecker(431) == -1 for p in primes)
        assert ZZ(q).is_prime(proof=True) and q % 4 == 3 and q != 431
        assert all((x**3 - x - 8) % q for x in range(q))
        for (p, s), value in zip(combinations(primes, 2), values, strict=True):
            assert value % 4 == 0 and q*p*s not in targets
            targets[q*p*s] = value
    assert direct_counts(sorted(targets)) == targets

    def matrix(primes, q):
        return alternating([(c // 4) % 2 for c in rows[primes, q]])

    x = point_bits(pool, 3, -4421537, 6684079436, 1)
    y = point_bits(pool, 647, 200674874753119, 746268289293956606528, 545)
    assert (x, y) == (2, 5)
    assert matrix(pool, 647) == (2, 5, 2)
    offsets = [i for i in range(8)
               if all(apply(alternating([(i >> j) & 1 for j in range(3)]), v)
                      == apply(matrix(pool, q), v) for q, v in [(3, x), (647, y)])]
    assert offsets == [0]
    z = point_bits(control, 23, 72987732883, 116039870681156864, 51)
    assert z == 3 and apply(matrix(control, 23), z) != 0
    assert matrix(control, 463) == (0, 0, 0)
    print(len(targets), "coefficients, three points, surviving offsets", offsets,
          "and nonzero control discrepancy")


def check_matrix(m, r, bits):
    # A vector or subset has bit i in position i, with I the first r bits.
    all_bits = (1 << m) - 1
    left = (1 << r) - 1
    right = all_bits ^ left
    subsets = range(1 << m)
    columns = [1 << i for i in range(r)] + [
        (bits >> (r*j)) & left for j in range(m-r)]
    graph = [sum(1 << j for j in range(r, m) if columns[j] >> i & 1)
             for i in range(r)] + columns[r:]
    # Compute ranks by spans of the original columns, independently of H.
    ranks = []
    for mask in subsets:
        span = {0}
        for j, col in enumerate(columns):
            if mask >> j & 1:
                span |= {x ^ col for x in span}
        ranks.append(len(span).bit_length() - 1)
    images = [apply(graph, v) for v in subsets]
    radicals = [{v for v in subsets if v & ~u == 0 and images[v] & u == 0}
                for u in (left ^ mask for mask in subsets)]
    cycles = [set(v for v in rad if v & left == 0) for rad in radicals]
    cuts = [set(v for v in rad if v & right == 0) for rad in radicals]
    for mask in subsets:
        other = all_bits ^ mask
        assert len(cycles[mask]) == 1 << (mask.bit_count() - ranks[mask])
        assert len(cuts[mask]) == 1 << (r - ranks[mask])
        kernel = {v for v in subsets if (images[v] & mask) == images[v & mask]}
        assert kernel == {v ^ w for v in radicals[mask] for w in radicals[other]}
        assert len(kernel) == 1 << (m - 2*(ranks[mask] + ranks[other] - r))
        assert cycles[mask] == {v for v in cycles[all_bits] if all(
            v in radicals[all_bits ^ (1 << i)] for i in range(m) if other >> i & 1)}
        assert cuts[mask] == {v for v in cuts[0] if all(
            v in radicals[1 << i] for i in range(m) if mask >> i & 1)}
    # Two-bit flows counted directly with the original parity checks.
    words = [v for v in subsets if all(
        sum((col >> i & 1) for j, col in enumerate(columns) if v >> j & 1) % 2 == 0
        for i in range(r))]
    count = sum((x | y) == all_bits for x in words for y in words)
    assert count == sum((-1)**(m - mask.bit_count()) * len(cycles[mask])**2
                        for mask in subsets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certificate()
    total = 0
    for m in range(7):
        for r in range(m+1):
            for bits in range(1 << (r*(m-r))):
                check_matrix(m, r, bits)
                total += 1
    print(total, "systematic binary matrices through six elements")
