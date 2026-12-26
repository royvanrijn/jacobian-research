"""Integer regressions for ERDOS_404_POLYNOMIAL_WINDOWS.md. No floats or FFT."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def vp(x, p):
    assert x
    g = 0
    while x % p == 0:
        g += 1
        x //= p
    return g


def ceil_log(x, p):
    d, q = 0, 1
    while q < x:
        d += 1
        q *= p
    return d


def check_schedule():
    p, R, prev = 257, 19, 18 * 257
    assert 2 ** 10 > p
    assert sum(Fraction(d, p ** (d - 1)) for d in range(2, 19)) + sum(
        Fraction(1, p ** k) for k in range(10, 52)
    ) * 2 + Fraction(2, p ** 51 * (p - 1)) < Fraction(1, 100)
    for i in range(7):
        a = ceil_log(R**9, p)
        c = (a + 2) // 3
        W, P = p**a, p**c
        assert R**9 <= W < p * R**9 and a <= R // 2
        assert prev <= P and (i == 0 or P == prev)
        assert P >= R**3 and P**3 < p**3 * W
        assert R**3 - 1 + sum((2 * P - 1) // p**j for j in range(1, c + 1)) < 2 * P
        assert 2 * P < p * P <= W
        assert 99 * (P // p) // 100 >= P // (2 * p)
        for g in range(2 * a + 1):
            assert 3 * min(2 * g, max(0, a - g)) <= 2 * a
        print("block", i, "a", a, "c", c)
        prev, R = W, R**3


def differences(weights, modulus):
    # Ordered pair counts of independent binary masks on these weights.
    counts = Counter({0: 1})
    for w in weights:
        nxt = Counter()
        for d, n in counts.items():
            nxt[d] += 2 * n
            nxt[(d + w) % modulus] += n
            nxt[(d - w) % modulus] += n
        counts = nxt
    return counts


def check_trace(n, Y, l, p):
    """Compare direct normalized collision increment with the reversed trace."""
    Q = p**l
    # In each p-site layer use just the second factorial as a fair bit.
    starts = list(range(n, Y, p))
    edges = [prod(range(x + 1, x + p + 1)) for x in starts[:-1]]
    weights = [(x + 1) * prod(edges[:i]) % Q for i, x in enumerate(starts)]
    ds = differences(weights, Q)
    direct = Q * ds[0] - (Q // p) * sum(ds[x] for x in range(0, Q, Q // p))
    # Coefficients in a formal primitive Q-th root. At each step pull
    # the frequency to the suffix, dividing by the full valuation.
    trace = [0] * Q
    for alpha in range(1, Q):
        if alpha % p == 0:
            continue
        num, mod, pieces = alpha, Q, []
        for i, x in enumerate(starts):
            pieces.append((num * (x + 1) % mod) * (Q // mod))
            if i < len(edges):
                B = edges[i]
                power = p**vp(B, p)
                assert mod > power
                mod //= power
                num = num * (B // power) % mod
        assert Y % mod == 0
        for d, count in differences(pieces, Q).items():
            trace[d] += count
    trace[0] -= direct
    # Divisibility by the cyclotomic polynomial Phi_Q.
    assert trace[Q // p:] == trace[:-Q // p] and direct >= 0


def check_profiles():
    p, a = 3, 5
    # Use a smaller threshold j to see all four positions. Check uniqueness
    # directly, even on the first and overdivisible final boundary.
    j, W = 2, p**a
    kinds = Counter()
    seen = set()
    for B in (W, 2 * W, p**2 * W):
        A = B - W
        grid = range(A, B + 1, p)
        e = {A: 0}
        for Y in grid[1:]:
            e[Y] = e[Y - p] + vp(Y, p)
        for t in range(a + 1, e[B] + 1):
            n = next(x for x in grid if e[x] >= t - a)
            if e[n] >= t:
                assert vp(n, p) > a
                continue
            Y = next(x for x in grid if e[x] >= t)
            l = t - e[n]
            assert a - vp(n, p) < l <= a and Y - n <= p * a
            tall = [x for x in range(n, Y + 1, p) if vp(x, p) > j]
            assert len(tall) <= 1
            case = ("absent" if not tall else "initial" if tall == [n]
                    else "final" if tall == [Y] else "inside")
            kinds[case] += 1
            assert (n, l) not in seen
            seen.add((n, l))
            check_trace(n, Y, l, p)
    assert len(kinds) == 4
    print("short tests", sorted(kinds.items()))


def check_large_jump():
    # Fixed suffix precision u, fixed suffix character. Across a gap g
    # every lifted start and every numerator lift are used. The lower
    # numerator digits can depend on the *new* start digits.
    p, u, g = 3, 4, 3
    Y = p**g
    step, scale = p**u, p**g
    beta = 2
    pairs, residues = set(), set()
    for v in range(scale):
        n = Y - p + step * v
        B = prod(range(n + 1, n + p + 1))
        assert vp(B, p) == g
        low = beta * pow(B // scale, -1, step) % step
        residues.add(low)
        for z in range(scale):
            alpha = low + step * z
            assert (alpha * B - beta * scale) % (step * scale) == 0
            pairs.add((n, alpha))
    assert len(pairs) == scale**2 and len(residues) == scale
    print("lift pairs", len(pairs), "low numerators", len(residues))


def check_signs():
    p = 257
    m = p**6
    for zs in ([1, p, p**2, p**3, p**4, p**5],
               [1, p, -p, 2*p, -2*p, 3*p, p**3, p**4]):
        counts = Counter(sum(z * s for z, s in zip(zs, signs)) % m
                         for signs in product([-1, 1], repeat=len(zs)))
        assert sum(v for x, v in counts.items() if x % p) >= 2**(len(zs)-1)
        vals = {vp(z, p) for z in zs}
        assert max(counts.values()) <= 2**(len(zs)-len(vals))
        # The same unit and enlargement of precision preserve the projection.
        for x in counts:
            new = x * pow(5, -1, m) % m + 2*m
            assert new * 5 % m == x
        print("orders", len(vals), "sign states", len(counts))


if __name__ == "__main__":
    check_schedule()
    check_profiles()
    check_large_jump()
    check_signs()
