"""Finite controls for the two-prime test and (17)–(19). Python 3.12, stdlib."""

from fractions import Fraction as Q
from itertools import permutations, product, combinations
from math import factorial


def compose(g, h):
    return tuple(g[i] for i in h)


def weil(x, y):
    # The three nonzero vectors are permuted by every element of GL(2,2).
    return int(bool(x and y and x != y))


def check_symbols():
    group = [(0,) + p for p in permutations((1, 2, 3))]
    identity = group[0]
    active = [g for g in group if compose(g, g) == identity]
    assert len(active) == 4
    cosets = 0
    for p, q in product(active, repeat=2):
        xbasis = [i for i in range(1, 4) if p[i] == i][:2]
        ybasis = [i for i in range(1, 4) if q[i] == i][:2]
        # Pair against invariants to work in coinvariants without choosing a lift.
        blocks = {}
        for h in group:
            key = frozenset(compose(a, compose(h, b))
                            for a in (identity, q) for b in (identity, p))
            inv = tuple(h.index(i) for i in range(4))
            pairs = list(product(xbasis, ybasis))
            bits = [weil(h[x], y) for x, y in pairs]
            assert bits == [weil(x, inv[y]) for x, y in pairs]
            block = sum(bit << i for i, bit in enumerate(bits))
            assert blocks.setdefault(key, block) == block
        assert sum(map(len, blocks)) == 6
        span = {0}
        for block in blocks.values():
            span |= {a ^ block for a in span}
        assert len(span) == 2 ** (len(xbasis) * len(ybasis))
        if p == q != identity:
            # Toggling just the residual identity cannot detect this line pair.
            assert blocks[frozenset((identity, p))] == 0 and 1 in span
        cosets += len(blocks)
    for depth in range(1, 8):
        full = (1 << depth) - 1
        for subset in range(full + 1):
            # Apply the group norm to each coordinate basis vector.
            positions = [x for x in range(full + 1) if x & subset == x]
            for x in positions:
                image = 0
                for delta in range(full + 1):
                    image ^= 1 << (x ^ (delta & subset))
                assert image == ((1 << (full + 1)) - 1 if subset == full else 0)
    return len(active) ** 2, cosets


def check_stopping():
    # Exhaust early-coordinate multisets on a discrete grid, including ties.
    cases = 0
    for n in range(9):
        for locations in combinations(range(8), n):
            ys = tuple(i // 2 for i in locations)
            for d in range(1, 5):
                assignment = any(all(y >= i for i, y in enumerate(selected))
                                 for selected in combinations(ys, d))
                shortage = any(sum(y >= i for y in ys) < d - i for i in range(d))
                assert assignment != shortage
                cases += 1
    # Rational intervals from the atanh series and alternating exponential series.
    lo = 2 * sum(Q(1, (2*i+1)*3**(2*i+1)) for i in range(8))
    hi = lo + 2 * Q(1, 17*3**17) * Q(9, 8)
    exp_hi = sum(Q((-1)**i, 2**i * factorial(i)) for i in range(9))
    exp_lo = exp_hi - Q(1, 2**9 * factorial(9))
    ka, kb = (1-exp_hi)/3, (1-exp_lo)/3
    rho = exp_lo/4 + exp_lo**2/8
    eta = Q(2, 100000)
    assert rho > Q(19, 100) > kb
    assert lo*(1-2*kb) > Q(1, 2) > 3*kb
    assert Q(99, 100)*min(lo/5, rho) - eta > Q(13, 100)
    assert Q(996, 1000)*ka - eta > Q(13, 100)
    assert 4*hi < 3 and 7*hi < 5  # 16 < exp(3) and 96 < 128 < exp(5)
    assert Q(18, 100)*hi < Q(128, 1000)
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    pairs, cosets = check_symbols()
    cases = check_stopping()
    print(f"PASS {pairs} active pairs, {cosets} double cosets, norm depths 1..7, "
          f"{cases} schedules and rational saving margins")
