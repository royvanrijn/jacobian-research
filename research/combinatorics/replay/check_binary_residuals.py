"""Small exact checks for BINARY_RESIDUALS.md. No enumeration of codes."""
from collections import Counter
from itertools import combinations, product
from math import comb


def coefficients(n, w):
    # Multiply the linear factors, independently of any moment equations.
    c = [1, 0, 0, 0, 0]
    for i in range(n):
        for j in range(4, 0, -1):
            c[j] += (-1 if i < w else 1) * c[j - 1]
    return c[1:]


def check_weights():
    for n, d, endpoints in [(36, 12, (130, 30)), (24, 6, (24, 8))]:
        for w in [0, *range(d, n - d + 1, 2), n]:
            a, b, c, e = coefficients(n, w)
            q = (-1) ** (w // 2)
            if n == 36:
                p, m = 79 + 12*b + e + 16*q, 11*a + c + 4*a*q
            else:
                p, m = 22 + 6*b + e - 16*q, 5*a + c - 4*a*q
            if w in (0, n):
                assert (p, abs(m)*2) == tuple(512*x for x in endpoints)
                assert (m > 0) == (w == 0)
            else:
                assert p == 512*((w == d) + (w == n-d))
                assert m == 256*((w == d) - (w == n-d))

    for w in range(11, 24):
        a, b, _, e = coefficients(34, w)
        q = (-1) ** (w // 2)
        if w % 2:
            assert 67 + 11*b + e - 16*q == 512*(w in (11, 23))
        else:
            assert 47 + 9*b + e == 8*a*q
    for w in [0, *range(7, 18), 24]:
        a, b, _, e = coefficients(24, w)
        q = (-1) ** (w // 2)
        if w % 2:
            assert 36 + 8*b + e == 256*(w in (7, 17))
            assert -12 - 4*b - e == 8*a*q
        else:
            assert e == -22 - 6*b + 16*q + 12288*(w in (0, 24))


def griesmer(k, d):
    return sum(-(-d // (1 << i)) for i in range(k))


def check_bounds():
    minima = []
    for r in range(0, 11, 2):
        h = 32 >> (r // 2)
        lower = []
        for p in range(18):
            pos = ((1 << r) + (1 << (r // 2))) // 2
            s = min(2*pos, pos+p, 34-griesmer(10-r, 12))
            t = 3 + s*h//4 - 9*p
            if t >= comb(p, 2):
                count = 134 - 22*p + 4*comb(p, 2) - 2*t
                assert count > h
                lower.append(count - (h if r else 0))
        minima.append(min(lower))
    assert minima == [92, 68, 80, 98, 106, 107]

    # Minimum possible loss on the fifteen directions in the rank-four
    # subspace, allowing additional pairs from outside in each direction.
    losses = []
    for points in combinations(range(1, 16), 8):
        pairs = Counter(a ^ b for a, b in combinations(points, 2))
        losses.append(sum(comb(max(1, pairs[a])-1, 2) if a in points
                          else comb(pairs[a], 2) for a in range(1, 16)))
    assert len(losses) == 6435 and min(losses) == 7

    # Maximize the joint cost of triples and contributing coordinates.
    for r in range(0, 11, 2):
        h = 32 >> (r // 2)
        for s in range(min(1 << r, 36-griesmer(11-r, 12))+1):
            loss = 0
            if r == 4 and s >= 9:
                inside = 6 if s == 9 else comb(s-1, 2)-15-(s-1)
                loss = min(inside, comb(s, 2)-16)
            assert 128 - 4*((35-loss)//3) - s*h >= 20
        cap = 36-griesmer(11-r, 12)
        assert h*min((1 << r)+1, cap) <= 80
        for d in (0, 1):
            assert h*min((1 << r)+d, cap-2) <= 64+16*d
    assert max(2+k+(34-(k-1)*(k-2)//2)//3 for k in range(17)) == 16

    for r, e, p in product(range(0, 9, 2), range(2), range(4)):
        h = 1024 >> (r // 2)
        for g in (-h, 0, h):
            b = 2 + g//64 - 6*p
            for t in range(-b, b+1, 2):
                v = -128*(12 + 4*(2*e-p) + t)
                if abs(v) <= h*min((1 << r)+p, 24-griesmer(9-r, 8)):
                    assert r <= 6
                    assert 24 <= 72+16*(2*e-p)+2*t <= 80+16*e


def check_partitions():
    # Use representatives with the last bit zero. Each quotient line
    # occurs once with its three labels in increasing order.
    mask = (1 << 11) - 1
    lines = bad = 0
    for x, y in combinations(range(1, 1024), 2):
        z = x ^ y
        if z < y:
            continue
        lines += 1
        a, b, c = sorted(min(w.bit_count(), 11-w.bit_count()) for w in (x, y, z))
        direct = any((u | v | w) == mask and not (u & v or v & w or w & u)
                     for u, v, w in product((x, mask^x), (y, mask^y), (z, mask^z)))
        assert direct == (a+b == c or a+b+c == 11)
        bad += direct
    assert lines == 1023*1022//6
    # Partitions of 11 labelled positions into three nonempty blocks.
    assert bad == (3**11 - 3*2**11 + 3)//6
    print(lines, "quotient lines,", bad, "admit a partition")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_weights()
    check_bounds()
    check_partitions()
    print("weight identities and numerical bounds passed")
