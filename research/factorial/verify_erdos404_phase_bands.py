"""Exact local regression tests for ERDOS_404_PHASE_BANDS.md."""
from collections import Counter
from itertools import product
from math import prod


def center(x, q):
    return (x + q // 2) % q - q // 2


def ordinary():
    p = 257
    labels, w = {0}, 1
    for i in range(1, 12):
        w = i * w % p
        if i >= 2:
            labels |= {(x + w) % p for x in labels}
    assert labels == set(range(p))
    print("Ordinary anchors 2 through 11 cover", len(labels))


def signed():
    # Coefficients in Z[z]/(z^Q-1), before division by the total mass.
    p, Q = 3, 3**6
    for N in (3**4, 2 * 3**5, Q):
        ws = [1]
        for j in range(1, 4*p):
            ws.append(ws[-1] * (N-4*p+j) % Q)
        pool = [ws[j*p+i] for j in range(4) for i in (0, 1)]
        rows = [1, 2, 4, 5]
        for L in (1, 3, 6):
            adj = [{i for i, w in enumerate(pool)
                    if abs(center(v*w, Q))*p**L >= Q} for v in rows]
            match = next((sites for sites in product(*adj)
                          if len(set(sites)) == len(rows)), None)
            if match is None:
                assert any(len(set().union(*(adj[i] for i in idx))) < len(idx)
                           for idx in ([i for i in range(len(rows)) if m >> i & 1]
                                       for m in range(1, 1 << len(rows))))
                continue
            weights = [pool[i] for i in match]
            for t in [0] + rows:
                coeff = [0]*Q
                for bits in product((0, 1), repeat=len(rows)):
                    power = sum((t if bit else v)*w
                                for bit, v, w in zip(bits, rows, weights))
                    coeff[power % Q] += (-1)**bits.count(0)
                # The killed coefficients vanish even before specialization.
                if t:
                    assert not any(coeff)
                else:
                    assert coeff[Q//p:] != coeff[:-Q//p]
    print("Signed factors checked on distinct physical sites")


def val(x, p):
    assert x
    g = 0
    while x % p == 0:
        g += 1
        x //= p
    return g


def J(x, p):
    d = 0
    while x:
        x //= p
        d += x
    return d


def unit_product(first, last, modulus, p):
    # The arguments specify the half-open product (first,last].
    x = 1
    for j in range(first+1, last+1):
        x = x * (j // p**val(j, p)) % modulus
    return x


def vote(p, a, u, off, beta, boundary, steps):
    """Only the incoming residues and public positions enter the prediction."""
    assert 0 <= boundary < p**u and 0 <= beta < p**u
    y = boundary-off
    n = y-steps*p
    d = J(off+steps*p-1, p) - J(off-1, p)
    small, full = p**(u-a), p**(u+d)
    t = unit_product(n, y, small, p)
    b = center(beta * pow(t, -1, small), small)
    c = center(b * (n+1), small)
    new = (c * pow(b, -1, full)-1+steps*p+off) % full
    if new % p**u != boundary:
        return None
    mid = new-off-p
    midmod = p**(u+val(off, p))
    midbeta = b * unit_product(new-off-steps*p, mid, midmod, p) % midmod
    return new % midmod, midbeta


def actual_votes():
    # Three probes to the left of Y-p. At the second probe the unit
    # numerator is prescribed. The first is transported through p sites,
    # and the third requires an inverse. No global Fourier mass assumed.
    p, a, r, L = 257, 3, 5, 24
    off = 10*p**2
    u = r + J(off-1, p)
    assert off+4*p < p**a and val(off, p) == 2
    mod = p**u
    for g, sign in ((r, 1), (r+1, -1), (r+2, 1)):
        N = sign * p**g * pow(3, -1, p**(u+8)) % p**(u+8)
        assert val(N, p) == g and N % p**(u+2) >= mod
        y = N-off
        # The small rational representative of N keeps two pairs tiny.
        b2 = 3**(p+1)
        b1 = b2 * unit_product(y-3*p, y-2*p, p**(u+3), p) % p**(u+3)
        b3 = b2 * pow(unit_product(y-4*p, y-3*p, p**(u+5), p),
                      -1, p**(u+5)) % p**(u+5)
        mid = b1 * unit_product(y-2*p, y-p, p**(u+2), p) % p**(u+2)
        incoming = mid * unit_product(y-p, y, mod, p) % mod
        good = []
        for j, b in enumerate((b1, b2, b3), 2):
            n = y-j*p
            d = J(y, p)-J(n, p)
            assert d == j+1 and 2*(d+a) <= L
            full = p**(u+d)
            good.append(max(abs(center(x, full)) for x in (b, (n+1)*b))
                        * p**L < full)
        assert good == [True, True, False]
        for l in (1, p**(L//4)-1):
            answers = [vote(p, a, u, off, l*incoming % mod, N % mod, j)
                       for j in range(2, 5)]
            truth = (N % p**(u+2), l*mid % p**(u+2))
            assert answers[0] == answers[1] == truth != answers[2]
            assert Counter(answers).most_common(1) == [(truth, 2)]
        print("257, boundary depth", g, "incoming digits", u,
              "recovered digits", 2, "good votes", sum(good), "of 3")


if __name__ == "__main__":
    ordinary()
    signed()
    actual_votes()
    for kappa, ell in ((310, 315), (365, 260)):
        assert 3*ell < 1000 and kappa+ell < 630
        assert max(0, kappa-ell) in (0, 105)
