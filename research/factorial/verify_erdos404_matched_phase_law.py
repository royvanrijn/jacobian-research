"""Exact integer checks for the positive law on a prescribed factorial fibre."""
from collections import Counter
from itertools import product
from math import comb

from verify_erdos404_matched_interpolation import section


def convolve(A, B, q, Q):
    out = Counter()
    for (x, a), n in A.items():
        for (y, b), m in B.items():
            out[(x+y) % q, (a+b) % Q] += n*m
    return out


def energy(A):
    return sum(n*n for n in A.values())


def growth():
    for k in range(1, 2001):
        assert (k+1)*comb(k, k//2)**2 <= 4**k
    q, Q, length = 5, 125, 3
    Z = Counter({(0, 0): 1})
    for i, j in [(1, 11), (2, 26), (3, 43)]:
        Z = convolve(Z, {(0, 0): 1, (i, j): 1}, q, Q)
    n = 0
    for A, B in product(range(5), repeat=2):
        X = Counter((x, (A*x*x+B*x+t) % Q)
                    for x in range(q) for t in range(length))
        D = convolve(X, Z, q, Q)
        T = D
        for k in range(2, 8):
            T = convolve(T, Z, q, Q)
            # Counts can replace probabilities since both sides have equal degree.
            assert energy(D)**k <= energy(X)**(k-1)*energy(T)
        for c in range(5):
            H = Counter()
            for (x, a), count in D.items():
                H[(a+c*x**3) % Q] += count
            assert energy(H) <= q*energy(D)
            n += 1
    print("Graph laws with a common payment for each residual label", n)


def close_pairs(S, modulus, radius, total):
    # Ordered pairs within the stated circular distance, including ties.
    assert 0 <= 2*radius < modulus and sum(S.values()) == total
    diag = energy(S)
    if radius == 0:
        return diag
    values = sorted(S)
    size = len(values)
    keys = values+[x+modulus for x in values]
    mass = [S[x] for x in values]*2
    right = window = pairs = 0
    for i in range(size):
        while right < i+size and keys[right]-keys[i] <= radius:
            window += mass[right]
            right += 1
        window -= mass[i]
        pairs += mass[i]*window
    return diag+2*pairs


def matched(j):
    p, q, M = 257, 257**2, 257**4
    N = 5*p**j
    W = 3*p
    Q = q*M
    w = [1]
    for i in range(1, W):
        w.append(w[-1]*(N-W+i) % Q)
    anchors = [4, 9, 43, 115, 143, 165, 199, 211, 234]
    offsets = [i for i in range(2, p-1) if i not in anchors]
    template = [offsets[4+8*i] for i in range(29)]
    assert len(set(anchors+template+[0])) == 39
    S = section(w, template+[p+i for i in template], q)
    payment = section(w, anchors+[p+i for i in anchors], q)
    V = [0, w[0], w[p], w[0]+w[p]]
    b = 1729
    Z = []
    for y, h in S.items():
        for v in V:
            z = (h+v+payment[(b-y-v) % q]) % Q
            assert z % q == b
            Z.append((z-b)//q)
    assert len(Z) == 4*q
    # Keep one law throughout, including when changing the character.
    stats = []
    for t in (1, 2, 3, 4):
        m = p**t
        S = Counter(z % m for z in Z)
        assert energy(S)*p**min(t, 2) < 2*len(Z)**2
        close = []
        for c in (1, 13):
            A = {(c*z) % m: count for z, count in S.items()}
            close.append(close_pairs(A, m, p**(t//2), len(Z)))
        stats.append((len(S), energy(S), *close))
    expected = {4: (264183, 264222, 2373782, 2374286),
                5: (264191, 264206, 2375400, 2378646),
                12: (264189, 264210, 2378660, 2377886)}
    assert stats[-1] == expected[j]
    print("Boundary valuation", j, "support, energy and close pairs", stats)


if __name__ == "__main__":
    growth()
    for m in (9, 10, 11):
        s = Counter((i*i+4*i) % m for i in range(16))
        for d in range((m+1)//2):
            assert close_pairs(s, m, d, 16) == sum(
                u*v for x, u in s.items() for y, v in s.items()
                if min((x-y) % m, (y-x) % m) <= d)
    for j in (4, 5, 12):
        matched(j)
