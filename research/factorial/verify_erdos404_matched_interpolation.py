"""Integer tests for the proof ingredients in ERDOS_404_MATCHED_INTERPOLATION.md."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

from verify_erdos404_taylor_escape import J, det, rows


def irregular():
    # Order two, with some observations forced to use different denominators.
    p, r = 257, 12
    ds = [2800, 2791, 2785, 2777, 2710, 2700, 2692, 2682, 2588]
    U = r + J(ds[0], p)
    assert r < U <= 2*r
    Q = p**U
    n = len(ds)
    cofactor = []
    for i in range(n-2):
        a = list(rows(ds[i:i+3], 2))
        c = [(-1)**j*det(a[:j]+a[j+1:]) for j in range(3)]
        assert all(c)
        cofactor.append([0]*i+c+[0]*(n-3-i))
    for N in [5*p**r, p**(r+1), p**(3*r)]:
        X = [13]
        for d, e in zip(ds, ds[1:]):
            X.append(X[-1]*prod(N-j for j in range(e+1, d+1)) % Q)
        assert all(sum(a*b for a, b in zip(R, X)) % Q == 0 for R in cofactor)
    cnt = 0
    for ds0 in product(range(1, 4), repeat=5):
        d = (1, 1, 1, 1) + ds0
        # The first four observations are the selected coordinates.
        M = [[int(j == i) if i < 4 else (3*i+5*j) % 7-3
              for j in range(4)] for i in range(n)]
        H = []
        for i, R in enumerate(cofactor):
            mult = prod(d[i:i+3])
            H.append([sum(R[l]*mult*M[l][j]//d[l] for l in range(n))
                      for j in range(4)])
            for j in range(4):
                assert H[-1][j] == sum(Fraction(R[l]*mult*M[l][j], d[l])
                                        for l in range(n))
        assert any(det([H[i] for i in subset]) for subset in combinations(range(n-2), 4))
        cnt += 1
    print("Rational coefficient matrices with full column rank", cnt)


def deals():
    count = 0
    for k in range(1, 6):
        for digits in product(range(k+1), repeat=5):
            boxes = [set() for _ in range(k)]
            t = 0
            for site, digit in enumerate(digits):
                for _ in range(digit):
                    assert site not in boxes[t % k]
                    boxes[t % k].add(site)
                    t += 1
            assert max(map(len, boxes)) == (sum(digits)+k-1)//k
            assert tuple(sum(i in b for b in boxes) for i in range(5)) == digits
            count += 1
    print("Balanced deals", count)


def scale_bounds():
    # Uniform inequalities used within a group and at the next group.
    for m in range(2, 121):
        assert 100**m > 2*8**(m+1)
        assert 100*8**(m+1) < 1000**m
        for i in [1, m]:
            g = Fraction(1, 1000**(i*m))
            for j in [1, m-1]:
                k = 8**(m+2-j)*g
                assert (1-g)*(1-k/4) > 1-k/3
    print("Scale comparisons through 120 terms")


def section(w, indices, modulus):
    S = {0: 0}
    for i in indices:
        for x in list(S.values()):
            S.setdefault((x+w[i]) % modulus, x+w[i])
    assert len(S) == modulus
    return S


terms = [(pi, (-1)**sum(pi[i] > pi[j] for i, j in combinations(range(4), 2)))
         for pi in permutations(range(4))]


def nonzero_at_primitive(exponents, p, M):
    # Phi_{p^r}(X) = sum_{i=0}^{p-1} X^{i*M/p}. The determinant has
    # at most 24 nonzero monomials after reduction modulo X^M-1.
    # Since p>24, divisibility would force this entire remainder to vanish.
    assert p > 24
    f = Counter()
    for pi, sign in terms:
        f[sum(exponents[i][pi[i]] for i in range(4)) % M] += sign
    return any(f.values())


def actual(extra):
    p, r = 257, 4
    N = 5*p**(r+extra)
    W = 3*p
    q, M = p**J(W-1, p), p**r
    Q = q*M
    w = [1]
    for i in range(1, W):
        w.append(w[-1]*(N-W+i) % Q)

    offsets = [i for i in range(2, p-1)
               if i not in (4, 9, 43, 115, 143, 165, 199, 211, 234)]
    template = [offsets[4+8*j] for j in range(29)]
    assert len(template) == 29
    # The first two layers supply actual shifts using only one template.
    S = section(w, template+[p+i for i in template], q)
    V = [0, w[0], w[p], w[0]+w[p]]
    assert len(set(v % q for v in V)) == 4
    tests = [(0, 1, 2, 3), (0, 1, p, p**3), (0, p**2, 2*p**2, p**3)]
    passed = Counter()
    angles = Counter()
    for b in range(q):
        # Starting from requested b, subtract the template label b-v,
        # then v. The four removed masks all have the actual label b.
        z = [(S[(b-v) % q]+v) % Q for v in V]
        assert all(a % q == b for a in z)
        z = [(a-b)//q for a in z]
        for a in (1, p, p**2, p**3):
            if any((u-z[0])*a % M for u in z[1:]):
                angles[a] += 1
        for chars in tests:
            mat = [[a*u % M for a in chars] for u in z]
            if nonzero_at_primitive(mat, p, M):
                passed[chars] += 1
    angular = [angles[a] for a in (1, p, p**2, p**3)]
    ranks = [passed[t] for t in tests]
    assert angular == [q]*4 and ranks == [q]*3
    print("Boundary valuation", r+extra, "angle splits", angular, "rank four", ranks)


if __name__ == "__main__":
    irregular()
    deals()
    scale_bounds()
    for extra in (0, 1, 8):
        actual(extra)
