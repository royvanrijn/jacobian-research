"""Exact local checks for ERDOS_404_PROGRESSION_FILTERS.md. Python 3."""
from collections import Counter
from itertools import combinations, permutations, product
from math import prod

from verify_erdos404_taylor_escape import J, det, rows


def recurrence_rank():
    p, r = 257, 17
    N = 5*p**r
    ds = [30000-i for i in [0, 1, 3, 5, 6, 9, 10, 11, 13, 14, 17, 18]]
    U = r + J(ds[0], p)
    h = (U+r-1)//r
    Q = p**U
    nums = [1]
    for d, e in zip(ds, ds[1:]):
        nums.append(nums[-1]*prod(N-j for j in range(e+1, d+1)) % Q)
    n = len(ds)
    R = []
    for i in range(n-h):
        a = list(rows(ds[i:i+h+1], h))
        cof = [(-1)**j*det(a[:j]+a[j+1:]) for j in range(h+1)]
        row = [0]*i + cof + [0]*(n-h-i-1)
        assert sum(x*y for x, y in zip(row, nums)) % Q == 0
        R.append(row)
    # Test every signed representation of three further sites by two
    # chosen sites, adding both a fixed tail and irregular observations.
    count = 0
    for v in product((-1, 0, 1), repeat=6):
        M = [(1, 0), (0, 1)] + list(zip(v[::2], v[1::2]))
        M.extend([(1, -1), (-1, 0), (1, 1), (0, 1), (-1, 1), (0, 0), (1, 0)])
        assert len(M) == n
        a = [[sum(x*y for x, y in zip(row, col)) for col in zip(*M)] for row in R]
        assert any(det([i, j]) for i, j in combinations(a, 2))
        count += 1
    print("Cofactor products with full column rank", count, "Taylor order", h)


def plus(poly, exponent, coeff):
    poly[exponent] += coeff
    if not poly[exponent]:
        del poly[exponent]


def factors(terms, Q):
    """Sparse product of 1-X^u in the cyclic group algebra."""
    ans = Counter({0: 1})
    for u in terms:
        for i, c in list(ans.items()):
            plus(ans, (i+u) % Q, -c)
    return ans


def cofactor_expansion(z, j, i):
    # Cofactor for exponent row j and site column i of (X^(k*z_l)).
    exps = [k for k in range(len(z)) if k != j]
    sites = [l for l in range(len(z)) if l != i]
    for perm in permutations(sites):
        inv = sum(u > v for u, v in combinations(perm, 2))
        yield sum(z[l]*k for k, l in zip(exps, perm)), (-1)**(inv+i+j)


def interpolation(p, extra, c, step):
    r, layers = 9, 36
    N = 3*p**(r+extra)
    B = N-layers*p
    Q = p**(r+J(layers*p-1, p))
    def weight(layer):
        v = 1
        for i in range(1, layer*p+1):
            v = v*(B+i) % Q
        return v

    # Four alternatives on two early sites, then one of three later masks.
    x, y = weight(2), weight(3)
    a, b = weight(9), weight(10)
    xs = [0, x, y, (x+y) % Q]
    ys = [a, b, (a+b) % Q, b]
    V = [c+j*step for j in range(len(xs))]
    fine = [j for j, v in enumerate(V) if v % p**4]
    H = Q//p**2
    assert all(H*w % Q == 0 for w in xs+ys)
    z = [step*w % Q for w in xs]
    if step == p**(r+29):
        # The step disappears at the late sites but the common phase is nonzero.
        assert len(set(z)) == 4
        for w in ys:
            assert len({v*w % Q for v in V}) == 1 and c*w % Q
        print("Collapsed progression, boundary valuation", r+extra)
        return
    assert len(set(z)) == 4
    sep = min(min((i-j) % Q, (j-i) % Q) for i, j in combinations(z, 2))
    assert sep > 0
    # Clear the Vandermonde determinant and all late denominators.
    # All are nonzero at a primitive Q-th root by the preceding separation
    # and the following divisibility check. No floating point is used.
    den = [V[j]*ys[j] % Q for j in fine]
    assert all(den)
    common = factors(den, Q)
    vand = Counter()
    for perm in permutations(range(len(z))):
        inv = sum(i > j for i, j in combinations(perm, 2))
        plus(vand, sum(k*z[i] for k, i in enumerate(perm)) % Q, (-1)**inv)
    for t in [0] + [V[k]+u*H for k in fine for u in (0, 1, p*p-1)]:
        result = Counter()
        for exp, coef in vand.items():
            for e, val in common.items():
                plus(result, (exp+e) % Q, coef*val)
        if t == 0:
            mass = result.copy()
            assert mass
        for j in fine:
            others = [V[k]*ys[k] for k in fine if k != j]
            part = factors(others+[t*ys[j]], Q)
            for i, site in enumerate(xs):
                for v, sign in cofactor_expansion(z, j, i):
                    for e, val in part.items():
                        plus(result, ((t-c)*site+v+e) % Q, -sign*val)
        assert (result == mass) if t == 0 else not result
    print("Cleared filters, valuation", r+extra, "fine positions", fine,
          "step", step, "spacing floor at scale Q", sep)


def exponents():
    # All exponents in thousandths.
    H, n, exc, beta = 660, 335, 328, 760
    assert 3*n > 1000 and exc < n and H+n == 995
    assert 2*beta-3*exc < 2*exc
    rank1, rank2 = beta-exc//2, beta-exc
    assert rank1 == 596 and rank2 == 432
    assert max(rank1, 3*rank2//2, 2*exc) == 656 < H
    assert 3*max(rank2//2, exc) < 1000


def path_budget():
    # Fractional exponents in ten-thousandths. A type is a point, line or box.
    # A point has length 1, hence exponent 0.
    tau = (3280, 260, 20)
    length = (0, 6040, 4362)
    lines = (tau[0], tau[1], tau[2]+length[2]//2)
    total = [a+b for a, b in zip(tau, length)]
    costs = [g+s for g, s in zip(lines, total)]
    assert lines == (3280, 260, 2201) and max(lines) < 3290
    assert costs == [6560, 6560, 6583] and max(costs) < 6590 < 6600
    n0, n, menu, beta = 3350, 3340, 5, 7700
    assert 3*n > 10000 and n0-n+menu < min(tau)
    assert beta-n//2 < length[1] and beta-n < length[2]
    assert tau[0]-(beta-3*n//2) > min(tau)
    # Exact common-threshold stopping. Each signed parent is the sum
    # of its children. The right branch has an early small stop.
    price = {(): 1, (0,): 1, (1,): 2, (0, 0): 2, (0, 1): 3}
    mass = {(): 9, (0,): 8, (1,): 1, (0, 0): 15, (0, 1): -7}
    small = {(1,)}
    counts = Counter()

    def cut(node, t):
        if node in small:
            return [node]
        if t <= price[node]:
            counts[node] += 1
            return [node]
        return [v for bit in (0, 1) for v in cut(node+(bit,), t-price[node])]

    for t in range(1, 5):
        stopped = cut((), t)
        assert sum(mass[v] for v in stopped) == mass[()]
        assert sum(abs(mass[v]) for v in stopped) >= abs(mass[()])
    assert all(counts[v] <= price[v] for v in price)
    assert counts == Counter({(): 1, (0,): 1, (0, 0): 2, (0, 1): 2})
    print("Matched path checks, log cost exponents / 10000", costs)


if __name__ == "__main__":
    path_budget()
    exponents()
    recurrence_rank()
    for extra in (0, 1, 36):
        for c, step in [(19, 257**9), (257**9-2, 1), (19, 257**38)]:
            interpolation(257, extra, c, step)
