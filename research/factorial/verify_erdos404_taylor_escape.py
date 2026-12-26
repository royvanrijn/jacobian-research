"""Integer tests for the irregular Taylor recurrence and phase escape."""
from itertools import combinations
from math import factorial, prod


def det(matrix):
    # Bareiss elimination, including zero pivots.
    a = [row[:] for row in matrix]
    sign, divisor = 1, 1
    for i in range(len(a)-1):
        if not a[i][i]:
            k = next((j for j in range(i+1, len(a)) if a[j][i]), None)
            if k is None:
                return 0
            a[i], a[k] = a[k], a[i]
            sign *= -1
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                val = a[j][k]*a[i][i] - a[j][i]*a[i][k]
                a[j][k], rem = divmod(val, divisor)
                assert not rem
        divisor = a[i][i]
    return sign*a[-1][-1]


def rows(ds, h):
    a = [1] + [0]*(h-1)
    yield a
    for d, e in zip(ds, ds[1:]):
        for j in range(d, e, -1):
            a = [b-j*c for b, c in zip([0]+a[:-1], a)]
        yield a


def minors():
    count = 0
    for h in range(1, 8):
        for lengths in combinations(range(12), h):
            ds = [49-l for l in lengths]
            mat = list(rows([49]+ds, h))[1:]
            positive = [[(-1)**(n+j)*x for j, x in enumerate(row)]
                        for n, row in zip(lengths, mat)]
            assert det(positive) > 0
            count += 1
    print("Positive coefficient minors", count)


def J(n, p):
    s = 0
    while n:
        n //= p
        s += n
    return s


def check(r, extra, start, t):
    p = 257
    N = 5*p**(r+extra)
    ds = [start-i for i in range(1300) if i % 7 not in (2, 5)]
    assert p**r > ds[0] and ds[-1] > 0 and 1 <= t <= r
    U = t+J(ds[0], p)
    h = (U+r+extra-1)//(r+extra)
    gap = max(i-j for i, j in zip(ds, ds[h:]))
    C = factorial(h)*(1+ds[0])**(h*gap)
    Q = p**U
    dl = ds[-h]
    assert prod(range(dl+1, ds[0]+1))*dl > Q*C*ds[0]
    assert (h+1)*C < Q  # stronger than using the first denominator alone
    nums = [1]
    for d, e in zip(ds, ds[1:]):
        val = nums[-1]*prod(N-j for j in range(e+1, d+1))
        nums.append((val+Q//2) % Q-Q//2)
    assert max(map(abs, nums))*(h+1)*C >= Q
    nonzero = 0
    for i in range(len(ds)-h):
        mat = list(rows(ds[i:i+h+1], h))
        cof = [(-1)**j*det(mat[:j]+mat[j+1:]) for j in range(h+1)]
        assert all(cof) and max(map(abs, cof)) <= C
        assert all(sum(a*b for a, b in zip(cof, col)) == 0
                   for col in zip(*mat))
        value = sum(a*b for a, b in zip(cof, nums[i:i+h+1]))
        assert value % Q == 0
        nonzero += int(value != 0)
    assert nonzero
    print("depth", r, "valuation", r+extra, "precision", U, "order", h,
          "gap", gap, "nonzero integer windings", nonzero)


if __name__ == "__main__":
    minors()
    for extra in (0, 5, 20, 45, 120):
        check(35, extra, 30000, 35)
    check(35, 0, 30000, 11)
    assert all(k+e+max(k, e) < 630 for k, e in [(314, 0), (260, 100)])
