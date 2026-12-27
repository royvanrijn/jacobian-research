"""Local exact tests of ERDOS_404_INTEGER_CARRY_RANK.md. Run without -O."""

from itertools import product
from math import comb, factorial, prod


def order(n, p):
    assert n
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def J(i, p):
    v = 0
    while i:
        i //= p
        v += i
    return v


def centered(z, q):
    return (z + q//2) % q - q//2


def phases(p, t, b, N, unit, start):
    """Return phases times q and the common denominator. Set Y_b by unit inversion."""
    q = p**(t + J(b, p))
    assert p**order(N, p) > b and N % p**t == 0 and unit % p
    values = {b: centered(unit, q)}
    for i in range(b, start, -1):
        values[i-1] = centered((N-i)*values[i], q)
    return values, q


def pivot(p, g, x):
    top = min(x, key=lambda i: ((p-1)*order(x[i], p)-i, i))
    P = 1
    while p*P <= g:
        P *= p
    j = (-top) % P
    v = {i: order(x[i], p) - J(i+j, p) for i in x}
    assert [i for i in x if v[i] == min(v.values())] == [top]
    return j


def toy():
    # The height and separation margins are checked directly at these sizes.
    count = 0
    for p in (3, 5, 7):
        g = p**2
        for start in (0, g-2, 2*g+1):
            for values in product((0, -1, 1, p, p*p), repeat=5):
                x = {start+i: v for i, v in enumerate(values) if v}
                if x:
                    pivot(p, g, x)
                    count += 1
    print("Toy unique minima", count)


def det(matrix):
    # Small exact fraction-free determinant.
    a = [row[:] for row in matrix]
    prev = sign = 1
    for k in range(len(a)-1):
        if not a[k][k]:
            i = next((i for i in range(k+1, len(a)) if a[i][k]), None)
            if i is None:
                return 0
            a[k], a[i] = a[i], a[k]
            sign *= -1
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                num = a[i][j]*a[k][k] - a[i][k]*a[k][j]
                a[i][j], rem = divmod(num, prev)
                assert rem == 0
        prev = a[k][k]
    return sign*a[-1][-1]


def joint():
    p, t = 3, 4
    cases = 0
    for g, n, m in ((3, 7, 18), (9, 2, 21)):
        b = n + m + g - 1
        U, f = p**J(g, p), factorial(m)
        for N in (p**t, p**(t+J(b, p))):
            Y, q = phases(p, t, b, N, 2, 0)
            assert n*q*U < f
            K = {i: Y[i-1]+i*Y[i] for i in range(1, b+1)}
            C = [sum((-1)**l * prod(range(i+1, i+l+1)) * K[i+1+l]
                     for l in range(m)) for i in range(n+g-1)]
            assert all((val-Y[i]) % f == 0 for i, val in enumerate(C))
            images = {tuple(sum(z*C[i+j] for i, z in enumerate(x)) % f
                            for j in range(g)) for x in product(range(U), repeat=n)}
            assert len(images) == U**n
            cases += len(images)
    print("Toy joint inputs", cases)


def prime257():
    p, t, b, g, m = 257, 4, 73000, 66049, 400
    f = factorial(m)
    U = t + J(b, p)
    x = {1021: 71, 3100: 1, 3101: p, 3195: p**2, 3522: p**2, 3598: p**10}
    assert max(x) <= b-g-m
    j = pivot(p, g, x)
    start = min(x)+j
    matrices = 0
    counts = []
    for v in (t, U-2, U, U+1):
        N = 3*p**v
        Y, q = phases(p, t, b, N, 1234567, start)
        K = {i: Y[i-1]+i*Y[i] for i in range(start+1, b+1)}
        for i in K:
            u = t + J(i, p)
            assert order(Y[i], p) == U-u
            assert (K[i]-N*Y[i]) % q == 0
            assert (K[i] % q == 0) == (u <= v)
        counts.append(sum(k % q != 0 for k in K.values()))
        assert f > q * sum(abs(z) for z in x.values())
        left = sum(z*Y[i+j] for i, z in x.items())
        assert 0 < abs(left) < f
        total = 0
        R = {i: 1 for i in x}
        for l in range(m):
            # Check binomial expansion on selected degrees (Vandermonde).
            if l in (0, 1, 2, 7, 18):
                for i in x:
                    assert R[i] == factorial(l)*sum(
                        comb(i, d)*comb(j+l, l-d) for d in range(l+1))
            total += (-1)**l * sum(z*R[i]*K[i+j+1+l] for i, z in x.items())
            R = {i: w*(i+j+1+l) for i, w in R.items()}
        tail = (-1)**m * sum(z*R[i]*Y[i+j+m] for i, z in x.items())
        assert total+tail == left and tail % f == 0 and total % f
        for center in range(p*((start+20+p-1)//p), b-20, p):
            if t + J(center-16, p) <= v:
                continue
            for n in (2, 5, 9, 17):
                matrix = [[K[center+s-k] for k in range(n)] for s in range(n)]
                value = det(matrix)
                divisor = p**(n*order(K[center], p))
                assert value % divisor == 0 and value % (divisor*p)
                matrices += 1
    assert counts[0] > counts[1] > counts[2] == counts[3] == 0
    print("257 exact shifts", len(counts), "fractional lengths", counts)
    print("257 determinants", matrices)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    toy()
    joint()
    prime257()
