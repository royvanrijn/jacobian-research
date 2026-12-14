"""Exact local regression for multigraded order registers. CPython 3.12."""
from itertools import product
from math import comb


def pairings(indices):
    if not indices:
        yield ()
        return
    for j in range(1, len(indices), 2):
        for left in pairings(indices[1:j]):
            for right in pairings(indices[j+1:]):
                yield ((indices[0], indices[j]),) + left + right


def check_pairings():
    for u in range(1, 8):
        leading = set()
        for pairs in pairings(tuple(range(2*u))):
            terms = {}
            for bits in product(range(2), repeat=u):
                word = [0]*(2*u)
                for (i, j), bit in zip(pairs, bits):
                    word[i], word[j] = bit, 1-bit
                terms[tuple(word)] = (-1)**sum(bits)
            assert len(terms) == 2**u and terms[min(terms)] == 1
            assert min(terms) not in leading
            leading.add(min(terms))
        assert len(leading) == comb(2*u, u)//(u+1)


def inverse(rows, p):
    n = len(rows)
    mat = [row + [int(i == j) for j in range(n)] for i, row in enumerate(rows)]
    for i in range(n):
        j = next(j for j in range(i, n) if mat[j][i] % p)
        mat[i], mat[j] = mat[j], mat[i]
        mat[i] = [x*pow(mat[i][i], -1, p) % p for x in mat[i]]
        for j in range(n):
            if j != i:
                mat[j] = [(x-mat[j][i]*y) % p for x, y in zip(mat[j], mat[i])]
    return [row[n:] for row in mat]


def check_extraction(x, p, b):
    length = (2*x-p)//(3*b)
    vand = [[pow(z, i, p) for i in range(length)] for z in range(length)]
    inv = inverse(vand, p)
    # Recover the identity wires from columns (1, i) at each order block.
    for h in range(length):
        start = p+3*b*h
        block = [[1, start], [1, start+1]]
        left = inverse(block, p)
        for i, j in product(range(2), repeat=2):
            assert sum(left[i][k]*block[k][j] for k in range(2)) % p == (i == j)
    for indices in product(range(length), repeat=3):
        for residues in product(range(b), repeat=3):
            total = 3*p+3*b*sum(indices)+sum(residues)
            assert (total-3*p)//(3*b) == sum(indices)
    # Evaluation followed by three inverse transformations gives the diagonal.
    for z in range(length):
        for i, j, k in product(range(length), repeat=3):
            got = sum(inv[a][i]*inv[c][j]*inv[e][k]*pow(z, a+c+e, p)
                      for a, c, e in product(range(length), repeat=3))
            assert got % p == (i == j == k == z)


def check_rows(x, p, b):
    orders = range(x, 2*x)
    for flags in product(range(2), repeat=3):
        # Scaled leading vectors have first coordinate 1 beginning at the
        # first unit index. Raw unscaled log norms in base p are 0 or 1.
        rows = [-1]*(x//b)
        initial = [p if flag else x for flag in flags]
        leading_count = 0
        for i, j, k in product(orders, repeat=3):
            q, r = divmod(i-x, b)
            n = i+j+k
            assert (n-j-k-x-r)//b == q
            e = flags[0]*(i >= p)+flags[1]*(j >= p)+flags[2]*(k >= p)
            rows[q] = max(rows[q], e)
            leading_count += (e == sum(flags) and n == sum(initial))
        assert leading_count == 1
        h = len(rows)-(p-x)//b
        assert rows == [sum(flags[1:])]*(len(rows)-h)+[sum(flags)]*h
        # exp(P/d) for lambda=d=1 and its square on the tensor square.
        soft = sum(p**e for e in rows)
        assert soft == p**sum(flags[1:])*(len(rows)-h+h*p**flags[0])
        assert soft**2 == sum(p**(a+c) for a, c in product(rows, repeat=2))


def check_legendre():
    # 4 L u'' = u, w = -4 L u' at lambda = 1/2 + t.
    from fractions import Fraction
    n = 512
    u = [Fraction(1), Fraction(0)]
    for j in range(n):
        u.append((2*j-1)**2*u[j]/((j+2)*(j+1)))
    w = [-(j+1)*u[j+1]+(4*(j-1)*u[j-1] if j else 0) for j in range(n)]

    def valuation(z, p):
        if not z:
            return float("inf")
        a, b = abs(z.numerator), z.denominator
        e = 0
        while a % p == 0:
            e += 1
            a //= p
        while b % p == 0:
            e -= 1
            b //= p
        return e

    cases = 0
    for x in (8, 16, 32, 64, 128, 256):
        for p in range(x, 2*x-4):
            if any(p % k == 0 for k in range(2, int(p**0.5)+1)):
                continue
            expected = 1 if p % 4 == 3 else -1
            assert valuation(w[p], p) == expected
            assert min(valuation(z, p) for i in range(x, 2*x)
                       for z in (u[i], w[i])) == expected
            cases += 1
    print(f"Legendre interval minima at {cases} primes OK.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_legendre()
    check_pairings()
    for prime in (29, 31, 37, 41, 43):
        check_extraction(24, prime, 2)
        check_rows(24, prime, 2)
    print("Pairings through 14 positions, 5 primes, 40 local patterns OK.")
