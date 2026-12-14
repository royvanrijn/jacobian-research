"""Finite checks for COLLATZ_PAIRED_RETURNS.md. Python 3, standard library."""
from fractions import Fraction


def T(x):
    return (3*x+1 if x % 2 else x)//2


def A(t):
    return 81*t+2


def B(t):
    return 729*t+20


def path(x, h):
    values = [x]
    for _ in range(h):
        values.append(T(values[-1]))
    return values, ''.join(str(v % 2) for v in values[:-1])


def seed(word):
    """Solve A(t)'s parity prefix bit by bit, with t in [0,2^h)."""
    t = 0
    for i, bit in enumerate(word):
        if path(A(t), i)[0][-1] % 2 != int(bit):
            t += 1 << i
    return t


def suffixes(word):
    """Affine intercept C/2^j and slope 3^q/2^j for each suffix."""
    power = 1
    C = 0
    for j, v in enumerate(reversed(word), 1):
        C = 2*C+int(v)*power
        power *= 3**int(v)
        yield 1 << j, power, C


U = "0111011100000000"
V = "01110100101000000"
G = "011101111010001011110101011100000000"


def verify(word, record=False):
    h = len(word)
    n = word.count('1')
    t = seed(word)
    x, w = path(A(t), h)
    y, v = path(B(t), h)
    m, rem = divmod(x[-1]-2, 81)
    assert w == word and n == v.count('1') and rem == 0
    assert y[-1] == B(m)
    for start, end, bits in [(x[0], x[-1], w), (y[0], y[-1], v)]:
        row = list(suffixes(bits))
        den, num, C = row[-1]
        assert den*end == num*start+C and num == 3**n
        assert end % 81 == (2 if bits == w else 20)
        if record:
            assert all(p > q and c < 62*(p-q) for p, q, c in row)
            assert all(end*(p-q) > c for p, q, c in row)
    xi = x[-1]-Fraction(3**n*x[0], 2**h)
    zeta = y[-1]-Fraction(3**n*y[0], 2**h)
    assert zeta-9*xi == 2-2*Fraction(3**n, 2**h)
    for u in (1, 2, 7, 10**31):
        for f in (A, B):
            assert path(f(t+(u << h)), h)[0][-1] == f(m+u*3**n)
    return t, m


def close_tests():
    # Test the reductions at positive gaps and at negative differences.
    tests = 0
    for k in range(1, 10):
        for c in range(-256, 0):
            x = 1024+c % 2
            y = 3**k*x+c
            d = k+c % 2*(-1)
            assert T(y)-3**d*T(x) == (c-3**d*(c % 2))//2 < 0
            tests += 1
    for d in range(2, 10001):
        x = 1 << 30
        y = x-d
        if d % 2:
            b = (3*d-1)//2
            e = (b & -b).bit_length()-1
            x += 2 << e  # force an odd X after the initial step and e halvings
            y = x-d
            for _ in range(e+1):
                x, y = T(x), T(y)
            b >>= e
            assert x % 2 and y == 3*x-b
            x, y = T(x), T(y)
            assert x-y == (b+1)//2
        else:
            x, y = T(x), T(y)
        assert 0 < x-y < d
        tests += 1
    return tests


def exhaustive():
    hits = []
    for h in range(1, 17):
        for t in range(1 << h):
            x, y, i, j = A(t), B(t), 0, 0
            for _ in range(h):
                i, j = i+x % 2, j+y % 2
                x, y = T(x), T(y)
            if i == j and y == 9*x+2 and x % 81 == 2:
                hits.append((h, i, t, (x-2)//81))
    assert hits == [(16, 6, 33804, 376)]
    return hits


if __name__ == "__main__":
    print("All aligned parameter returns through time 16", exhaustive())
    assert verify(U) == (33804, 376)
    assert verify(V) == (21580, 120)
    assert verify(G, True) == (57931812108, 326602763)
    assert Fraction((326602763 << 36)-3**18*57931812108,
                    2**36-3**18) == Fraction(-1645659244, 68332056247)
    # After 14 steps of U the second value is three times the first plus two.
    x, y = A(seed(U)), B(seed(U))
    assert path(y, 14)[0][-1] == 3*path(x, 14)[0][-1]+2
    x, y = A(seed(V)), B(seed(V))
    assert path(y, 15)[0][-1] == 3*path(x, 15)[0][-1]+2
    for r in range(31):
        verify(U[:14]+'1'*r+U[14:]+U)
        verify(V[:15]+'1'*r+V[15:]+U)
    rows = list(suffixes(G))+list(suffixes(path(B(seed(G)), 36)[1]))
    assert min(Fraction(p, q) for p, q, _ in rows) == Fraction(134217728, 129140163)
    assert max(Fraction(c, p-q) for p, q, c in rows) == Fraction(309942511, 5077565)
    for word in (G*2, V+U+G, U*2+V+G*2):
        verify(word)
    print("Closing transitions", close_tests())
    print("Three base words, 62 padded returns and three concatenations passed.")
