"""Finite root calculations for W12, in the coordinates of W9."""
from check_weil_transfer import dot, mul, one, roots, w, ww, zero


def sub(x, y):
    return x[0]-y[0], x[1]-y[1]


def determinant(rows):
    if not rows:
        return one
    result = zero
    for i, x in enumerate(rows[0]):
        minor = [row[:i]+row[i+1:] for row in rows[1:]]
        term = mul(x, determinant(minor))
        result = sub(result, term if i % 2 else sub(zero, term))
    return result


def act(word, vector):
    """Use 3 times the coordinate vectors to keep entries integral."""
    for i in reversed(word):
        v = roots[i-1]
        norm, imag = dot(v, v)
        assert not imag and norm in (2, 6)
        d = norm//2
        a, b = dot(v, vector)
        assert a % d == b % d == 0
        vector = [sub(x, mul(y, (a//d, b//d))) for x, y in zip(vector, v)]
    return vector


def check():
    minor = determinant([roots[i-1] for i in (1, 2, 3, 7, 9, 10)])
    assert minor == (1, -1)
    basis = [[(3, 0) if i == j else zero for i in range(6)] for j in range(6)]
    five = [2, 9, 3, 7]
    seven = [10, 9, 1, 4, 3, 2, 4, 6, 7, 2]
    targets = [(2, w), (3, ww), (6, one), (1, w), (5, one), (4, ww)]
    for v, (j, scale) in zip(basis, targets, strict=True):
        assert act(five, v) == [mul(scale, x) for x in basis[j-1]]
        assert act(five*5, v) == v
        assert act(seven*7, v) == v
    assert act(seven, basis[0])[0] == (-1, 0)
    print("Minor 1-w, weighted 5-cycle (1 2 3 6 4), order-7 word verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are checked.")
    check()
