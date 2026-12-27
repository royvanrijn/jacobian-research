"""Finite matrix checks for HYPERKAHLER_BRAUER.md. Python 3, no dependencies."""

from itertools import product
from math import gcd


def require(condition, data):
    if not condition:
        raise AssertionError(data)


def check_frobenius(p, ell, expected):
    count = 1 + sum((y*y - x**3 + x - 1) % p == 0
                    for x, y in product(range(p), repeat=2))
    trace = p + 1 - count
    require(count == expected and all((x*x - trace*x + p) % ell
                                      for x in range(ell)), (p, count, trace))
    print(f"F_{p}: {count} points, trace {trace}, irreducible mod {ell}")


def multiply(left, right):
    a, b, c, d = left
    x, y, z, w = right
    return a*x + b*z, a*y + b*w, c*x + d*z, c*y + d*w


def stabilizer_pairs(n):
    # A common lift matters: dividing an upper entry *after* reduction loses data.
    for a, b, c, d in product(range(n), repeat=4):
        det = a*d - 6*b*c
        if gcd(det, n) == 1:
            inv = pow(det, -1, n)
            yield (a, b, 6*c, d), tuple(t*inv % n for t in (d, -6*b, -c, a))


def quotient(matrix, n):
    x, y, z, w = matrix
    return y % n, z % n, (w - 6*x) % n


def check_mixed(n):
    # Start with every class. Test the actual left/right action, including
    # every stabilizer pair, without imposing the fixed equations first.
    trans = {(x, y, z, -6*x % n) for x, y, z in product(range(n), repeat=3)}
    quot = {(0, y, z, w) for y, z, w in product(range(n), repeat=3)}
    pairs = 0
    for left, right in stabilizer_pairs(n):
        pairs += 1

        def act(matrix):
            return tuple(t % n for t in multiply(multiply(left, matrix), right))

        trans = {m for m in trans if act(m) == m}
        quot = {m for m in quot if quotient(act(m), n) == m[1:]}
    units = sum(gcd(i, n) == 1 for i in range(n))
    require(pairs == n*n*units**2, (n, pairs))
    require(trans == {(x, 0, 0, -6*x % n) for x in range(n) if 12*x % n == 0},
            (n, trans))
    require(quot == {(0, y, z, 0) for y, z in product(range(n), repeat=2)
                     if 2*y % n == 2*z % n == 0}, (n, quot))
    require({quotient(m, n) for m in trans} == {(0, 0, 0)}, n)
    print(f"level {n}: {pairs} pairs, fixed T={len(trans)}, Q={len(quot)}, image=0")


def pairing(left, right):
    a, b, c = left
    x, y, z = right
    return a*y + b*x - 6*c*z


def check_marking(s, levels):
    h = (s, 6*s, 1)
    t = ((1, -6, 0), (0, 6//s, 1))
    require(pairing(h, h) > 0 and all(pairing(h, v) == 0 for v in t), s)
    sizes = []
    for n in levels:
        kernel = [(x, y) for x, y in product(range(n), repeat=2)
                  if all(pairing(v, (x, y, 0)) % n == 0 for v in t)]
        require(len(kernel) == gcd(n, 6//s), (n, s, kernel))
        sizes.append(len(kernel))
    print(f"s={s}: pairing kernel sizes {sizes}")


if __name__ == "__main__":
    check_frobenius(3, 2, 7)
    check_frobenius(5, 3, 8)
    levels = (2, 4, 8, 3, 9, 27)
    for level in levels:
        check_mixed(level)
    for divisor in (1, 2, 3, 6):
        check_marking(divisor, levels + (36,))
