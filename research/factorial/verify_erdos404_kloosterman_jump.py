"""Exact regressions for ERDOS_404_KLOOSTERMAN_JUMP.md."""
from fractions import Fraction
from math import prod


def prefixes(x):
    # Coefficients through degree two of products ending just before Y.
    out = [(1, 0, 0)]
    for j in range(1, x):
        a, b, c = out[-1]
        z = j - x
        out.append((z * a, z * b + a, z * c + b))
    return out


def evaluate(x, y):
    out = [1]
    for j in range(1, x):
        out.append(out[-1] * (y - x + j))
    return out


def transformed(p, x, g, d, y, modulus):
    f = prefixes(x)
    c, r, _ = f[-1]
    assert c % p**d == 0
    ci = pow(c // p**d, -1, modulus)
    # Here T=Y*C(Y) and C(Y)=F_{x-1}(Y)/p^d.
    z = y * (evaluate(x, y)[-1] // p**d) % modulus
    t = z*z // p**d
    assert (z * ci - r * t * ci**3 - y) % modulus == 0
    return z, ci, r


def trace(x, g, u):
    p = 3
    d = (x - 1) // p
    assert x in (6, 9) and d <= g-1
    L = u + d + g
    assert 2*g < L <= 3*g-2
    m, G = p**L, p**g
    beta = 2
    f = prefixes(x)
    # One single factorial, a sum, and a signed difference of two masks.
    masks = [(0,), (x-2, x-1), (0, 2, -3)]
    def val(v, I):
        return sum(v[i] if i >= 0 else -v[-i] for i in I)
    coeff = [tuple(val(t, I) for t in zip(*f)) for I in masks]
    tests = coeff + [(G*G, 0, 1), (G*G, 0, p), (0, 1, 0)]
    bins = [[0]*m for _ in tests]
    seen = set()
    for y in range(G, m, G):
        if (y // G) % p == 0:
            continue
        z, ci, r = transformed(p, x, g, d, y, m)
        ys = evaluate(x, y)
        assert ys[-1] % p**d == 0
        low = beta * pow(z // G, -1, p**u) % p**u
        actual = [val(ys, I) for I in masks] + [G*G+y*y, G*G+p*y*y, y]
        for alpha in range(low, m, p**u):
            assert (alpha * y * ys[-1] - beta * G * p**d) % m == 0
            ai = pow(alpha, -1, m)
            w = (alpha * z % m) // G
            assert w % p**u == beta
            seen.add((alpha, w))
            for ix, (a, b, c) in enumerate(tests):
                A2 = G**2 * ci**2 * c - (G**2 // p**d) * ci**3 * b * r
                phase = (alpha*a + G*w*b*ci + A2*beta*beta*ai) % m
                assert phase == alpha * actual[ix] % m
                bins[ix][phase] += 1
    assert len(seen) == (m - m//p) * p**d
    # Compare preimages and the complete reciprocal sum as polynomials
    # in a primitive m-th root, with the linear orthogonality imposed.
    for ix, (a, b, c) in enumerate(tests):
        hist = bins[ix]
        if b % p**d == 0 and a % p**(2*g-1) == 0:
            A2 = G**2 * ci**2 * c - (G**2 // p**d) * ci**3 * b * r
            for alpha in range(1, m):
                if alpha % p:
                    phase = (alpha*a + G*beta*b*ci + A2*beta**2*pow(alpha, -1, m)) % m
                    hist[phase] -= p**d
        assert hist[m//p:] == hist[:-m//p]
    print("x, g, u, h, lift pairs", x, g, u, L-2*g, len(seen))


def check_at_257():
    p, x, g, d, u = 257, 771, 4, 2, 4
    m = p**(u+d+g)
    f = prefixes(x)
    for k in (1, 2, p-1, p+1, 1+p**3, p**6-1):
        y = p**g * k
        z, ci, r = transformed(p, x, g, d, y, m)
        alpha = (1 + k*p) % m
        w = (alpha * z % m) // p**g
        beta = w % p**u
        assert beta % p
        ai = pow(alpha, -1, m)
        for t, (a, b, c) in zip(evaluate(x, y), f):
            A2 = p**(2*g) * ci**2 * c - p**(2*g-d) * ci**3 * b * r
            assert (alpha*a + p**g*w*b*ci + A2*beta**2*ai - alpha*t) % m == 0
        for c in (1, p, p*p):
            assert (alpha*c*y*y - p**(2*g)*ci**2*c*beta**2*ai) % m == 0
    print("257: 6 centers x 771 factorials, plus quadratic valuations 0, 1, 2")


def margins():
    p = 257
    theta = Fraction(1, p) + Fraction(1, p-1)
    target = Fraction(63, 100)
    low = 1 - target
    # In the critical region u,g,d <= low, 2g >= target.
    distance = min(1-2*low, target/2, target-low)
    assert distance == Fraction(26, 100)
    cost = 1 - distance - distance/2 + 3*theta*low
    assert cost < target and 13**2 < p
    print("critical leading exponent <=", cost, "<", target)


if __name__ == "__main__":
    margins()
    trace(6, 3, 3)
    trace(6, 4, 5)
    trace(9, 4, 3)
    check_at_257()
