"""Integer regression checks for simultaneous boundary and frequency prediction."""
from fractions import Fraction
from math import gcd

P = 257


def require(test):
    if not test:
        raise ArithmeticError("failed prediction check")


def block(y, length, modulus):
    weights = [1]
    for i in range(1, length + 1):
        weights.append(weights[-1] * (y - length + i) % modulus)
    return weights


def ordinary():
    # N is 0 mod p^(u+1), l=p, t=u. The actual block start is
    # positive for any sufficiently large positive representative.
    u = 512
    step = P**u
    modulus = step * P
    base = block(-P, P, modulus)
    beta = base[-1] // P
    require(beta % P != 0)
    hits = []
    limit = 36 * P**13
    bound = modulus**2
    for v in range(P):
        weights = block(-P + v * step, P, modulus)
        unit = weights[-1] // P
        root = beta * pow(unit, -1, step) % step
        for z in range(P):
            alpha = root + step * z
            require(alpha * unit % step == beta)
            # Check the first site before evaluating all remaining ones.
            if limit * min(alpha, modulus - alpha)**2 >= bound:
                continue
            numerators = [(alpha * w) % modulus for w in weights[:-1]]
            error = sum(min(a, modulus - a)**2 for a in numerators)
            if error * limit < bound:
                hits.append((v, alpha))
    require(hits == [(0, 1)])
    print("Depth 1: unique low-error pair among", P**2, "lifts", hits)


def jump_two():
    # c=3, r=t=4, l=p^2, so u=4+J(p^2-1), d=2+J(p^2-1).
    length = P**2
    u, d = P + 3, P + 1
    step, scale = P**u, P**d
    modulus = scale * step
    y0 = P**4 - length
    y1 = y0 + step
    a = block(y0, length, modulus)
    b = block(y1, length, modulus)
    require(gcd(a[-1], modulus) == gcd(b[-1], modulus) == scale)
    beta = a[-1] // scale
    alpha = beta * pow(b[-1] // scale, -1, step) % step
    require((alpha * b[-1] - a[-1]) % modulus == 0)

    # f(X F_i) and f(X^2 F_i) test the two generators of F_i R under f_X.
    def fx(i, exponent):
        return (a[i] * y0**exponent - alpha * b[i] * y1**exponent) % modulus

    def killed(i):
        return fx(i, 1) == fx(i, 2) == 0

    require(not killed(0))
    i = next(i for i in range(P, length, P) if killed(i))
    k = i - P
    require(not killed(k))
    diff = fx(k, 1)
    div = gcd(modulus, diff)
    order = modulus // div
    require(1 < order <= P**2)
    coeff = ((order // 2) * pow(diff // div, -1, order)) % order
    # Expand X F_k on the actual two sites.
    c, e = (length - k - 1) * coeff, coeff
    out = (c * (a[k] - alpha * b[k]) + e * (a[k+1] - alpha * b[k+1])) % modulus
    require(out == (coeff * diff) % modulus)
    require(3 * min(out, modulus - out) >= modulus)
    require(c*c + e*e <= P**13 * 2**3)
    print("Depth 2: two-center test on", length, "sites, active earlier offset", k)


def signs():
    # Exhaustive small unit group example with opposite pairs.
    z = [1, 2, 4, 5, 7, 8]
    m = 9
    counts = [1] + [0] * (m-1)
    for t in z:
        counts = [counts[(x+t) % m] + counts[(x-t) % m] for x in range(m)]
    require(sum(counts) == 2**len(z))
    require(sum(counts[i] for i in z) * 2 >= 2**len(z))
    kappa = Fraction(6, 25)
    xi = Fraction(385, 512)
    require(kappa < xi - Fraction(1, 2))
    require(xi + kappa < 1 and 3*kappa/2 == Fraction(9, 25))
    print("Unit sign test modulo 9:", counts, "common exception exponent:", xi+kappa)


if __name__ == "__main__":
    ordinary()
    jump_two()
    signs()
