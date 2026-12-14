"""Exact compatibility test for six plane Jacobian systems. Python 3.12, python-flint 0.9.0."""

from math import comb

from flint import fmpq_poly as Poly


ZERO, ONE, U = Poly(0), Poly(1), Poly([0, 1])


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def eliminate(target, k):
    """Solve J(G_k, x^2 z - z^3) in descending x degree. Keep every leftover row."""
    g = [ZERO] * (k + 1)
    errors = []
    for i in range(k, -2, -1):
        a = target[i + 1]
        if i + 2 <= k:
            a = a + 3 * (i + 2) * g[i + 2]
        if i == -1 or 3 * i == 2 * k:
            errors.append(a)
        else:
            g[i] = a / (3 * i - 2 * k)
    return g, errors


def power(n):
    """Coefficients of (x - u*z)^n in ascending x degree."""
    return [comb(n, i) * (-U) ** (n - i) for i in range(n + 1)]


def subtract_jacobian(target, g, t):
    """Subtract J(g,t) for homogeneous inputs, by differentiating each pair of monomials."""
    h, k = len(g) - 1, len(t) - 1
    for i, a in enumerate(g):
        for j, b in enumerate(t):
            factor = i * (k - j) - j * (h - i)
            if factor and b:
                target[i + j - 1] = target[i + j - 1] - factor * a * b


def check(e):
    require(e >= 2 and e % 3 == 2, "wrong parameter class")
    d, n = 4 * e, 3 * e + 1
    top, (f,) = eliminate(power(n) + [ZERO] * e, d)
    require(f.degree() == n, "unexpected compatibility degree")
    f = f / f.leading_coefficient()
    has_zero = f[0] == 0
    require(has_zero == (e % 2 == 0), "unexpected root at zero")

    def branch(modulus, at_zero):
        def mod(a):
            return a % modulus

        def inverse(a):
            gcd, b, _ = mod(a).xgcd(modulus)
            require(gcd == ONE and mod(a * b) == ONE, "nonunit")
            return mod(b)

        forms = [list(map(mod, top))]

        def layer(w, c=ZERO, lam=ZERO, v=ZERO, m=ZERO, b=ZERO, h=ZERO, verify=False):
            # Weight w corresponds to total degree d+1-w on the right.
            k = d - w
            target = [ZERO] * (k + 2)
            # h is the coefficient of beta^(e-1). Terms from beta^(e-2)
            # and below start at weight 8. The constant has weight d+1.
            for j in range(2):
                for r in range(3):
                    for s in range(2):
                        if 4 * j + 2 * r + 3 * s != w or r + s > e - j:
                            continue
                        factor = comb(e - j, r) * comb(e - j - r, s)
                        a = mod(factor * h**j * (-m)**r * (-b)**s)
                        for i, coeff in enumerate(power(n - 3 * j - r - 2 * s)):
                            target[i] = target[i] + coeff * a
            if w >= 1:
                subtract_jacobian(target, forms[w - 1], [-2 * lam, 2 * c, ZERO])
            if w >= 2:
                subtract_jacobian(target, forms[w - 2], [v, -m])
            if verify:
                subtract_jacobian(target, forms[w], [-ONE, ZERO, ONE, ZERO])
                require(all(mod(a) == ZERO for a in target), "failed coefficient substitution")
                return
            g, errors = eliminate(list(map(mod, target)), k)
            return list(map(mod, g)), list(map(mod, errors))

        layer(0, verify=True)
        a, = layer(1, c=ONE)[1]
        b, = layer(1, lam=ONE)[1]
        if at_zero:
            require(a != ZERO and b == ZERO, "expected c=0 at u=0")
            c, lam = ZERO, ONE
        else:
            # First choose c=1. For c=0 this same unit forces lam=0.
            c, lam = ONE, mod(-a * inverse(b))
        forms.append(layer(1, c, lam)[0])
        layer(1, c, lam, verify=True)

        x, y = layer(2, c, lam)[1]
        a, b = layer(2, c, lam, v=ONE)[1]
        r, s = layer(2, c, lam, m=ONE)[1]
        a, b, r, s = a - x, b - y, r - x, s - y
        inv = inverse(a * s - b * r)
        v, m = mod((r * y - s * x) * inv), mod((b * x - a * y) * inv)
        args = [c, lam, v, m]
        forms.append(layer(2, *args)[0])
        layer(2, *args, verify=True)
        if at_zero:
            require(m == ZERO, "parity argument requires m=0")
            return

        for w in (3, 4):
            const, = layer(w, *args)[1]
            shifted, = layer(w, *args, ONE)[1]
            args.append(mod(-const * inverse(shifted - const)))
            forms.append(layer(w, *args)[0])
            layer(w, *args, verify=True)
        first, second = layer(5, *args)[1]
        # Either unit alone rules out simultaneous vanishing.
        inverse(first)
        inverse(second)

    if has_zero:
        branch(U, True)
        f = f // U
    require(f[0] != 0, "remaining quotient still has a zero root")
    branch(f, False)
    print(f"PASS e={e}, N={9*e}, zero branch={has_zero}, remaining degree={f.degree()}, both residuals units")


if __name__ == "__main__":
    for index in (2, 5, 8, 11, 14, 17):
        check(index)
