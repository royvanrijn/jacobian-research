"""Exact inequalities and supplementary checks for MULTIVARIATE_RECIPROCAL_DIFFERENCES.md."""

from fractions import Fraction as Q
from math import comb, factorial, prod

from sympy import Poly, cancel, symbols


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def bound(h, i):
    return sum(
        (k + 1) * Q(53, 50)**k
        * prod(Q(i - j, h + i - 1 - j) for j in range(k))
        for k in range(i + 1)
    )


def rectangle():
    count = 0
    for i in range(2, 8):
        for h in range(9, 128):
            if 14*h*(i+1)*(i+2) >= (h+i)*(15*(h+i)+28):
                continue
            rhs = bound(h, i) + Q(2*(h+i), h*(i+1))*bound(h, i+1)
            require(rhs < Q(999, 500)/(1-Q(13, 7*max(h, 10)))**2, ("index bound", i, h))
            count += 1
    return count


def first_column(split):
    h, e, x, y = symbols("h e x y")

    def t(k):
        d = prod((h-j*e)/((1-e)*h-j*e) for j in slots[:2*k])
        return cancel((d-1)/(k*e)-1)

    slots = (0, 0, 2, 2) if split else (0, 1, 2, 3)
    a = prod((h-j*e)/(h-(j+2)*e) for j in slots[:2])
    checks = 0
    for low in ((False,) if split else (True, False)):
        r = 2/(1-e-2*(1-2*e)/(10 if low else h))**2
        for f in (r-t(1), r*t(1)-(1+e)*(a*t(2)-t(1))/e):
            expr = cancel(f).subs(h, 9 if low else 10+x)
            for raw in expr.as_numer_denom():
                p = Poly(raw, e)
                q = Poly(sum(p.nth(j)*(15+y)**(p.degree()-j)
                             for j in range(p.degree()+1)), x, y)
                require(q.coeff_monomial(1) > 0 and min(q.coeffs()) >= 0,
                        ("first column", low, q))
                checks += len(q.coeffs())
    return checks


def sample(h, n, split):
    """Compare (4) and the difference signs with the integer factorial formula."""
    m = n+1

    def dec(j, k):
        if split:
            return factorial(j*(h//2)-k)**2
        return factorial(j*h-2*k)

    def moment(j):
        return [comb(j, k)*factorial(j-k)*factorial(j+k)*dec(j, k)
                for k in range(j+1)]

    v, u = moment(n), moment(m)
    z = symbols("z")
    p, q = (Poly.from_list(a[::-1], z) for a in (v, u))
    require(p.gcd(q).degree() == 0, "factorial gcd")
    a, b = ([Q(c, row[0]) for c in row] for row in (v, u))
    if split:
        a, b = ([c/4**j for j, c in enumerate(row)] for row in (a, b))
    r = min(y/x for x, y in zip(a, a[1:]))
    g = Q(1, m*h*(m*h-int(not split)))
    e = Q(1, m)
    require(r >= g*2/(1-e-2*(1-2*e)/max(h, 10))**2, "radius")
    ratios = [Q(1)]
    for k in range(1, n+1):
        d = prod(Q(m*h-j, m*h-j-2*k) for j in (2*(l//2) if split else l for l in range(h)))
        den = m*h-2*k+2
        kernel = (m*(d-1)/k-1)/(den*(den-int(not split)))
        require(a[k]-b[k] == b[k-1]*kernel, "kernel")
        ratios.append(a[k]-sum(ratios[j]*b[k-j] for j in range(k)))
    require(min(ratios) > 0, "positivity")
    slopes = [y/x for x, y in zip(ratios, ratios[1:])]
    require(slopes[0] < r, "initial comparison")
    for x, y in zip(slopes, slopes[1:]):
        require(x <= r or y >= x, ("ordered signs", h, n))


if __name__ == "__main__":
    print(f"{rectangle()} strict bounds outside (12)")
    print(f"{first_column(False)+first_column(True)} nonzero polynomial coefficients checked")
    cases = 0
    for height in (9, 10, 12, 17, 50, 128):
        for order in (14, 21, 32):
            sample(height, order, False)
            cases += 1
            if height % 2 == 0:
                sample(height, order, True)
                cases += 1
    print(f"{cases} supplementary factorial and reciprocal series checks")
