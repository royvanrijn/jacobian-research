"""Exact controls for the digit table, the fixed point example and (63)."""


def vp(m, p):
    assert m > 0
    v = 0
    while m % p == 0:
        v += 1
        m //= p
    return v


def coefficients(n, b, p):
    """Stream (valuation, unit mod p), using the exact adjacent ratio."""
    v, unit = 0, 1
    for i in range(n, -1, -1):
        yield i, v, unit
        if not i:
            break
        top = -i*(3*n+b-i)
        bot = n-i+1
        a, c = vp(abs(top), p), vp(bot, p)
        v += a-c
        unit = unit*(top//p**a)*pow(bot//p**c, -1, p) % p


def check_table(n, b, p):
    A, t = divmod(n, p)
    B = (2*t+b+p-1)//p
    c, h0 = divmod(3*t+b-1, p)
    r = h0+1
    carry = c+1-B
    assert carry == int(r <= t)
    upper = {i: v for i, v, _ in coefficients(A, B, p)}
    for i, v, _ in coefficients(n, b, p):
        I, h = divmod(i, p)
        value = A+carry-I
        if h < r:
            value += upper[I]
            if carry:
                value += vp(3*A+B-I, p)
            if h > t:
                value += 1+vp(A-I, p)
        elif h <= t:
            value += upper[I]-1
        elif carry:
            value += upper[I]+vp(A-I, p)
        else:
            value += upper[I+1]+vp(I+1, p)
        assert v == value, (p, n, b, i)


def fixed_point(p, m):
    t = (p+1)//3
    k = t*sum(p**(2*i) for i in range(m+1))
    # pi^(p-1)=-p. Remove the common minimum power of pi.
    best, terms = None, {}
    for i, v, unit in coefficients(k, 0, p):
        weight = (p-1)*v+i
        if best is None or weight < best:
            best, terms = weight, {}
        if weight == best:
            terms[i] = (-unit if v % 2 else unit) % p
    mono = 1+2*sum(p**(2*i) for i in range(1, m+1))
    expected = {mono: terms[mono]}
    for i in range(1, m+1):
        shift = (1-p)*p**(2*i-1)
        expected.update({j+shift: 2*c % p for j, c in expected.items()})
    assert terms == expected and len(terms) == 2**m


def short_list(k, p):
    # Test the truncated range where (63) uses only monotonicity.
    M = (3*k-1) % (p*p)
    choices = {0, M % p, M, (M+p-1)//p*p}
    vals = [(i, v) for i, v, _ in coefficients(k-1, 2, p) if 4*i < p*p]
    for num, den in ((1, p-1), (2, p-1), (1, 2), (1, 1)):
        best = min(v*den+num*i for i, v in vals)
        assert all(i in choices for i, v in vals if v*den+num*i == best)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = offsets = 0
    for p in (5, 7, 11, 13, 17):
        for n in range(1, 2*p*p+1):
            for b in range(3):
                check_table(n, b, p)
                rows += 1
            if n % p:
                short_list(n, p)
                offsets += 1
    for p, m in ((11, 1), (11, 2), (17, 2), (173, 1)):
        fixed_point(p, m)
    print(f"{rows} rows, {offsets} offset polynomials and 4 fixed point products passed")
