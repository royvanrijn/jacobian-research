"""Finite controls for (44), (47), (49), (50). Run under Python 3.12 without -O."""

from math import comb, factorial, prod


def coefficients(p):
    """Return v_p and the unit part mod p^2, directly from five factorials."""
    orders = [0]
    units = [1]
    for n in range(1, p**3):
        value = orders[-1]
        while n % p == 0:
            value += 1
            n //= p
        orders.append(value)
        units.append(units[-1] * n % (p*p))

    def coefficient(n, e):
        top = 3*n - 1 - e
        denom = e, n-e, 2*n-1
        power = orders[n] + orders[top] - sum(orders[i] for i in denom)
        unit = units[n] * units[top] * pow(prod(units[i] for i in denom), -1, p*p)
        return power, unit % (p*p)

    return coefficient


def digits(p, k, coefficient):
    """Check all short coefficients and both polynomials up to scalar."""
    A, t = divmod(k, p)
    c, r = divmod(3*t, p)
    b = (2*t+p-1)//p
    carry = int(r < t)
    F, B = [], []
    for i in range(k+1):
        block, digit = divmod(i, p)
        power, unit = coefficient(k, i)
        extra = carry + (digit > t) - (digit >= r) if t else int(digit > 0)
        assert power == A - block + extra
        f = unit * (-1)**(k-i) * p**power
        scale = 1 if t else p
        assert (f*i) % scale == 0
        F.append(f)
        B.append((f*i//scale) * pow(k//scale, -1, p*p))
        high, leading = coefficient(k*p, i*p)
        assert high == k-i+power
        assert (leading - unit * pow(factorial(p-1), k-i, p*p)) % (p*p) == 0

    # V=-T^p/p. Recover a whole column before any ratio comparisons.
    G, H = [], []
    for i in range(A+1):
        g = F[p*i] - (B[p*i]*pow(3, -1, p) if t else 0)
        h = B[p*i+r] if p*i+r <= k else 0
        assert g % p**(A+carry-i) == h % p**(A-i) == 0
        G.append((-1)**i * g // p**(A+carry-i) % p)
        H.append((-1)**i * h // p**(A-i) % p)
    J = [(-1)**(A-i)*comb(A, i)*prod(range(2*A+b, 3*A+b-i)) % p for i in range(A+1)]
    if not t:
        expected = J, [v*i*pow(A, -1, p) % p for i, v in enumerate(J)]
    elif carry:
        expected = [(3*A+c-i)*v % p for i, v in enumerate(J)], J
    else:
        expected = J, [(i+1)*J[i+1] % p for i in range(A)] + [0]
    for actual, target in zip((G, H), expected):
        if not any(target):
            assert not any(actual)
            continue
        pivot = next(i for i, v in enumerate(target) if v)
        assert actual[pivot]
        assert all((v*target[pivot] - actual[pivot]*u) % p == 0
                   for v, u in zip(actual, target))
    return F, B


def block(p, shift, h, f, b):
    """Predicted coefficient of w^h in a block, using the two row solutions."""
    if shift == 0:
        return f if h == 0 else 0
    if shift > 0:
        if h <= shift:
            c = (3*f-b) * pow(2, -1, p)
            return c * comb(shift, h) * prod(range(2*shift, 3*shift-h))
        if h < 3*shift:
            return 0
        value = (b-f)*pow((1, 12, 720)[shift], -1, p)
    else:
        if h <= shift:
            return b*comb(-2*shift, shift-h)*prod(range(-shift, -h))
        if h < 0:
            return 0
        value = (f-b)*(-1)**(-shift)*factorial(-2*shift)*pow(factorial(-3*shift), -1, p)
    for q in range(max(0, 3*shift), h):
        value = value*(q-shift)*pow((q+1)*(q+1-3*shift), -1, p) % p
    return value


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    pairs = terms = 0
    for p in (13, 17, 19, 23, 29, 31, 37, 41, 43):
        coefficient = coefficients(p)
        for k in range(1, (p*p-1)//3+1):
            F, B = digits(p, k, coefficient)
            pairs += 1
            if p > 23:
                continue
            for shift in range(-2, 3):
                n = k*p + shift
                start = min(3*shift, 0)
                for e in range(1, n+1):
                    power, unit = coefficient(n, e)
                    floors = sum((3*n-1-e)//q - (2*n-1)//q + (e%q > n%q)
                                 for q in (p, p*p))
                    assert power == floors
                    i, offset = divmod(e-start, p)
                    predicted = block(p, shift, offset+start, F[i], B[i])
                    assert power >= k-i
                    actual = unit if power == k-i else 0
                    assert (actual-predicted) % p == 0, (p, k, shift, e)
                    terms += 1
    assert (pairs, terms) == (2680, 2980440)
    print(f"{pairs} digit pairs, {terms} nonconstant row coefficients passed")


if __name__ == "__main__":
    main()
