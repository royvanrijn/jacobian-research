"""Exact integer twists for the bounded cores of MULTIVARIATE_TWO_GAMMA_VELOCITY.md."""
from math import comb, isqrt, lcm, prod

from flint import nmod_poly


def large_orders():
    # Bridge the exact lcm estimate to the elementary bound at q=84.
    for q in range(64, 84):
        M = lcm(*range(1, q + 1))
        k = (q - 40) // 2 + 1
        if not (q**(2 * k) > 4**(2 * k) * 3200 * M and
                q**(q - 39) > 4**(q - 39) * 882 * M):
            raise ArithmeticError(q)
    if 21**44 <= 3200 * 84 * 4**84:
        raise ArithmeticError("cutoff")


def small_orders():
    M = lcm(*range(1, 64))
    limit = isqrt(M)

    def visit(r, n):
        if r == 1:
            if n >= 2 and M % (n + 1) == 0:
                yield n
            return
        p = next(i for i in range(2, 64) if r % i == 0)
        power = 1
        while r % p == 0:
            power *= p
            r //= p
        f = 1
        while f <= power and n * f <= limit:
            yield from visit(r, n * f)
            f *= p

    return sorted(visit(M, 1))


def val(n, p):
    s = 0
    while n % p == 0:
        n //= p
        s += 1
    return s


def powers(n):
    r = n * (n + 1)
    out = []
    for p in range(2, 64):
        s = val(r, p)
        if s:
            r //= p**s
            out.append((p, s))
    if r != 1:
        raise ArithmeticError
    return sorted(out, key=lambda a: a[0]**a[1], reverse=True)


def log_floor(x, p):
    e = 0
    while x >= p:
        x //= p
        e += 1
    return e


def test(rows, m, p, k):
    # cost = v_p(d_0/d_j) - k*j. Stop when the binomial bound
    # guarantees strictly negative cost at every subsequent j.
    stop = m
    if k * (p - 1) > 2:
        upper = sum(log_floor(b * m, p) for b, d in rows)
        stop = min(stop, upper * (p - 1) // (k * (p - 1) - 2))
    cost = 0
    for j in range(1, stop + 1):
        for b, d in rows:
            for t in range(d):
                cost += val(b * m - d * (j - 1) - t, p)
        cost += val(j, p) - val(m - j + 1, p) - k
        if j == 1:
            threshold = max(0, cost)
        elif cost >= threshold:
            return False
    return True


def modular_check(n, rows, t):
    prime = 1009
    if n > 35 or n < 2:
        raise ArithmeticError("unexpected modular case")

    def monic_reversal(m, scale):
        # Evaluate Y_m(scale*w). Both leading coefficients remain units.
        coeffs = []
        for j in range(m + 1):
            c = comb(m, j) * pow(scale, j, prime)
            for b, d in rows:
                c *= prod(range((b - d) * m + 1, b * m - d * j + 1))
            coeffs.append(c % prime)
        return nmod_poly(coeffs, prime)

    y = monic_reversal(n, 1)
    z = monic_reversal(n + 1, pow(n * pow(n + 1, -1, prime), t, prime))
    if y.degree() != n or z.degree() != n + 1 or y.gcd(z).degree() != 0:
        raise ArithmeticError((n, rows, t))


def main():
    large_orders()
    orders = small_orders()
    cores = [((b, d),) for d in (1, 2) for b in range(d + 1, 41)]
    cores += [((b, 1), (c, 1)) for b in range(2, 22) for c in range(b, 43 - b)]
    checks = 0
    for n in orders:
        qs = powers(n)
        for rows in cores:
            for sign in (-1, 1):
                u = 1
                # For positive t, the forced order is the one coprime to p.
                # A successful valuation bound handles all larger magnitudes.
                while not any(test(rows, n + int((n % p == 0) == (sign == 1)), p, s * u)
                              for p, s in qs):
                    modular_check(n, rows, sign * u)
                    checks += 1
                    u += 1
    print(f"{len(orders)} starts through {max(orders)}, {len(cores)} cores, "
          f"{checks} modular gcds")


if __name__ == "__main__":
    main()
