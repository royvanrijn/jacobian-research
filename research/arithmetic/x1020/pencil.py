"""Check the original X1020 pencil and its four-function quartic model in Sage."""

import json
import sys

from sage.all import (
    GF,
    QQ,
    ZZ,
    PolynomialRing,
    PowerSeriesRing,
    binomial,
    block_diagonal_matrix,
    gcd,
    identity_matrix,
    lcm,
    matrix,
)

from surface import DATA, HERE

sys.path.insert(1, str(HERE.parent / "x948-x1020"))
from models import la, mu
from models import polynomials as source_polynomials

PENCIL = json.loads((HERE / "pencil.json").read_text())
# Fibres in local computation order. The offsets refer to the archived divisor basis.
CHAINS = [
    (QQ(0), 9, [9, 16, 22, 25, 27, 26, 22, 17, 9]),
    (QQ(1), 4, [6, 11]),
    (la, 2, [7, 10]),
    (mu, 6, [5, 9, 10]),
]


def source():
    f, g, [(a, c)] = source_polynomials("x1020")
    return f, g, a, c


def marking():
    """Recover the intersection matrix from the fibre configurations and P."""
    e = identity_matrix(ZZ, 19)
    NS = matrix(ZZ, 19)
    NS[0, 1] = NS[1, 0] = 1
    NS[18, 18] = -6
    NS[18, 4] = NS[4, 18] = NS[18, 13] = NS[13, 18] = -1
    F = e[0]
    O = e[1] - F
    P = O + 3 * F - e[18]
    D = 40 * F + 19 * O + P
    curves = []
    for _, start, weights in CHAINS:
        identity = F
        for j, c in enumerate(weights, start):
            NS[j, j] = -2
            if j > start:
                NS[j, j - 1] = NS[j - 1, j] = 1
            D -= c * e[j]
            identity -= e[j]
            curves.append(e[j])
        curves.append(identity)
    Z = e[6]
    H = D + O
    assert (D * NS * D, D * NS * F, D * NS * O, D * NS * Z, H * NS * H) == (0, 20, 3, 1, 4)
    assert all(D * NS * C > 0 and C * NS * C == -2 for C in curves)
    T = matrix(ZZ, PENCIL["transport"])
    assert T[0] == D and T[1] == D + Z and abs(T.det()) == 1
    assert T * NS * T.transpose() == block_diagonal_matrix(NS[:2, :2], -matrix(ZZ, DATA["gram"]))
    assert all((Z + 2 * D + v) * NS * (Z + 2 * D + v) == -2 for v in T.rows()[2:])
    return NS, D, H, T


def numerators():
    f, g, a, c = source()
    R = f.parent()
    X = PolynomialRing(R, "x")
    x = X.gen()
    pairs = []
    for i, entries in enumerate(PENCIL["forms"]):
        pair = [X.zero(), X.zero()]
        for (j, h, e), coef in entries:
            assert e in (0, 1) and min(j, h) >= 0 and j + 4 * h + 6 * e <= 46
            assert 2 * h + 3 * e <= (21 if i < 2 else 22)
            pair[e] += QQ(coef) * x**h * R.gen() ** j
        A, B = pair
        assert A(a) == c * B(a)
        pairs.append(pair)
    # A full rank minor in one specialization proves Q-linear independence.
    K = GF(1013)
    V = PolynomialRing(K, "x")

    def at(p):
        return V([K(h(2)) for h in p.list()])

    values = [(at(A), at(B)) for A, B in pairs]
    rows = [[p[i] for p in (A, B) for i in range(12)] for A, B in values]
    assert matrix(K, rows).rank() == len(values) == 4
    rhs = V.gen() ** 3 + K(f(2)) * V.gen() + K(g(2))
    norms = [A**2 - rhs * B**2 for A, B in values[:2]]
    assert all(v.degree() == 21 for v in norms)
    assert gcd(norms) == V.gen() - K(a(2))
    assert K(c(2)) and any(A(K(a(2))) + K(c(2)) * B(K(a(2))) for A, B in values[:2])
    return pairs


def check_relation(pairs):
    """Check the quartic after reducing y² on the source, using a single variable for t,x."""
    f, g, _, _ = source()
    # Weight bound 4*46 forces all t exponents below 185, including after y² reduction.
    R = PolynomialRing(QQ, "z")
    z = R.gen()
    x = z**185
    rhs = x**3 + f(z) * x + g(z)

    def encode(p):
        return R(
            {i * 185 + j: c for i, v in enumerate(p.list()) for j, c in enumerate(v.list()) if c}
        )

    def multiply(left, right):
        a, b = left
        c, d = right
        return a * c + rhs * b * d, a * d + b * c

    ns = [tuple(map(encode, pair)) for pair in pairs]

    def evaluate(terms, i):
        if i == 4:
            return R(sum(c for e, c in terms)), R.zero()
        groups = {}
        for e, c in terms:
            groups.setdefault(e[i], []).append((e, c))
        top = max(groups)
        A, B = evaluate(groups[top], i + 1)
        for j in reversed(range(top)):
            A, B = multiply((A, B), ns[i])
            if j in groups:
                C, D = evaluate(groups[j], i + 1)
                A += C
                B += D
        return A, B

    terms = [(e, QQ(c)) for e, c in PENCIL["quartic"]]
    assert all(min(e) >= 0 and len(e) == sum(e) == 4 and 0 < e[0] + e[1] < 4 for e, _ in terms)
    assert evaluate(terms, 0) == (0, 0)
    print("PASS quartic identity over Q in the source coordinate ring", flush=True)


def critical(f, g, a, c, loc, n, d0):
    """Formal split node y² = H + (x-r)²(3r+x-r), with the marked chain orientation."""
    S = PowerSeriesRing(QQ, "s", default_prec=45)
    s = S.gen()

    def root(value, constant):
        assert value[0] == constant**2 and constant
        v = S(constant).add_bigoh(45)
        for _ in range(6):
            v = ((v + value * v.inverse_of_unit()) / 2).add_bigoh(45)
        assert (v * v - value).valuation() >= 45
        return v

    ff, gg, aa, cc = [S(h(loc + s)) for h in (f, g, a, c)]
    r = root(-ff / 3, -3 * g(loc) / (2 * f(loc)))
    d = root(3 * r, d0)
    h = r**3 + ff * r + gg
    assert h.valuation() == n
    if loc in (0, 1):
        diff = aa - r
        W = diff * root(3 * r + diff, d0)
        if loc == 1 and (cc + W).valuation() != 1:
            d, W = -d, -W
        assert (cc + W).valuation() == (5 if loc == 0 else 1)
    else:
        assert aa[0] != r[0]
    return r, d, h, ff, gg, aa


def component(ctx, loc, j, order, dv, pairs):
    """All coefficients through the required order, including the leading restriction."""
    r, d, h, f, g, a = ctx
    N = order + 1
    stride = 2 * N + 1
    cap = 2 * N * N
    R = PolynomialRing(QQ, "q")
    q = R.gen()

    def trunc(v):
        return v.truncate(cap)

    def encode(v, shift=0, index=0):
        return R(
            {
                stride * (i - shift) + index: c
                for i, c in enumerate(v.list())
                if c and 0 <= stride * (i - shift) + index < cap
            }
        )

    U = q ** (stride * j + 1)
    V = encode(h, j, -1)
    y = (U + V) / 2
    W = (U - V) / 2
    inv = encode(d.inverse_of_unit())
    Y = trunc(trunc(trunc(W * inv) * inv) * inv)
    power = R.one()
    shift = R.zero()
    for k in range(1, N):
        power = trunc(power * Y)
        if not power:
            break
        shift += binomial(-QQ(k) / 2, k - 1) / k * power
    x = trunc(encode(r) * (1 + 3 * shift))
    assert not trunc(y * y - x**3 - encode(f) * x - encode(g))

    def order_of(p):
        return min(((int(e) + N) // stride for e in p.dict()), default=N)

    assert order_of(trunc(x - encode(a))) == dv

    def at(p):
        v = R.zero()
        for b in reversed(p.list()):
            v = trunc(v * x + encode(b(loc + b.parent().gen())))
        return v

    out = []
    for A, B in pairs:
        v = trunc(at(A) + y * at(B))
        assert order_of(v) >= order
        out.append({int(e) - order * stride: c for e, c in v.dict().items()})
    start = min(k for row in out for k in row)
    Z = PolynomialRing(QQ, "z")
    return [Z({i - start: c for i, c in row.items()}) for row in out]


def restrictions(pairs, ns, D, H, T):
    """Recover all component maps and the basis change from divisor traces."""
    f, g, a, c = source()
    classes = identity_matrix(ZZ, 19)
    inverse = T.inverse()
    restrictions = []
    rows = []
    for i, (loc, start, weights) in enumerate(CHAINS):
        n = len(weights) + 1
        ctx = critical(f, g, a, c, loc, n, QQ(PENCIL["tangent_roots"][i]))
        for j in list(range(1, n)) + ([0] if n == 4 else []):
            if j:
                curve = classes[start + j - 1]
                dv = min(j, n - j) if loc == 0 else int(loc == 1)
                forms = component(ctx, loc, j, weights[j - 1] + dv, dv, pairs)
            else:
                curve = classes[0] - sum(classes[start : start + n - 1].rows())
                z = PolynomialRing(QQ, "z").gen()
                r0 = ctx[0][0]
                x, y = z * z - 2 * r0, z * (z * z - 3 * r0)
                assert y * y == x**3 + f(loc) * x + g(loc)

                def at(p, loc=loc, x=x):
                    return sum(v(loc) * x**k for k, v in enumerate(p.list()))

                forms = [at(A) + y * at(B) for A, B in pairs]
            common = gcd(forms)
            assert common
            forms = [p // common for p in forms]
            den = lcm([p.denominator() for p in forms])
            content = gcd([ZZ(v * den) for p in forms for v in p.list()])
            forms = [p * (den / content) for p in forms]
            degree = D * ns * curve
            assert max(p.degree() for p in forms) == H * ns * curve
            assert max(p.degree() for p in forms[:2]) - gcd(forms[:2]).degree() == degree
            coords = (curve * inverse)[2:]
            if not coords:
                assert (n, j, degree) == (4, 1, 1) and not forms[2] and not forms[3]
            else:
                restrictions.append((degree, forms))
                rows.append(coords)
    O = classes[1] - classes[0]
    rows.append((O * inverse)[2:])
    transition = matrix(ZZ, rows)
    assert len(restrictions) == 16 and abs(transition.det()) == 1
    print(
        "PASS 16 nodal chart tests, origin, old I4 identity and integral trace transport",
        flush=True,
    )
    return restrictions, transition.inverse().change_ring(ZZ)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    pairs = numerators()
    restrictions(pairs, *marking())
    check_relation(pairs)
