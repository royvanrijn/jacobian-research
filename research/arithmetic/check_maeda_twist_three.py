"""Exact mod-3 period tests. CPython 3.12.3, standard library."""

from functools import cache
from itertools import product
from math import comb, isqrt

from check_maeda_twist_nonvanishing import Q, power_sums, residue, sigma, special


def require(ok, *data):
    if not ok:
        raise ArithmeticError(*data)


def rank(rows, width):
    """Row echelon form over F_3, leftmost pivot first."""
    pivots = {}
    for row in rows:
        require(len(row) == width)
        row = [x % 3 for x in row]
        for j in range(width):
            a = row[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [(j+i, a*x % 3) for i, x in enumerate(row[j:]) if x]
                break
            for i, x in pivots[j]:
                row[i] = (row[i]-a*x) % 3
    return len(pivots)


I, S, U, R = (1, 0, 0, 1), (0, -1, 1, 0), (1, -1, 1, 0), (-1, 0, 0, 1)


def det(g):
    a, b, c, d = g
    return a*d-b*c


def adj(g):
    a, b, c, d = g
    return d, -b, -c, a


def mul(g, h):
    a, b, c, d = g
    e, f, u, v = h
    return a*e+b*u, a*f+b*v, c*e+d*u, c*f+d*v


def edges(a, p):
    """Integral determinant-one edges e(0) -> e(infty), from a/p to infinity."""
    num, den = a, p
    x, y, z, t = 0, 1, 1, 0
    out = []
    while p:
        q, r = divmod(a, p)
        x, y, z, t = z, t, x + q*z, y + q*t
        sign = x*t-y*z
        out.append((x*sign, z, y*sign, t))
        a, p = p, r
    for x, z, y, t in reversed(out):
        require(x*t-y*z == 1 and num*t == den*z, "edge", x, z, y, t)
        num, den = x, y
    require(den == 0)
    return out


def hecke(ell):
    terms = [(1, 0, 0, ell)] + [
        mul((ell, -a, 0, 1), e)
        for a in range(ell) for e in edges(a, ell)
    ]
    require(all(det(g) == ell for g in terms))
    return [(g, 1) for g in terms] + [(I, -1-ell)]


TRIANGLE = [(I, 1), (U, 1), (mul(U, U), 1)]


def red(g):
    # Projective reduction modulo three.
    scale = next(x for x in g if x % 3)
    return tuple((scale*x) % 3 for x in g)


def degree_four():
    pgl = sorted({red(g) for g in product(range(3), repeat=4) if det(g) % 3})
    reps, index = [], {}
    for g in pgl:
        if g not in index:
            # F(gS)=-F(g), F(gR)=F(g), with determinant normalization.
            for d, sign in ((I, 1), (S, -1), (R, 1), (mul(S, R), -1)):
                index[red(mul(g, d))] = len(reps), sign, d
            reps.append(g)
    require(len(index) == len(pgl) == 24 and len(reps) == 6)

    # Constants on each K-coset. The triangle relations already imply
    # both Hecke equations with eigenvalue 1+ell.
    def constants(g, terms):
        row = [0]*6
        for h, w in terms:
            j, sign, _ = index[red(mul(g, h))]
            row[j] += w*sign
        return row

    rows = [constants(g, TRIANGLE) for g in pgl]
    require(rank(rows, 6) == 3)
    rows.extend(constants(g, hecke(ell)) for ell in (2, 7) for g in pgl)
    require(rank(rows, 6) == 3)

    mon = [(i, j, s-i-j) for s in range(5) for i in range(s+1) for j in range(s-i+1)]
    require(len(mon) == 35)
    logs = {pow(4, i, 27): i for i in range(9)}

    @cache
    def basis(x, y, z):
        return [comb(x, i)*comb(y, j)*comb(z, k) % 3 for i, j, k in mon]

    def value(g):
        # g projectively lower(3y) diag(4^x,1) upper(3z) modulo 27.
        a, b, c, _ = g
        u = pow(a, -1, 27)
        require(b % 3 == c % 3 == 0)
        return basis(logs[a*a*pow(det(g), -1, 27) % 27],
                     (c*u % 27)//3, (b*u % 27)//3)

    def relations(g, terms):
        trans = []
        for h, w in terms:
            j, sign, d = index[red(mul(g, h))]
            v = mul(mul(mul(g, h), adj(d)), adj(reps[j]))
            trans.append((35*j, sign*w, v))
        for x, y, z in mon:
            k = (4**x, 3*z*4**x, 3*y*4**x, 1+9*y*z*4**x)
            row = [0]*210
            for offset, w, v in trans:
                for i, b in enumerate(value(mul(k, v))):
                    row[offset+i] += w*b
            yield row

    rows = [r for g in pgl for r in relations(g, TRIANGLE)]
    require(rank(rows, 210) == 125)
    for ell, expected in ((2, 175), (7, 178)):
        rows.extend(r for g in reps for r in relations(g, hecke(ell)))
        require(rank(rows, 210) == expected, ell)
    before = len(rows)
    for s in range(6):
        for i, j, k in mon:
            if i+j+k == 3:
                row = [0]*210
                row[35*s + mon.index((i, j+1, k))] = -1
                row[35*s + mon.index((i, j, k+1))] = 1
                rows.append(row)
    require(rank(rows, 210) == 186)
    after = len(rows)
    # Appending all degree-four coordinate functionals does not raise rank.
    for s in range(6):
        for j, t in enumerate(mon):
            if sum(t) == 4:
                row = [0]*210
                row[35*s+j] = 1
                rows.append(row)
    require(rank(rows, 210) == 186)
    # Dropping the stabilizer rows leaves some degree-four coefficients free.
    require(rank(rows[:before] + rows[after:], 210) > 178)


def transform(q, g):
    a, b, c = q
    x, y, z, t = g
    d = pow(det(g), -1, 27)
    return tuple(d*v % 27 for v in (
        a*x*x+2*b*x*z+c*z*z, a*x*y+b*(x*t+y*z)+c*z*t, a*y*y+2*b*y*t+c*t*t))


def phi(b):
    return ((b-b**5)//3) % 3


def forms():
    qs = [(a, b, (1+b*b)*pow(a, -1, 27) % 27)
          for a in range(1, 27, 3) for b in range(27)]
    index = {q: i for i, q in enumerate(qs)}
    line = [phi(b) for _, b, _ in qs]
    require(len(qs) == 243 and any(line))
    rows = []
    for terms, expected in (([(I, 1), (S, 1)], 113), (TRIANGLE, 194),
                            ([(I, 1), (R, -1)], 223), (hecke(2), 241), (hecke(7), 242)):
        for q in qs:
            row = [0]*243
            for g, w in terms:
                r = transform(q, g)
                sign = 1 if r[0] % 3 == 1 else -1
                row[index[tuple((sign*x) % 27 for x in r)]] += sign*w
            require(sum(x*y for x, y in zip(row, line)) % 3 == 0, q)
            rows.append(row)
        require(rank(rows, 243) == expected, expected)
    require([phi(b) for b in range(9)] == [0, 0, 2, 1, 2, 1, 2, 1, 0])
    for d, a, p, expected in ((5, 1, 1, [2]), (17, 25, 16, [2, 0, 2, 2, 2])):
        for u in range(1, p+1):
            t = isqrt(4+d*u*u)
            if t*t == 4+d*u*u:
                break
        require(u == p and t*t == 4+d*p*p and t-u == 2*a, "Pell", d)
        s = next(x for x in range(1, 27, 3) if (d*x*x+4) % 27 == 0)
        q = s, s*14, s*((1-d)//4)
        values = [phi(transform(q, g)[1]) for g in edges(a, p)]
        require(values == expected and sum(values) % 3 == 2, d, values)


def reference():
    for d, h in ((5, 2), (8, 2), (17, 2), (29, 6), (44, 4), (65, 4), (77, 12)):
        require(-power_sums(-3*d)[1] == 3*d*h, d)
        ell = special(d, 2)
        require(residue(ell, 3) == h % 3, d)
        bound = isqrt(d)
        pairs = [(v, (d-v*v)//4) for v in range(-bound, bound+1) if (d-v*v) % 4 == 0]
        require(sum(sigma(r, 1) for _, r in pairs) == -5*ell, d)
        coeff = sum(240*sigma(r, 3)*(Q(v*v, 2)-Q(r, 4)) for v, r in pairs)
        require(residue(coeff/120, 3) == d*h % 3, d, coeff)
        if d == 5:
            require(coeff == 120)


if __name__ == "__main__":
    degree_four()
    forms()
    reference()
    print("Mod 3 passed. Degree-four rank 186 before and after the top rows.")
    print("Form rank 242 of 243. Cycle sums at 5 and 17 both equal 2 modulo 3.")
