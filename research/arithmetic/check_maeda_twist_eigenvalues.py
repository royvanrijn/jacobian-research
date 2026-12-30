"""The T2 and T7 congruences via the Manin relations, after Giraudin, Lemmas 7 and 8."""

from itertools import product
from math import comb, gcd

from check_maeda_twist_three import I, S, R, U, det, adj, mul, red, hecke, require

MOD = 81
TESTS = [(i, t) for t in range(4) for i in range(4-t)]


def matrix_classes():
    reps, index = [], {}
    for g in sorted({red(g) for g in product(range(3), repeat=4) if det(g) % 3}):
        if g not in index:
            for d, e in ((I, 1), (R, -1), (S, -1), (mul(S, R), 1)):
                h = mul(g, d)
                index[red(h)] = (len(reps), h, e)
            reps.append(g)
    require(len(index) == 24 and len(reps) == 6)
    return index


def binom(n, k):
    return comb(n, k) if n >= 0 else (-1)**k*comb(k-1-n, k)


def prove(r):
    index = matrix_classes()

    def row(terms):
        out = {}
        for g, w in terms:
            ix, h, sign = index[red(g)]
            unit = pow(det(h), -1, MOD)
            p, q, u, v = (t*unit % MOD for t in mul(g, adj(h)))
            if p % 3 == 2:
                p, q, u, v = -p, -q, -u, -v
            require((p-1) % 3 == q % 3 == u % 3 == (v-1) % 3 == 0)
            for i, t in TESTS:
                j = 3*t+r-i
                for a in range(i+1):
                    for b in range(4-a):
                        z = comb(i, a)*binom(j, b)*p**(i-a)*q**a*u**b*pow(v, j-b, MOD)
                        slot = ix, t, i, b-a
                        out[slot] = (out.get(slot, 0) + w*sign*z) % MOD
        return out

    pivots = {}

    def reduce_row(vec, insert=False):
        # Keep only combinations of supplied rows. No completeness is needed.
        while vec:
            j = min(vec)
            v = vec[j]
            if not v:
                del vec[j]
            elif j in pivots and v % pivots[j][j] == 0:
                c = v // pivots[j][j]
                for i, a in pivots[j].items():
                    vec[i] = (vec.get(i, 0) - c*a) % MOD
            elif insert:
                unit = pow(v // gcd(v, MOD), -1, MOD)
                pivots[j] = {i: (a*unit) % MOD for i, a in vec.items() if a}
                return
            else:
                return False
        return True

    for a, b, c, d in product(range(2), repeat=4):
        if a+b+c+d <= 1:
            for h in index:
                g = mul((1+3*a, 3*b, 3*c, 1+3*d), h)
                reduce_row(row((mul(g, u), 1) for u in (I, U, mul(U, U))), insert=True)

    def edges(p):
        terms = hecke(p)
        require(terms[-1] == (I, -1-p))
        return terms[:-1]

    def neg_eis(p):
        return [(I, -1), ((p, 0, 0, p), -p)]

    def square(terms):
        return [(mul(a, b), u*v) for a, u in terms for b, v in terms]

    two = square(edges(2))
    seven = edges(7) + neg_eis(7)
    if r == 2:
        two += [(g, 9*w) for g, w in edges(2)]
        seven += [(g, -18*w) for g, w in edges(2)]
    else:
        two += [(g, -w) for g, w in square(neg_eis(2))]
    require(reduce_row(row(two)), r, "T2")
    require(reduce_row(row(seven)), r, "T7")
    for expr in (two, seven):
        require(not reduce_row(row(expr + [(I, 27)])), r, "negative control")
    print("r", r, "pivots", len(pivots), "T2, T7 passed mod 81")


if __name__ == "__main__":
    for r in range(3):
        prove(r)
