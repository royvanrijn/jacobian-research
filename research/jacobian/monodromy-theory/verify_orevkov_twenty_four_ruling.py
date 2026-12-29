#!/usr/bin/env python3
"""Exact calculations for the ruling of the marked profile at twenty-four sheets.

SymPy 1.14.0 and Singular.  The written argument is in
OREVKOV_TWENTY_FOUR_RULING.md.  This file checks the integer bookkeeping of
the boundary and of the contraction to a Hirzebruch chart, derives the
conditions at infinity, identifies their solution set with an explicit
family, and checks that none of the three possible fibres at zero is
compatible with it.  The last step is done twice: by direct substitution
in the family and by three ideal computations that do not use the family.
The whole run takes a few seconds.
"""

import sys
from pathlib import Path

from sympy import Matrix, Poly, Rational, diff, expand, symbols, sympify

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import verify_orevkov_boundary_data as data  # noqa: E402
import verify_orevkov_twenty_one_rulings as rulings  # noqa: E402
from singular_runner import run_singular  # noqa: E402

require, subdivision, squares = rulings.require, rulings.subdivision, rulings.squares
x, y, Y = rulings.x, rulings.y, rulings.Y

LABEL = data.Data(24, 2, 1, 1, 2, 12, 1, 8, 4, 11, 7, 100, 1, 3, 1, 4, 8, 1, 1, 2,
                  2, 11, 7, 25, 1, 208)
MU, NU, WEIGHT = 7, 16, 2


# ---------------------------------------------------------------- the surface

def surface():
    v = LABEL
    require(data.relations(v) and not any(data.obstructions(v)), "label")
    require(v in set(data.enumerate_data(24)), "label occurs in the enumeration")
    require((v.n1, v.kR, v.kD, v.iD, v.iQ, v.m1, v.m2) == (2, 3, 1, 1, 4, 12, 8), "indices")
    require(v.kR*v.dR == v.iD + v.kD*v.dD == v.m1, "partitions on T")

    # First fan in pole orders of (P, Q).  The ray of T is n_1 (d_D, d_R).
    # At the point of index one over p_D the lattice is 2Z x Z, at the point
    # of index d_D it is 22Z x Z.  Divide the first coordinate.
    arm = subdivision((11, 8), (0, -1))
    require(arm == [(7, 5), (3, 2), (2, 1), (1, 0)], "arm of index two")
    arm_sq = squares((11, 8), arm, (0, -1))
    require(arm_sq == [-2, -3, -2, -2], "squares on the arm of index two")
    # The cone (1,8), (0,-1) is regular, but the curve Q = 0 cannot meet a
    # curve on which Q has a pole: the base points of Q are resolved by the
    # rays (1,k) down to pole order zero, as for profile C at twelve sheets.
    require(subdivision((1, 8), (0, -1)) == [], "regular cone")
    long = [(1, k) for k in range(7, -1, -1)]
    chain = [(1, 8)] + long + [(0, -1)]
    require(all(a[0]*b[1] - a[1]*b[0] == -1 for a, b in zip(chain, chain[1:])),
            "arm of index twenty-two")
    long_sq = squares((1, 8), long, (0, -1))
    require(long_sq == [-2]*7 + [-1], "squares on the arm of index twenty-two")
    # Second fan.  The lattice at the marked connector is 4 | j with i + j/4
    # even.  In the basis (1,1), (1,-1) of the reduced lattice T is (1,1)
    # and V is (16,-9).
    half = lambda i, j: ((i + j)//2, (i - j)//2)
    require(v.dQ % v.iQ == 0 and (v.d2 + v.dQ//v.iQ) % 2 == 0, "connector lattice")
    conn = subdivision(half(2, 0), half(v.d2, v.dQ//v.iQ))
    require(conn == [(1, 0), (2, -1), (9, -5)], "connector")
    conn_sq = squares(half(2, 0), conn, half(v.d2, v.dQ//v.iQ))
    require(conn_sq == [-3, -5, -2], "squares on the connector")
    twig = subdivision((v.d2, v.dQ), (0, 1))
    require(twig == [(3, 43), (2, 29), (1, 15)], "outer twig")
    twig_sq = squares((v.d2, v.dQ), twig, (0, 1))
    require(twig_sq == [-3, -2, -2], "squares on the outer twig")

    names = (["T", "a1", "a2", "a3", "O"] + [f"s{k}" for k in range(7, 0, -1)] + ["S"]
             + ["R", "U1", "U2", "V", "E3", "E2", "E1"])
    first = lambda r: r[0] + r[1]                # the coordinate i of the second fan
    poleP = ([22] + [2*r[0] for r in arm] + [22]*8
             + [11*first(r) for r in conn] + [11*v.d2] + [11*r[0] for r in twig])
    poleQ = ([8] + [r[1] for r in arm] + [r[1] for r in long]
             + [4*first(r) for r in conn] + [4*v.d2] + [4*r[0] for r in twig])
    require(poleP[names.index("V")] == 77 and poleQ[names.index("V")] == 28, "degrees on V")
    size = len(names)
    m = Matrix.zeros(size, size)
    for i, s in enumerate([None] + arm_sq + long_sq + conn_sq + [None] + twig_sq):
        if s is not None:
            m[i, i] = s
    chains = [["T", "a1", "a2", "a3", "O"], ["T"] + names[5:13],
              ["T", "R", "U1", "U2", "V", "E3", "E2", "E1"]]
    for chain in chains:
        for p_, q_ in zip(chain, chain[1:]):
            i, j = names.index(p_), names.index(q_)
            m[i, j] = m[j, i] = 1
    crossP, crossQ = [0]*size, [0]*size
    crossP[0] = v.kR                              # three branches of P = 0 cross T
    crossQ[names.index("O")] = crossQ[names.index("S")] = 1
    for idx in (0, names.index("V")):
        rest = sum(m[idx, k]*poleQ[k] for k in range(size) if k != idx)
        sq = Rational(crossQ[idx] - rest, poleQ[idx])
        require(sq.is_integer, "integral square")
        m[idx, idx] = sq
    require(m[0, 0] == -2 and m[names.index("V"), names.index("V")] == -1, "squares of T and V")
    for pole, cross in ((poleP, crossP), (poleQ, crossQ)):
        require(list(-m*Matrix(pole) + Matrix(cross)) == [0]*size, "principal divisors")

    # Total transform of a1 under the contraction of everything except the
    # arm of index two: the orders of s on the contracted curves.
    keep = ["a1", "a2", "a3", "O"]
    gone = [k for k in range(size) if names[k] not in keep]
    sub = m.extract(gone, gone)
    rhs = Matrix([-m[k, names.index("a1")] for k in gone])
    order_s = dict(zip([names[k] for k in gone], sub.solve(rhs)))
    require(order_s["T"] == 2 and order_s["R"] == 1, "orders of s on T and R")
    require(14*order_s["T"] - poleP[0] == 6 and 5*order_s["T"] - poleQ[0] == 2,
            "orders of the numerators of P and Q on T")
    require(5*order_s["R"] - poleQ[names.index("R")] == 1, "the numerator of Q has multiplicity one")

    B = [0]*size
    B[names.index("V")] = 1
    mults, history = [], {}
    while len(names) > 4:
        j = next(k for k in range(len(names)) if names[k] not in keep and m[k, k] == -1)
        history[names[j]] = {names[k] for k in range(len(names)) if k != j and m[k, j]}
        mults.append(B[j])
        B = [B[k] + B[j]*m[k, j] for k in range(len(names))]
        m += m[:, j]*m[j, :]
        m.row_del(j)
        m.col_del(j)
        for seq in (names, B, poleP, poleQ):
            seq.pop(j)
    require(names == keep, "the surface with five boundary curves")
    # T is the exceptional curve of the point where R meets a1.
    require(history["T"] == {"R", "a1"} and history["R"] == {"a1"}, "T after R")
    require([m[i, i] for i in range(4)] == [0, -3, -2, -2] and B == [MU, 0, 0, 0], "fibre and section")
    seq, a, e = [], MU, NU
    while a:
        seq += [a]*(e//a)
        a, e = e % a, a
    require(sorted(k for k in mults if k) == sorted(seq) == [1, 1, 2, 2, 2, 7, 7],
            "multiplicities of the branch")
    coeff = [-(p_ + q_ + 1) for p_, q_ in zip(poleP, poleQ)]
    require(coeff == [-20, -9, -6, -3], "pole orders of the two-form")
    for i in range(4):
        require(B[i] + sum(coeff[k]*m[i, k] for k in range(4)) == -2 - m[i, i], "adjunction")
    KB = 5 - sum(coeff[k]*(-2 - m[k, k]) for k in range(4))
    BB = KB - sum(coeff[k]*B[k] for k in range(4))
    full = m.row_join(Matrix(B)).col_join(Matrix([B + [BB]]).reshape(1, 5))
    require(full.det() in (1, -1), "unimodular boundary")
    require((BB + KB)//2 + 1 == sum(k*(k - 1)//2 for k in seq) == 45, "B is rational")
    # Adachi I, Proposition 6.1(d): d_A = -t_2 - n_2 (d_Q - d_2 (d_R + d_D)).
    d_A = -v.t2 - v.n2*(v.dQ - v.d2*(v.dR + v.dD))
    require((KB, BB) == (-26, 114) and BB - sum(k*k for k in seq) == -d_A == 2,
            "square of the dicritical curve is -d_A")
    require((-coeff[1] - 2, -coeff[0] - (WEIGHT + 2)) == (MU, NU), "class of B")
    require(14 + 5 - 1 - WEIGHT == NU and 6 + 2 - 1 == MU, "degrees of the Jacobian")
    options = [(k, l) for k in range(14 - 2*6 + 1) for l in range(5 - 2*2 + 1)
               if k + l - 1 == NU - WEIGHT*MU and 2*k - 6*l != 0]
    require(options == [(2, 1)], "top coefficients")


# ------------------------------------------------------------- the equations

def system():
    rulings.PROFILES["K"] = dict(n=WEIGHT, P=(14, 6, 2), Q=(5, 2, 1), cusp=(MU, NU))
    spec, n, (degP, degQ), (mult, expo), p, q, tp, tq = rulings.system("K")
    S = symbols
    known = {u: 0 for u in tp[degP] + tq[degQ]}         # monomial leading forms
    for k, us in tp.items():                            # order six on T
        for u in us:
            b = int(str(u).split("_")[1])
            if 2*(k - 2*b) + 3*b > 22:
                known[u] = 0
    for k, us in tq.items():
        for u in us:
            b = int(str(u).split("_")[1])
            require(u in known or 2*(k - 2*b) + 3*b <= 8, "order two on T is automatic for Q")
    known.update({S("p5_2"): 0, S("p10_4"): 0,          # P -> P - c Q - c' Q^2
                  S("p0_0"): 0, S("q0_0"): 0,           # constants
                  S("q4_0"): -1})                       # scaling; the coefficient is not zero
    top = expand(rulings.beta(p, q, n, expo).subs(known))
    require(top == -2*Y**MU, "top piece of the Jacobian")
    eqs = []
    for m in range(expo - 1, 0, -1):
        eqs += rulings.below(n, mult, expo, m, expand(rulings.beta(p, q, n, m).subs(known)))
    eqs = [e for e in eqs if e != 0]
    b0 = expand(rulings.beta(p, q, n, 0).subs(known))
    require(b0 == S("p1_0")*S("q2_1") - S("p2_1")*S("q1_0"), "constant term")
    build = lambda pc: expand(sum(x**k*c.subs(known).subs(Y, y/x**n) for k, c in pc.items()))
    P, Q = build(p), build(q)
    require(Poly(P, x, y).coeff_monomial(x**2*y**6) == 1 and Poly(Q, x, y).coeff_monomial(x*y**2) == 1,
            "leading terms")
    return eqs, b0, P, Q


def tree_one(P, Q):
    """Regularity on the last exceptional curve y = -a/x + beta + x z."""
    beta, z = symbols("beta z")
    line = -symbols("q2_1")/x + beta + x*z
    out = set()
    for F, d in ((P, 6), (Q, 2)):
        G = Poly(expand(F.subs(y, line)*x**d), x, z)
        out |= {c for (i, j), c in G.terms() if i < d}
    return [e for e in out if e != 0]


def tree_two(P, Q):
    """Monomials x^a y^b with b > 3a do not occur, so both linear terms in y
    are absent and the constant term of the Jacobian is zero."""
    for F in (P, Q):
        for (a, b), c in Poly(F, x, y).terms():
            if (a, b) == (0, 1):
                require(c in (symbols("p2_1"), symbols("q2_1")), "linear term in y")
    return [symbols("p2_1"), symbols("q2_1")]


def tree_three(P, Q):
    """Regularity on x = w^2 (c + t w), w = 1/y: the coefficient of 1/w at
    t = 0 in Q is the coefficient of y."""
    w, c, t = symbols("w c t")
    G = expand(Q.subs(x, w**2*(c + t*w)).subs(y, 1/w)*w)
    require(expand(G.subs(w, 0)) == symbols("q2_1"), "pole of Q")
    return [symbols("q2_1")]


def family():
    """The solutions at infinity, with th^5 = -2 and a free parameter t."""
    th, t = symbols("th t")
    R_ = Rational
    P = (x**2*y**6 - R_(3, 2)*th**4*x*y**5
         + y**4*(-4*x**5 - R_(3, 2)*th**3*t*x**4 - R_(5, 4)*th**3)
         + y**3*(4*th**4*x**4 - 3*th**2*t*x**3)
         + y**2*(R_(32, 7)*x**8 + R_(10, 3)*th**3*t*x**7 - R_(6, 5)*th*t**2*x**6
                 + th**3*x**3 - R_(1, 2)*th*t*x**2)
         + y*(-R_(16, 7)*th**4*x**7 + R_(10, 3)*th**2*t*x**6 - R_(6, 5)*t**2*x**5
              - th**2*x**2 + t*x)
         - R_(128, 77)*x**11 - R_(188, 105)*th**3*t*x**10 + R_(172, 135)*th*t**2*x**9
         + R_(3, 20)*th**4*t**3*x**8 + R_(2, 3)*th**3*x**6 - R_(6, 5)*th*t*x**5
         - R_(1, 4)*th**4*t**2*x**4 + th*x)
    Q = x*y**2 - x**4 - R_(1, 2)*th**4*y - R_(1, 3)*th**3*t*x**3
    return th, t, P, Q


def control_family(eqs, b0, P0, Q0):
    """The displayed family solves every condition at infinity, and on the
    last curve of the first tree P keeps a pole of order four.  This check
    is by direct substitution and does not use Singular."""
    th, t, P, Q = family()
    red = lambda e: Poly(expand(e), th).rem(Poly(th**5 + 2, th)).as_expr()
    value = {}
    for F0, F in ((P0, P), (Q0, Q)):
        coeffs = Poly(F, x, y).as_dict()
        for mono, c in Poly(F0, x, y).terms():
            got = coeffs.pop(mono, 0)
            if c.free_symbols:
                require(len(c.free_symbols) == 1 and c.is_Symbol, "one unknown per monomial")
                value[c] = got
            else:
                require(got == c, "normalized coefficient")
        require(not coeffs, "support")
    require(all(red(e.subs(value)) == 0 for e in eqs), "family solves the conditions")
    require(red(b0.subs(value)) == 1, "constant term one")
    jac = red(diff(P, x)*diff(Q, y) - diff(P, y)*diff(Q, x))
    shown = (-2*x**2*y**7 + Rational(7, 2)*th**4*x*y**6 + Rational(7, 2)*th**3*y**5
             - Rational(1, 2)*th**4*t*y + 1)
    require(expand(jac - shown) == 0, "Jacobian of the family")
    # First tree: y = c/x + beta + x z with c = th^4/2 the nonzero root.
    beta, z, c = symbols("beta z c")
    line = c/x + beta + x*z
    lead_q = Poly(expand(Q.subs(y, line)*x), x).coeff_monomial(1)
    require(expand(lead_q - c*(c - th**4/2)) == 0, "pole of Q on the first tree")
    lead_p = Poly(expand(P.subs(y, line).subs(c, th**4/2)*x**4), x).coeff_monomial(1)
    require(red(lead_p) == red(-th**19/64) and red(th**19) == -8*th**4, "pole of P on the first tree")
    # Second and third trees need the coefficient of y in Q to vanish.
    require(Poly(Q, x, y).coeff_monomial(y) == -th**4/2, "linear term of Q")
    return value


def solution_set(eqs, b0, value):
    """Singular: the ideal of the conditions with constant term one contains
    th^5 + 2 and unknown - (its value in the family) for every unknown,
    with th the coefficient of x and t the coefficient of x y in P.  With
    control_family this identifies the solution set with the family, for
    every complex t."""
    th, t = symbols("th t")
    u, v = symbols("p1_0"), symbols("p3_1")
    polys = eqs + [b0 - 1]
    names = sorted(set().union(*[e.free_symbols for e in polys]), key=str)
    require(len(names) == 51 and set(names) == set(value) and len(polys) == 52, "sizes")
    require(value[u] == th and value[v] == t, "parameters")
    text = lambda e: str(Poly(e, *names).clear_denoms()[1].as_expr()).replace("**", "^")
    tests = [u**5 + 2] + [w - sympify(value[w]).subs({th: u, t: v}) for w in names]
    source = (f"ring r=0,({','.join(map(str, names))}),dp;\n"
              "ideal I=" + ",\n".join(text(e) for e in polys) + ";\nideal G=std(I);\n"
              "ideal M=" + ",\n".join(text(e) for e in tests) + ";\n"
              'if (size(reduce(M,G))==0) { print("FAMILY_ONLY"); }\n'
              'if (reduce(p1_0^5+3,G)!=0) { print("CONTROL_OK"); }\n')
    run_singular(source, timeout=900, required_markers=("FAMILY_ONLY", "CONTROL_OK"))


def singular(eqs, b0, extra, marker, expect_unit):
    polys = eqs + [b0 - 1] + extra
    names = sorted(set().union(*[e.free_symbols for e in polys]), key=str)
    text = lambda e: str(Poly(e, *names).clear_denoms()[1].as_expr()).replace("**", "^")
    source = (f"ring r=0,({','.join(map(str, names))}),dp;\n"
              "ideal I=" + ",\n".join(text(e) for e in polys) + ";\n"
              "ideal G=std(I);\n"
              + ("if (reduce(poly(1),G)==0)" if expect_unit else "if (reduce(poly(1),G)!=0)")
              + f' {{ print("{marker}"); }}\n')
    run_singular(source, timeout=900, required_markers=(marker,))


def frontier():
    """The labels from 24 through 27 sheets left by the chain, coprimality,
    simple pole and differential tests of the boundary data checker."""
    from math import gcd
    rows = [v for v in data.enumerate_data(27) if not any(data.obstructions(v))]
    base = {v for v in rows if v.n > v.dH and gcd(v.dH, v.n) == 1}

    def simple_pole(v):
        return (v.t1 == v.kD == 1 and v.L >= 2 and v.t2 >= 2
                and v.dD > v.dR and v.tD > v.n + v.dH)

    def differential(v):
        if v.m != 1 or {v.dR, v.dD} != {2, 3} or v.d2 <= 1 or v.p2 >= 2*v.d2:
            return False
        return v.N - 1 - v.n + int(v.dH > 1) > (v.n - 1)*(v.d2 - 1)

    left = {v for v in base if v.N >= 24 and not simple_pole(v) and not differential(v)}
    first = data.Data(25, 3, 1, 2, 1, 25, 1, 17, 5, 2, 8, 51, 1, 5, 12, 17, 8, 1, 2, 3,
                      1, 2, 8, 3, 1, 29)
    second = data.Data(25, 3, 1, 2, 1, 25, 1, 7, 5, 12, 3, 49, 1, 5, 2, 7, 18, 1, 2, 3,
                       1, 12, 3, 7, 1, 131)
    family = data.Data(27, 2, 1, 1, 1, 27, 1, 5, 9, 13, 4, 85, 1, 3, 2, 5, 22, 1, 1, 2,
                       1, 13, 4, 17, 1, 383)
    require(left == {LABEL, first, second, family}, "labels from 24 through 27")
    degrees = lambda v: tuple(v.m*v.d2*(v.n + 2*v.dH)*d for d in (v.dD, v.dR))
    partial = lambda v: tuple(v.m*v.dH*v.d2*d for d in (v.dD, v.dR))
    require([degrees(v) for v in (LABEL, first, second)] == [(308, 112), (112, 280), (252, 105)]
            and [partial(v) for v in (LABEL, first, second)] == [(77, 28), (32, 80), (72, 30)],
            "degrees")
    minimum = lambda r: (r.t1 in (1, 2) and r.dH + r.n < r.tD and r.L >= 2
                         and r.t1*min(r.kR, r.kD) < min(r.t2, r.L))
    require(not any(minimum(v) for v in left), "all four pass the minimum")


def main():
    surface()
    frontier()
    eqs, b0, P, Q = system()
    # The remaining torus acts on (q4_0, b0) by independent characters:
    # x -> l x, y -> k y gives l^3 k^-2 and l^-2 k^-7.
    require(Matrix([[3, -2], [-2, -7]]).det() != 0, "two normalizations")
    value = control_family(eqs, b0, P, Q)
    solution_set(eqs, b0, value)
    # Second route, without the family.
    singular(eqs, b0, [], "PROPER_INFINITY", False)
    singular(eqs, b0, tree_one(P, Q), "UNIT_TREE_ONE", True)
    require(expand(b0.subs({s: 0 for s in tree_two(P, Q)})) == 0, "second tree")
    singular(eqs, b0, tree_three(P, Q), "UNIT_TREE_THREE", True)
    print(f"{len(eqs)} equations in {len(value)} unknowns at infinity: "
          "the solutions with constant term one are the displayed family")
    print("each of the three fibre types at zero is impossible")
    print("Orevkov twenty-four ruling: PASS")


if __name__ == "__main__":
    main()
