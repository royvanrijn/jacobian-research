#!/usr/bin/env python3
"""Exact calculations for the rulings of the profiles G and H at twenty-one sheets.

SymPy 1.14.0 and Singular.  The geometric reduction is a written argument in
OREVKOV_TWENTY_ONE_RULINGS.md.  This file checks its integer bookkeeping and
proves the polynomial lemma: the conditions at the fibre at infinity force
the constant term of the Jacobian curve to vanish.
"""

import random
import sys
from itertools import combinations
from pathlib import Path

from sympy import (Matrix, Poly, Rational, diff, expand, factor_list, groebner,
                   solve, symbols)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from singular_runner import run_singular  # noqa: E402

Y, th, x, y = symbols("Y th x y")

# n: weight of y.  P, Q: weighted degree, degree in y, exponent of x in the
# top coefficient.  cusp: multiplicity and exponent of the branch at infinity.
# data: (d_R, d_D, d_2, d_Q, k_R, k_D, i_Q, m_2) with n_1 = n_2 = 1.
# hint: an elimination order for Singular.  It does not affect correctness.
PROFILES = {
    "G": dict(n=3, P=(10, 3, 1), Q=(7, 2, 1), cusp=(4, 13), normal=("p", 7, 2),
              data=(7, 10, 4, 65, 3, 2, 5, 5), d_A=-1,
              hint=("q6_1", "q5_1", "q3_0", "q3_1")),
    "H": dict(n=1, P=(4, 3, 1), Q=(7, 5, 2), cusp=(7, 9), normal=("q", 4, 3),
              data=(7, 4, 7, 72, 3, 5, 8, 8), d_A=-2,
              hint=("q6_4", "q5_3", "q5_4", "q4_4")),
}


def require(test, label):
    if not test:
        raise ArithmeticError(label)


# ---------------------------------------------------------------- surfaces

def det2(v, w):
    return v[0]*w[1] - v[1]*w[0]


def subdivision(v, w):
    """Interior rays of the minimal regular subdivision of the cone v, w."""
    if det2(v, w) < 0:
        return [r for r in reversed(subdivision(w, v))]
    rays, u = [], v
    while det2(u, w) > 1:
        d = det2(u, w)
        # the lattice point t with det(u, t) = 1 and 0 <= det(t, w) < d
        a, b = u
        t = next((i, j) for i in range(-400, 401) for j in range(-400, 401)
                 if a*j - b*i == 1 and 0 <= det2((i, j), w) < d)
        rays.append(t)
        u = t
    require(det2(u, w) == 1, "regular end")
    return rays


def squares(v, rays, w):
    out = []
    chain = [v] + rays + [w]
    for a, b, c in zip(chain, chain[1:], chain[2:]):
        s = (a[0] + c[0], a[1] + c[1])
        k = s[0]//b[0] if b[0] else s[1]//b[1]
        require((k*b[0], k*b[1]) == s, "neighbour sum")
        out.append(-k)
    return out


def chain_det(weights):
    prev, cur = 0, 1
    for a in weights:
        prev, cur = cur, a*cur - prev
    return cur


def surface(name):
    d_R, d_D, d_2, d_Q, k_R, k_D, i_Q, m_2 = PROFILES[name]["data"]
    n = PROFILES[name]["n"]
    degP, jP, _ = PROFILES[name]["P"]
    degQ, jQ, _ = PROFILES[name]["Q"]
    mult, expo = PROFILES[name]["cusp"]
    require(k_R*d_R == 1 + k_D*d_D == 21 and i_Q == k_R + k_D, "partitions on T")
    require(m_2 == 1 + d_2 and i_Q == m_2, "partitions on V")
    require(2*21 - 2 == k_R*(d_R - 1) + k_D*(d_D - 1) + (i_Q - 1), "Hurwitz on T")
    require(2*m_2 - 2 == (m_2 - 1) + (d_2 - 1) + 1, "Hurwitz on V")

    # First fan in pole orders of (P, Q): w is the lift of L_1, c and b are
    # the closures of the affine lines P = 0 and Q = 0.
    w, c, b = (d_D, d_R), (-1, 0), (0, -1)
    require(abs(det2(c, w)) == d_R and abs(det2(w, b)) == d_D, "twig determinants")
    arm = subdivision(w, b)                      # the point of index one over p_D
    arm_squares = squares(w, arm, b)
    require(chain_det([-s for s in arm_squares]) == d_D, "determinant of the arm")
    # Second fan: (1,0) is L_1, W is L_2, the lattice at the marked point is
    # i_Q | j.  Reduced coordinates (i, j / i_Q).
    require(d_Q % i_Q == 0, "connector lattice")
    Wred = (d_2, d_Q//i_Q)
    conn = subdivision((1, 0), Wred)
    conn_squares = squares((1, 0), conn, Wred)
    require(chain_det([-s for s in conn_squares]) == d_Q//i_Q, "determinant of the connector")
    W = (d_2, d_Q)
    twig = subdivision(W, (0, 1))                # the point of index one over q_2
    twig_squares = squares(W, twig, (0, 1))
    require(chain_det([-s for s in twig_squares]) == d_2, "determinant of the outer twig")

    # Boundary without the removable curves.  Order: T, arm, connector, V, twig.
    names = (["T"] + [f"A{i+1}" for i in range(len(arm))]
             + [f"C{i+1}" for i in range(len(conn))] + ["V"]
             + [f"U{len(twig)-i}" for i in range(len(twig))])
    poleP = [d_D] + [r[0] for r in arm] + [d_D*r[0] for r in conn] + [d_D*d_2] + [d_D*r[0] for r in twig]
    poleQ = [d_R] + [r[1] for r in arm] + [d_R*r[0] for r in conn] + [d_R*d_2] + [d_R*r[0] for r in twig]
    size = len(names)
    m = Matrix.zeros(size, size)
    weights = [None] + arm_squares + conn_squares + [None] + twig_squares
    for i, s in enumerate(weights):
        if s is not None:
            m[i, i] = s
    edges = list(zip(names[1:len(arm)], names[2:len(arm) + 1])) + [("T", "A1")]
    line = ["T"] + names[len(arm) + 1:]
    edges += list(zip(line, line[1:]))
    for p, q in edges:
        i, j = names.index(p), names.index(q)
        m[i, j] = m[j, i] = 1
    # The principal divisors of P and Q determine the squares of T and V.
    iT, iV = names.index("T"), names.index("V")
    crossP = [0]*size
    crossQ = [0]*size
    crossP[iT] = k_R                              # zero curves of P through T
    crossQ[iT] = k_D                              # zero curves of Q through T
    crossQ[names.index(f"A{len(arm)}")] = 1       # and through the end of the arm
    for idx in (iT, iV):
        rest = sum(m[idx, k]*poleP[k] for k in range(size) if k != idx)
        sq = Rational(crossP[idx] - rest, poleP[idx])
        require(sq.is_integer, "integral square")
        m[idx, idx] = sq
    require(m[iT, iT] == -1 and m[iV, iV] == -1, "squares of T and V")
    for pole, cross in ((poleP, crossP), (poleQ, crossQ)):
        require(list(-m*Matrix(pole) + Matrix(cross)) == [0]*size, "principal divisors")
    # Determinants of Adachi I: the branch at T towards V, and the whole tree.
    branch = [-int(m[names.index(c_), names.index(c_)]) for c_ in names[len(arm) + 1:]]
    require(chain_det(branch) == 1, "determinant of the branch at T is one")
    require((-m).det() == -3, "determinant of the tree is d_infinity")

    # Contract V, the connector and the outer twig.  Track B, which meets V once.
    B = [0]*size
    B[iV] = 1
    gain, multiplicities = 0, []
    order = {"G": ["V", "U3", "U2", "U1", "C3", "C2", "C1"],
             "H": ["V", "C2", "U3", "U2", "U1", "C1"]}[name]
    centres = []
    for p in order:
        j = names.index(p)
        require(m[j, j] == -1, "exceptional " + p)
        # Neighbours at contraction are the components through the inverse
        # blow-up centre. In H two double points are satellite points.
        if B[j] > 1:
            neighbours = {names[k] for k in range(len(names)) if k != j and m[k, j]}
            centres.append((p, neighbours))
        multiplicities.append(B[j])
        gain += B[j]**2
        B = [B[k] + B[j]*m[k, j] for k in range(len(names))]
        m += m[:, j]*m[j, :]
        m.row_del(j)
        m.col_del(j)
        for seq in (names, B, poleP, poleQ):
            seq.pop(j)
    require(names == ["T"] + [f"A{i+1}" for i in range(len(arm))], "surface Z")
    require(m[0, 0] == 0 and B == [mult] + [0]*len(arm), "fibre T and its intersection with B")
    # Multiplicities of the branch of B at T, from the last contraction back.
    expected = {"G": [4, 4, 4, 1, 1, 1, 1], "H": [7, 2, 2, 2, 1, 1]}[name]
    require(multiplicities[::-1] == expected, "multiplicity sequence")
    expected_centres = {
        "G": [("C1", {"T"}), ("C2", {"C1"}), ("C3", {"C2"})],
        "H": [("C1", {"T"}), ("U1", {"C1"}), ("U2", {"C1", "U1"}),
              ("U3", {"C1", "U2"})],
    }
    require(centres[::-1] == expected_centres[name], "multiple blow-up centres")
    seq, a, e = [], mult, expo                    # Euclid on (mult, expo)
    while a:
        seq += [a]*(e//a)
        a, e = e % a, a
    require(seq == expected, "one characteristic pair")
    # Canonical class: K = B - sum (poleP + poleQ + 1) C on Z.
    coeff = [-(p + q + 1) for p, q in zip(poleP, poleQ)]
    for i in range(len(names)):
        KC = B[i] + sum(coeff[k]*m[i, k] for k in range(len(names)))
        require(KC == -2 - m[i, i], "adjunction on " + names[i])
    rank = len(names) + 1
    KB = (10 - rank) - sum(coeff[k]*(-2 - m[k, k]) for k in range(len(names)))
    BB = KB - sum(coeff[k]*B[k] for k in range(len(names)))
    require(BB - gain == -PROFILES[name]["d_A"], "square of the dicritical curve is -d_A")
    full = m.row_join(Matrix(B)).col_join(Matrix([B + [BB]]).reshape(1, rank))
    require(full.det() in (1, -1), "unimodular boundary of Z")
    require(m[1, 1] == -(n + 1), "square of the section")
    delta = sum(k*(k - 1)//2 for k in expected)
    require((BB + KB)//2 + 1 == delta, "B is rational with one singular point")

    # The singular fibre through A2, A3: the three possible configurations.
    # Each list gives (name, square, multiplicity) and edges; A2 meets the section.
    fibres = [([("A2", -2, 1), ("A3", -2, 1), ("E", -1, 1), ("F", -1, 1)],
               [("E", "A2"), ("A2", "A3"), ("A3", "F")], ["F", "A3", "A2"]),
              ([("A2", -2, 1), ("A3", -2, 2), ("E", -1, 3), ("F", -3, 1)],
               [("A2", "A3"), ("A3", "E"), ("E", "F")], ["E", "A3", "A2"]),
              ([("A2", -2, 1), ("A3", -2, 2), ("E", -1, 2), ("F", -2, 1)],
               [("A2", "A3"), ("A3", "E"), ("A3", "F")], ["E", "A3", "A2"])]
    for comps, links, contract in fibres:
        labels = [c_[0] for c_ in comps]
        f = Matrix.diag(*[c_[1] for c_ in comps])
        for p, q in links:
            i, j = labels.index(p), labels.index(q)
            f[i, j] = f[j, i] = 1
        require(list(f*Matrix([c_[2] for c_ in comps])) == [0]*4, "fibre")
        section = -(n + 1)
        for p in contract:
            j = labels.index(p)
            require(f[j, j] == -1, "fibre contraction")
            if p == "A2":
                section += 1
            f += f[:, j]*f[j, :]
            f.row_del(j)
            f.col_del(j)
            labels.pop(j)
        require(f == Matrix([[0]]) and section == -n, "Hirzebruch surface")
    # Class of B on the Hirzebruch surface and the top coefficients.
    aA, aT = -coeff[1], -coeff[0]
    classB = (aA - 2, aT - (n + 2))
    require(classB == (mult, expo), "class of B")
    BA = -n*classB[0] + classB[1]
    options = [(k, l) for k in range(degP - n*jP + 1) for l in range(degQ - n*jQ + 1)
               if k + l - 1 == BA and jQ*k - jP*l != 0]
    require(options == [(PROFILES[name]["P"][2], PROFILES[name]["Q"][2])], "top coefficients")
    require(degP + degQ - 1 - n == expo and jP + jQ - 1 == mult, "degrees of the Jacobian")
    return names


# ------------------------------------------------------------- the systems

def pieces(kind, n, deg, jmax, power, table):
    out = {}
    for k in range(deg + 1):
        poly = 0
        for j in range(jmax + 1):
            a = k - n*j
            if a < 0:
                continue
            if j == jmax:
                if a != power:
                    continue
                coeff = 1
            else:
                coeff = symbols(f"{kind}{k}_{j}")
                table.setdefault(k, []).append(coeff)
            poly += coeff*Y**j
        out[k] = poly
    return out


def beta(p, q, n, m):
    """Coefficient of x^m in the Jacobian, as a polynomial in Y = y / x^n."""
    total = 0
    for k, pk in p.items():
        l = m + 1 + n - k
        if l in q:
            total += k*pk*diff(q[l], Y) - l*diff(pk, Y)*q[l]
    return expand(total)


def below(n, mult, expo, m, expr):
    """Coefficients of beta_m strictly below the Newton segment."""
    out = []
    for (j,), c in Poly(expr, Y).terms():
        if (m, j) != (expo, mult) and expo*j + mult*(expo - m) < mult*expo:
            out.append(c)
    return out


def system(name):
    spec = PROFILES[name]
    n = spec["n"]
    degP, jP, kP = spec["P"]
    degQ, jQ, kQ = spec["Q"]
    mult, expo = spec["cusp"]
    tp, tq = {}, {}
    p = pieces("p", n, degP, jP, kP, tp)
    q = pieces("q", n, degQ, jQ, kQ, tq)
    return spec, n, (degP, degQ), (mult, expo), p, q, tp, tq


def leading(name):
    """Solve the top weighted degree in the two charts of the y-scaling."""
    spec, n, (degP, degQ), (mult, expo), p, q, tp, tq = system(name)
    lead = tp[degP] + tq[degQ]
    eqs = below(n, mult, expo, expo, beta(p, q, n, expo))
    require(len(eqs) == mult, "top equations")
    chart = symbols(f"p{degP}_{spec['P'][1] - 1}")
    # Chart zero: only the common root, so the top forms are not coprime.
    rest = [v for v in lead if v != chart]
    basis = groebner([e.subs(chart, 0) for e in eqs], *rest, order="grevlex")
    for v in rest:
        require(any(basis.contains(v**k) for k in range(1, 9)), "chart zero is degenerate")
    # Chart one: a field of finite degree.
    found = None
    for last in rest:
        gens = [v for v in rest if v != last] + [last]
        basis = groebner([e.subs(chart, 1) for e in eqs], *gens, order="lex")
        uni = [g for g in basis.exprs if g.free_symbols == {last}]
        values = {}
        for v in gens[:-1]:
            for g in basis.exprs:
                pol = Poly(g, v)
                if pol.degree() == 1 and g.free_symbols <= {v, last} and not pol.LC().free_symbols:
                    values[v] = -pol.coeff_monomial(1)/pol.LC()
        if len(uni) == 1 and len(values) == len(gens) - 1:
            found = (last, uni[0], values)
            break
    require(found is not None, "shape position")
    last, uni, values = found
    content, factors = factor_list(uni)
    require(len(factors) == 1 and factors[0][1] == 1, "irreducible minimal polynomial")
    F = expand(uni.subs(last, th))
    known = {chart: 1, last: th}
    known.update({v: expand(val.subs(last, th)) for v, val in values.items()})
    return known, F


def singular_source(name, known, F, rabinowitsch=True):
    spec, n, (degP, degQ), (mult, expo), p, q, tp, tq = system(name)
    kind, k, j = spec["normal"]
    known = dict(known)
    known[symbols(f"{kind}{k}_{j}")] = 0           # P -> P - mu Q or Q -> Q - mu P
    eqs = []
    for m in range(expo - 1, 0, -1):
        eqs += below(n, mult, expo, m, expand(beta(p, q, n, m).subs(known)))
    b0 = expand(beta(p, q, n, 0).subs(known))
    # constants of P and Q do not occur
    unknowns = [u for t in (tp, tq) for k_, us in t.items() for u in us
                if u not in known and k_ > 0]
    used = set().union(*[e.free_symbols for e in eqs]) | b0.free_symbols
    require(used - {th} == set(unknowns), "unknowns")
    stage = lambda u: int(str(u)[1:].split("_")[0]) + (degQ if str(u)[0] == "p" else degP)
    free = [u for u in unknowns if str(u) in spec["hint"]]
    bound = sorted((u for u in unknowns if u not in free), key=stage)
    weights = [(degP if str(u)[0] == "p" else degQ) - int(str(u)[1:].split("_")[0]) for u in free]

    def text(e):
        pol = Poly(e, *unknowns, th)
        return str(pol.clear_denoms()[1].as_expr()).replace("**", "^")

    lines = [f"ring r=(0,th),(z,{','.join(map(str, bound))},{','.join(map(str, free))}),"
             f"(lp({len(bound) + 1}),wp({','.join(map(str, weights))}));",
             "minpoly=" + text(F) + ";",
             "ideal I=" + ",\n".join(text(e) for e in eqs) + ";",
             "poly b0=" + text(b0) + ";"]
    if rabinowitsch:
        lines += ["ideal J=I,1-z*b0;", "ideal G=std(J);",
                  f'if (reduce(poly(1),G)==0) {{ print("UNIT_{name}"); }}']
    else:
        lines += ["ideal G=std(I);",
                  f'if (reduce(poly(1),G)!=0) {{ print("PROPER_{name}"); }}']
    return "\n".join(lines) + "\n", len(eqs), len(unknowns)


# ---------------------------------------------------------------- controls

def control_identity():
    """The pieces beta_m add up to the Jacobian, for random coefficients."""
    rng = random.Random(21)
    for name in PROFILES:
        spec, n, (degP, degQ), (mult, expo), p, q, tp, tq = system(name)
        values = {u: Rational(rng.randint(-9, 9), rng.randint(1, 5))
                  for t in (tp, tq) for us in t.values() for u in us}
        build = lambda pc: expand(sum(x**k*v.subs(values).subs(Y, y/x**n) for k, v in pc.items()))
        P, Q = build(p), build(q)
        jac = expand(diff(P, x)*diff(Q, y) - diff(P, y)*diff(Q, x))
        total = expand(sum(x**m*beta(p, q, n, m).subs(values).subs(Y, y/x**n)
                           for m in range(-n - 1, expo + 1)))
        require(expand(jac - total) == 0, "Jacobian by weighted pieces")
        require(Poly(jac, x, y).coeff_monomial(x**(expo - n*mult)*y**mult) == -1, "top term")


def control_literature():
    """The pair of Guccione-Guccione-Valqui (arXiv:1310.8249, section 3.5),
    with x and y exchanged.  It satisfies every condition at infinity of the
    member j = 2 of the family of G, and its Jacobian has no constant term."""
    mu = symbols("mu")
    X, Yv = y, x                                   # their x is our y
    P = X**3*Yv + X**2*(2*Yv**3 + mu) + X*(Yv**5 + mu*Yv**2) + Yv**7/7 + mu*Yv**4/4
    Q = X**2*Yv + X*(Yv**3 + mu) + Yv**5/5 + mu*Yv**2/2
    jac = expand(diff(P, x)*diff(Q, y) - diff(P, y)*diff(Q, x))
    require(expand(jac + x*y**4 + mu*y**3) == 0, "their Jacobian")
    n, mult, expo = 2, 4, 9
    for (a, b), c in Poly(jac, x, y).terms():
        m = a + n*b                                 # x^a y^b = x^m Y^b
        require((m, b) == (expo, mult) or expo*b + mult*(expo - m) >= mult*expo, "segment")
    require(Poly(P, x, y).degree(y) == 3 and Poly(Q, x, y).degree(y) == 2, "degrees in y")
    for pol, deg in ((P, 7), (Q, 5)):
        require(max(a + n*b for (a, b), _ in Poly(pol, x, y).terms()) == deg, "weighted degree")


def control_family():
    """The solutions for G: a one-parameter family with a non-reduced Jacobian."""
    from sympy import sqrt
    t, r = symbols("t"), sqrt(3)
    for s in (1, -1):
        P = (x*y**3 + y**2*(11*x**4 + t*(Rational(21, 26) - s*r/13))
             + y*(x**7*(480 + 36*s*r)/13 + t*x**3*(80 + 6*s*r)/13)
             + x**10*(2988 + 696*s*r)/65 + t*x**6*(Rational(166, 13) + 116*s*r/39))
        Q = x*y**2 + y*(6*x**4 + t) + x**7*(72 + 12*s*r)/7 + t*x**3*(4 + 2*s*r/3)
        jac = expand(diff(P, x)*diff(Q, y) - diff(P, y)*diff(Q, x))
        require(expand(jac + y**3*(x*y + t*(8 - 2*s*r)/13)) == 0, "family for G")


def main():
    control_identity()
    control_literature()
    control_family()
    for name in PROFILES:
        names = surface(name)
        known, F = leading(name)
        source, count, unknowns = singular_source(name, known, F)
        require((Poly(F, th).degree(), count, unknowns) ==
                {"G": (2, 30, 29), "H": (7, 32, 31)}[name], "field and system sizes")
        run_singular(source, timeout=600, required_markers=(f"UNIT_{name}",))
        control, _, _ = singular_source(name, known, F, rabinowitsch=False)
        run_singular(control, timeout=600, required_markers=(f"PROPER_{name}",))
        print(f"{name}: surface {names}; field degree {Poly(F, th).degree()}; "
              f"{count} equations in {unknowns} unknowns; constant term forced to vanish")
    print("Orevkov twenty-one rulings: PASS")


if __name__ == "__main__":
    main()
