#!/usr/bin/env python3
"""The rulings of the forty-one labels of the type of G and H, and the label at 27.

SymPy 1.14.0 and Singular.  The written argument is in
OREVKOV_INDEX_THREE_FAMILY.md.  This file checks, for each of the forty-one
labels through 120 sheets, the integer bookkeeping of the reduction to a
Hirzebruch chart.  For the label at twenty-seven sheets it then proves the
polynomial lemma with the functions of verify_orevkov_twenty_one_rulings.py.

    --quick   skip the Singular calculation (about seven minutes)
"""

import sys
from pathlib import Path

from sympy import Matrix, Poly, Rational

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import verify_orevkov_boundary_data as data  # noqa: E402
import verify_orevkov_twenty_one_rulings as rulings  # noqa: E402
from singular_runner import run_singular  # noqa: E402

require = rulings.require
det2, subdivision, squares, chain_det = (rulings.det2, rulings.subdivision,
                                         rulings.squares, rulings.chain_det)


def labels(cap=120):
    """Labels with n = 2, m = d_H = 1, n_1 = n_2 = 1, i_D = i_2 = 1, k_2 = 1
    that pass the coprimality tests.  The chain bound holds since n > d_H."""
    rows = [v for v in data.enumerate_data(cap)
            if not any(data.obstructions(v)) and v.n1 == v.n2 == 1 and v.m == 1
            and (v.n, v.dH, v.k2, v.iD, v.i2) == (2, 1, 1, 1, 1)]
    return sorted(rows)


def surface(v):
    """The bookkeeping of the reduction for one label.  Returns (a, n)."""
    d_R, d_D, d_2, d_Q, k_R, k_D, i_Q, m_2, N = (v.dR, v.dD, v.d2, v.dQ, v.kR, v.kD,
                                                 v.iQ, v.m2, v.N)
    require(k_R == 3 and k_D % 3 == 2 and d_D % 3 == 1, "index three")
    a, n = (k_D + 1)//3, (d_D - 1)//3
    require((d_R, d_2, v.tQ) == (n*k_D + a, 3*a + 1, 3*a*n + n + a), "parametrization")
    require(k_R*d_R == 1 + k_D*d_D == N and i_Q == k_R + k_D, "partitions on T")
    require(m_2 == 1 + d_2 and i_Q == m_2, "partitions on V")
    require(2*N - 2 == k_R*(d_R - 1) + k_D*(d_D - 1) + (i_Q - 1), "Hurwitz on T")
    mu, nu = d_2, d_Q//i_Q
    require(d_Q == nu*i_Q and nu == v.tQ and nu > mu and det2((mu, nu), (1, 0)) != 0,
            "connector lattice")

    w, b = (d_D, d_R), (0, -1)
    arm = subdivision(w, b)
    arm_squares = squares(w, arm, b)
    require(arm == [(3, k_D), (2, (2*k_D - 1)//3), (1, (k_D - 2)//3)], "arm")
    require(arm_squares == [-(n + 1), -2, -2], "squares on the arm")
    conn = subdivision((1, 0), (mu, nu))
    conn_squares = squares((1, 0), conn, (mu, nu))
    W = (d_2, d_Q)
    twig = subdivision(W, (0, 1))
    twig_squares = squares(W, twig, (0, 1))
    require(chain_det([-s for s in twig_squares]) == d_2, "determinant of the outer twig")

    names = (["T", "A1", "A2", "A3"] + [f"C{i+1}" for i in range(len(conn))] + ["V"]
             + [f"U{len(twig)-i}" for i in range(len(twig))])
    poleP = [d_D] + [r[0] for r in arm] + [d_D*r[0] for r in conn] + [d_D*d_2] + [d_D*r[0] for r in twig]
    poleQ = [d_R] + [r[1] for r in arm] + [d_R*r[0] for r in conn] + [d_R*d_2] + [d_R*r[0] for r in twig]
    size = len(names)
    m = Matrix.zeros(size, size)
    for i, s in enumerate([None] + arm_squares + conn_squares + [None] + twig_squares):
        if s is not None:
            m[i, i] = s
    line = ["T"] + names[4:]
    for p, q in [("T", "A1"), ("A1", "A2"), ("A2", "A3")] + list(zip(line, line[1:])):
        i, j = names.index(p), names.index(q)
        m[i, j] = m[j, i] = 1
    iT, iV = 0, names.index("V")
    crossP, crossQ = [0]*size, [0]*size
    crossP[iT], crossQ[iT], crossQ[3] = k_R, k_D, 1
    for idx in (iT, iV):
        rest = sum(m[idx, k]*poleP[k] for k in range(size) if k != idx)
        sq = Rational(crossP[idx] - rest, poleP[idx])
        require(sq == -1, "squares of T and V")
        m[idx, idx] = sq
    for pole, cross in ((poleP, crossP), (poleQ, crossQ)):
        require(list(-m*Matrix(pole) + Matrix(cross)) == [0]*size, "principal divisors")
    require(chain_det([-int(m[k, k]) for k in range(4, size)]) == 1, "branch at T")
    require((-m).det() == -3, "determinant of the tree")

    # Contract everything except T and the arm.  The order of disjoint
    # exceptional curves does not affect the multiset of multiplicities.
    B = [0]*size
    B[iV] = 1
    gain, mults = 0, []
    while len(names) > 4:
        j = next(k for k in range(4, len(names)) if m[k, k] == -1)
        mults.append(B[j])
        gain += B[j]**2
        B = [B[k] + B[j]*m[k, j] for k in range(len(names))]
        m += m[:, j]*m[j, :]
        m.row_del(j)
        m.col_del(j)
        for seq in (names, B, poleP, poleQ):
            seq.pop(j)
    require(m[0, 0] == 0 and B == [mu, 0, 0, 0], "fibre T and its intersection with B")
    seq, x, e = [], mu, nu
    while x:
        seq += [x]*(e//x)
        x, e = e % x, x
    require(sorted(mults) == sorted(seq), "multiplicities of the branch")
    require(mults.count(mu) == nu//mu and max(k for k in mults if k < mu) == nu % mu,
            "characteristic exponent")
    coeff = [-(p + q + 1) for p, q in zip(poleP, poleQ)]
    for i in range(4):
        require(B[i] + sum(coeff[k]*m[i, k] for k in range(4)) == -2 - m[i, i], "adjunction")
    KB = 5 - sum(coeff[k]*(-2 - m[k, k]) for k in range(4))
    BB = KB - sum(coeff[k]*B[k] for k in range(4))
    full = m.row_join(Matrix(B)).col_join(Matrix([B + [BB]]).reshape(1, 5))
    require(full.det() in (1, -1), "unimodular boundary")
    require((BB + KB)//2 + 1 == sum(k*(k - 1)//2 for k in seq), "B is rational")
    require(BB - gain == a, "square of B on the surface with normal crossings")
    require((-coeff[1] - 2, -coeff[0] - (n + 2)) == (mu, nu), "class of B")
    require(nu - n*mu == a, "intersection of B with the section")
    require(d_D + d_R - 1 - n == nu and k_R + k_D - 1 == mu, "degrees of the Jacobian")
    options = [(k, l) for k in range(d_D - 3*n + 1) for l in range(d_R - n*k_D + 1)
               if k + l - 1 == a and k_D*k - 3*l != 0]
    require(options == [(1, a)], "top coefficients")
    return a, n


def twenty_seven():
    """The lemma for a = 1, n = 4: weighted degrees 13 and 9, branch (4, 17)."""
    name = "G4"
    rulings.PROFILES[name] = dict(n=4, P=(13, 3, 1), Q=(9, 2, 1), cusp=(4, 17),
                                  normal=("p", 9, 2),
                                  hint=("q8_1", "q7_1", "q6_1", "q4_0", "q4_1"))
    rulings.control_identity()
    known, F = rulings.leading(name)
    source, count, unknowns = rulings.singular_source(name, known, F)
    require((Poly(F, rulings.th).degree(), count, unknowns) == (2, 40, 38), "sizes")
    run_singular(source, timeout=3000, required_markers=(f"UNIT_{name}",))
    control, _, _ = rulings.singular_source(name, known, F, rabinowitsch=False)
    run_singular(control, timeout=3000, required_markers=(f"PROPER_{name}",))
    return count, unknowns


def main():
    rows = labels()
    require(len(rows) == 41 and rows[0] == data.series(1), "forty-one labels, the first is S(1)")
    shapes = [surface(v) + (v.N,) for v in rows]
    require(len(set(shapes)) == 41 and {s[0] for s in shapes} == set(range(1, 11)), "shapes")
    require([(v.N, v.dR, v.dD) for v, s in zip(rows, shapes) if s[:2] == (1, 4)] == [(27, 9, 13)],
            "the label at twenty-seven")
    require({s[:2] for s in shapes} >= {(1, 3), (2, 1)}, "G and H")
    print("forty-one labels reduce to the shapes (a, n) for a = 1..10")
    if "--quick" in sys.argv:
        print("Orevkov index three family: PASS without the lemma at twenty-seven")
        return
    count, unknowns = twenty_seven()
    print(f"a = 1, n = 4: {count} equations in {unknowns} unknowns; constant term forced to vanish")
    print("Orevkov index three family: PASS")


if __name__ == "__main__":
    main()
