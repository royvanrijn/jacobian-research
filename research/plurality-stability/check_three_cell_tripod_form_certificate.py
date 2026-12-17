"""Checker for THREE_CELL_TRIPOD_SECOND_VARIATION.md, statement TS1.

Usage: python check_three_cell_tripod_form_certificate.py [r_numerator r_denominator [t]]     (default 19 20 0.25)
Requires NumPy (IEEE-754 double precision).  About 3 GB of memory and a few minutes.

Every quantity that enters an inequality is rounded away from the favourable side by the relative
padding PAD = 1e-9 after it is computed.  This is not directed rounding.  It assumes that each
floating-point expression below, including exp and expm1, has relative error below 1e-12, and it
bounds the error of the final Cholesky factorization by the standard backward error estimate.
The notation follows the note: cells I_j = (lo_j, hi_j], measure dmu = y dy."""
import sys

import numpy as np

PAD = 1e-9
U = 2.0 ** -53
dn = lambda x: x * (1 - PAD)
up = lambda x: x * (1 + PAD) + 1e-300       # the absolute term covers underflow of a positive quantity


def main(rn=19, rd=20, t=0.25, gam=0.01, h=0.005, h0=1e-8, Y=7.0, ht=0.5, eps=1e-3, vth=1e-3, sigma0=1e-5):
    r = rn / rd
    d = 1 - r * r
    assert 0 < r < 1 and t >= 0 and Y > 4 * ht

    # ---- mesh on (h0, Y]
    e = [h0]
    while e[-1] < 3 * h / gam:
        e.append(e[-1] * (1 + gam))
    e = np.array(e)
    e = np.r_[e, e[-1] + h * np.arange(1, int(np.ceil((Y - e[-1]) / h)) + 1)]
    e[-1] = Y
    assert np.all(np.diff(e) > 0)
    lo, hi = e[:-1].copy(), e[1:].copy()
    n = len(lo)
    Y1 = (hi - lo) * (hi + lo) / 2
    Y1lo, Y1up = dn(Y1), up(Y1)
    G = lambda y: np.exp(-y * y / (2 * d))

    def Q(y, yp, c):
        return (y[:, None] ** 2 + yp ** 2 + c * y[:, None] * yp) / (2 * d)

    # ---- lam_jk <= inf of L on I_j x I_k ;  L = (1/d) G G' phi(a), phi(a) = e^a/2 - e^{-a/2}/2 + t a e^{-a}
    q1 = Q(lo, lo, -2 * r)
    for a_, b_ in ((lo, hi), (hi, lo), (hi, hi)):
        np.maximum(q1, Q(a_, b_, -2 * r), out=q1)                  # convex quadratic: maximum at a corner
    lam = dn(np.exp(-q1)) / (2 * d)
    del q1
    e2lo = np.exp(-Q(lo, lo, r))                                    # sup of e^{-Q2}; Q2 increases in both variables
    lam -= up(e2lo) / (2 * d)
    lam += t * r * np.outer(lo, lo) / d ** 2 * dn(np.exp(-Q(hi, hi, 2 * r)))
    amin = np.minimum(r * np.outer(lo, lo) / d, 200.0)             # phi increases, so a smaller argument is allowed
    phi = np.exp(-amin / 2) * np.expm1(1.5 * amin) / 2 + t * amin * np.exp(-amin)   # increasing in a
    del amin
    np.maximum(lam, dn(np.outer(G(hi), G(hi)) * phi / d), out=lam)
    del phi
    np.maximum(lam, 0, out=lam)
    lam = dn(lam)
    lam = np.minimum(lam, lam.T)                                    # exactly symmetric
    # ---- P = (1/d) e^{-Q2}: midpoint p and half oscillation E
    psup = up(e2lo) / d
    del e2lo
    pinf = dn(np.exp(-Q(hi, hi, r))) / d
    p = (psup + pinf) / 2
    p = (p + p.T) / 2
    E = up(np.maximum(psup - p, p - pinf))
    assert np.all(E >= 0) and np.all(psup >= pinf)
    del psup, pinf
    E = np.maximum(E, E.T)

    # ---- coefficients of F_j = int_{I_j} f^2 dmu
    A = dn(lam @ Y1lo)
    E *= np.sqrt(np.outer(Y1up, Y1up))
    E = up(E)
    th = np.ones(n)
    for _ in range(300):
        th = np.sqrt(th * (E @ th) / A)
        th = np.maximum(th / th.max(), 1e-60)                       # any positive weights are admissible
    assert np.all(th > 0)
    cost = up(up(E @ th) / th)                                      # x^T E x <= sum_j x_j^2 (E th)_j / th_j
    del E
    C = A - cost
    # cell (0, h0]: credit c0 * Z0, debit on the cells k in K
    K = (lo >= .2) & (hi <= 1.)
    eta0 = .5
    gk = np.minimum(lo * G(lo), hi * G(hi))                         # y G(y) is unimodal
    sig = dn(3 * r / (4 * d * d) * G(np.array([h0]))[0] * gk) * K
    c0 = dn((1 - eta0) * (sig @ Y1lo))
    deb = up(sig * h0 ** 3 / (3 * eta0))
    # tail chain J_m = (Y + m ht, Y + (m+1) ht], J_{-1} = core cells with lo >= Y - ht
    Jm1 = lo >= Y - ht
    Y1m1 = dn(Y1lo[Jm1].sum())
    um1 = Y - ht                                                    # lower end of J_{-1}; J_m = (um1 + (m+1) ht, ...]
    q2min0 = (Y * Y + um1 * um1 + r * Y * um1) / (2 * d)
    q1max0 = (2 * ht * ht + (1 - r) * Y * (Y + ht)) / d
    assert q2min0 - q1max0 > 1.0 and 6 * r * Y > (4 - r) * ht       # e^{-Q1} - e^{-Q2} >= e^{-Q1max}/2 on every link
    Lam0 = dn(np.exp(-q1max0) / (4 * d))
    Y10 = up(ht * (Y + ht / 2))
    assert Y1m1 <= Y10
    deb = deb + up(Lam0 * Y10) * Jm1
    rho_c = up(np.exp(-2 * ht * (Y + ht) / (1 + r)))                # Lam_{m+1}/Lam_m
    vs = up(max(ht * (Y + 1.5 * ht) / Y1m1, (Y + 1.5 * ht) / (Y - .5 * ht)))
    half = dn(.5 - rho_c * vs)
    assert half > .25

    def tail_sum(c, coef):                                          # sum_m coef e^{-c u_m^2} / tau_m
        ratio = up(np.exp(-2 * ht * Y * (c - 1 / (1 + r)) + ht * ht * (2 / (1 + r) - c)))
        assert ratio < .5
        return up(coef * np.exp(-c * Y * Y) / (Lam0 * Y1m1 * half * (1 - ratio)))

    RG = tail_sum(1 / d, d / 2)
    Rw = tail_sum(1.0, .5)
    Cz = C - deb
    assert np.all(Cz > 0), "a cell has no positive coefficient"
    B = up((G(lo) ** 2 * Y1up / Cz).sum())
    c0p = dn(c0 - up(B * h0 / (eps * d * d)) - up(2 * h0 / d))
    cip = dn(1 - up(B * RG / (eps * d * d)) - up(2 * RG / d))
    assert c0p > 0 and cip > 0
    Cs = dn(Cz * (1 - 2 * eps))
    # balance: |int_{I_j} f (w - c_j) dmu| <= sqrt(F_j V_j)
    cj = np.exp(-((lo + hi) / 2) ** 2 / 2)
    rng = up(np.exp(-lo * lo / 2) * -np.expm1(-(hi - lo) * (hi + lo) / 2)) + 3e-16
    V = up(Y1up * rng * rng)
    Om = up((V / (vth * Cs)).sum() + h0 / c0p + Rw / cip)
    beta = dn((1 - vth) * Cs / Y1up)

    # ---- T = diag(beta) - (lam + p) + c c^T / Om  must be positive definite
    s = 1 / np.sqrt(beta)
    lam += p
    del p
    lam *= np.outer(s, s)
    v = cj * s
    kap = min(dn(1 / Om), 4.0 / (v @ v))
    S = -lam
    del lam
    S[np.diag_indices(n)] += 1
    S += kap * np.outer(v, v)
    S = (S + S.T) / 2
    norm = np.abs(S).sum(1).max()
    err_entries = 16 * U * n * (1 + np.abs(S).max())                # rounding in forming S
    err_chol = 1.1 * (n + 1) * U * n * (norm + sigma0)              # backward error of the factorization
    assert err_entries + err_chol < sigma0 / 2, (err_entries, err_chol)
    S[np.diag_indices(n)] -= sigma0
    np.linalg.cholesky(S)                                           # raises LinAlgError if not positive definite
    print(f"r={rn}/{rd}, t={t}: {n} cells; least cell coefficient ratio C/A = {(Cz / A).min():.4f}; "
          f"c0' = {c0p:.3e}, c_inf' = {cip:.6f}, Omega = {Om:.3e}, kappa = {kap:.3e}; "
          f"shift {sigma0:g} exceeds the rounding bound {err_entries + err_chol:.2e}.")
    print("Cholesky factorization of the shifted reduced form succeeded: TS1 holds for these parameters,")
    print("under the floating-point assumptions stated in the header.")
    return S, n


if __name__ == "__main__":
    a = sys.argv[1:]
    main(*(int(x) for x in a[:2]), *(float(x) for x in a[2:3])) if a else main()
