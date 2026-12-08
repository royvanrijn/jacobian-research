"""Exact replay: coefficientwise correlation certificates fail for balanced partitions.

For a balanced partition A let W_k(A) be its degree-k Hermite weight and
d_k(A) = W_k(T) - W_k(A), so S_rho(T) - S_rho(A) = sum_k d_k rho^k with d_0 = 0.
For a power series g with nonnegative coefficients and g_0 = 1, the product
g(rho) (S_rho(T) - S_rho(A)) has coefficient e_m = sum_k g_{m-k} d_k at rho^m.

This replay evaluates the explicit far-field swaps of the accompanying note in
closed form (elementary functions of the swap radius) and confirms:

* two cells, T a half-line: e_3 = g_2 d_1 + g_1 d_2 + d_3 < 0 for the swap B_L;
* three cells, T the 2pi/3 sectors: e_2 = g_1 d_1 + d_2 < 0 for the rotated swap.

The case g = (1-rho)^-J has g_1 = J and g_2 = J(J+1)/2. All quantities are
computed from closed-form moments; mpmath is used only to evaluate them with
enough digits that the tiny far-field differences are not lost to cancellation.
"""
import argparse

import mpmath as mp

mp.mp.dps = 60


def phi(x):
    return mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)


def two_cell(g1, g2):
    """Half-line H = (0, inf); B = (0, L) u (-inf, -L) with L = sqrt(6 g2 + 3) + 1/4.

    E[1_(a,b) He_k] = phi(a) He_{k-1}(a) - phi(b) He_{k-1}(b), and for k >= 1
    W_k(A) = 2 E[1_A He_k]^2 / k! because 1_{A^c} = 1 - 1_A.
    """
    L = mp.sqrt(6*g2 + 3) + mp.mpf(1)/4
    p0, pL = phi(0), phi(L)
    H1, H3 = p0, -p0                                 # E[1_H He_1], E[1_H He_3]
    B1 = p0 - 2*pL                                   # E[1_B He_1]
    B3 = -p0 - 2*pL*(L*L - 1)                        # E[1_B He_3]
    d1 = 2*(H1 - B1)*(H1 + B1)
    d3 = 2*(H3 - B3)*(H3 + B3)/6
    d2 = mp.mpf(0)                                   # 1_H - 1/2 and 1_B - 1/2 are odd
    return L, g2*d1 + g1*d2 + d3


def wedge_moments(L, a, b):
    """First moment and E[1_R (ZZ^T - I)] of R = {r > L, a < theta < b} under gamma_2."""
    e = mp.exp(-L*L/2)
    I0 = e                                           # int_L^inf r e^{-r^2/2} dr
    I1 = L*e + mp.sqrt(mp.pi/2)*mp.erfc(L/mp.sqrt(2))  # int_L^inf r^2 e^{-r^2/2} dr
    I2 = (L*L + 2)*e                                 # int_L^inf r^3 e^{-r^2/2} dr
    tp = 2*mp.pi
    m = mp.matrix([[I1*(mp.sin(b) - mp.sin(a))/tp], [I1*(mp.cos(a) - mp.cos(b))/tp]])
    w = b - a
    s2 = (mp.sin(2*b) - mp.sin(2*a))/4
    sq = (mp.sin(b)**2 - mp.sin(a)**2)/2
    M = mp.matrix([[I2*(w/2 + s2) - I0*w, I2*sq], [I2*sq, I2*(w/2 - s2) - I0*w]])/tp
    return m, M


def rotate(v, t):
    R = mp.matrix([[mp.cos(t), -mp.sin(t)], [mp.sin(t), mp.cos(t)]])
    return R*v if v.cols == 1 else R*v*R.T


def three_cell(g1, d=mp.pi/12):
    """Rotated swap at radius L = 4 sqrt(2 pi) g1 + 1/4: R_i -> label i+2 (mod 3).

    For the sector T_i centered at 2 pi i/3,
      m_i(T) = c1 u_i,  c1 = sqrt3/(2 sqrt(2 pi)),
      M_i(T) = c2 [[cos 2t_i, sin 2t_i], [sin 2t_i, -cos 2t_i]],  c2 = sqrt3/(4 pi),
    and W_1 = sum |m_i|^2, W_2 = (1/2) sum |M_i|_F^2. The change is computed as
    an exact difference, so no cancellation of O(1) numbers occurs.
    """
    L = 4*mp.sqrt(2*mp.pi)*g1 + mp.mpf(1)/4
    c1 = mp.sqrt(3)/(2*mp.sqrt(2*mp.pi))
    c2 = mp.sqrt(3)/(4*mp.pi)
    t = [2*mp.pi*i/3 for i in range(3)]
    mT = [c1*mp.matrix([[mp.cos(s)], [mp.sin(s)]]) for s in t]
    MT = [c2*mp.matrix([[mp.cos(2*s), mp.sin(2*s)], [mp.sin(2*s), -mp.cos(2*s)]]) for s in t]
    m0, M0 = wedge_moments(L, mp.pi/3 - d, mp.pi/3)
    mR = [rotate(m0, s) for s in t]
    MR = [rotate(M0, s) for s in t]
    # Label i loses R_i and gains R_{i+1} (R_{i+1} is moved to label i+1+2 = i mod 3).
    gain = mp.mpf(0)
    for i in range(3):
        dm = mR[(i + 1) % 3] - mR[i]
        dM = MR[(i + 1) % 3] - MR[i]
        dW1 = 2*(mT[i].T*dm)[0] + (dm.T*dm)[0]
        frob = sum(MT[i][r, s]*dM[r, s] for r in range(2) for s in range(2))
        dW2 = frob + sum(dM[r, s]**2 for r in range(2) for s in range(2))/2
        gain += g1*dW1 + dW2
    return L, -gain


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jmax", type=int, default=6)
    a = ap.parse_args()
    # Closed-form simplex weights as a sanity check: S_rho(T) = 1/3 + 9 rho/(8 pi) + 9 rho^2/(16 pi^2) + ...
    c1 = mp.sqrt(3)/(2*mp.sqrt(2*mp.pi))
    c2 = mp.sqrt(3)/(4*mp.pi)
    assert abs(3*c1**2 - 9/(8*mp.pi)) < mp.mpf(10)**-50 and abs(3*c2**2 - 9/(16*mp.pi**2)) < mp.mpf(10)**-50
    print("g = (1-rho)^-J: g1 = J, g2 = J(J+1)/2")
    for J in range(1, a.jmax + 1):
        g1, g2 = mp.mpf(J), mp.mpf(J*(J + 1))/2
        L2, e3 = two_cell(g1, g2)
        mp.mp.dps = int(60 + (4*mp.sqrt(2*mp.pi)*J + 1)**2/4.6)   # keep e^{-L^2/2} visible
        L3, e2 = three_cell(g1)
        mp.mp.dps = 60
        assert e3 < 0 and e2 < 0
        print(f"J={J}: two cells  L={mp.nstr(L2, 6)}  e_3={mp.nstr(e3, 6)}"
              f" | three cells  L={mp.nstr(L3, 6)}  e_2={mp.nstr(e2, 6)}")
    print("PASS: every level J has a balanced swap with a negative coefficient")


if __name__ == "__main__":
    main()
