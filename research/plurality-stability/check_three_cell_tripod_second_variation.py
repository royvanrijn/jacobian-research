"""Floating-point diagnostic for THREE_CELL_CENTRED_ARC_CEILING.md (second variation at the tripod).
Requires NumPy; run from this directory.  About a minute.

q_t(f) = <f, N_t f> - int l_t f^2,   N_t = W (1/2 (1 + e^{-3a/2}) + t a e^{-2a}),   l_t = int (N_t - W e^{-3a/2}) dy',
W = (y y'/d) exp(-(y^2+y'^2)/(2(1+r)) - r (y-y')^2/(2d)),  a = r y y'/d,  d = 1 - r^2.
t = 0 is the centred-arc bound, t = 1/4 the one-mode bound.  lambda_t = sup <f,N_t f>/int l_t f^2 over
int f(y) y e^{-y^2/2} dy = 0.  The form is negative definite exactly when lambda_t < 1."""
import numpy as np

from check_three_cell_centred_arc_ceiling import rule


def top(rho, t, fine=3.0, n=8, ymax=7.0):
    d = 1 - rho ** 2
    step = min(.25, np.sqrt(d) / fine)
    edges = np.unique(np.r_[0, np.geomspace(1e-3, step, 12), np.arange(step, ymax + step, step)])
    y, dy = rule(edges[edges <= ymax + 1e-9], n)
    yy = y[:, None] * y
    a = rho * yy / d
    W = np.outer(dy, dy) * yy / d * np.exp(-(y[:, None] ** 2 + y * y) / (2 * (1 + rho)) - rho * (y[:, None] - y) ** 2 / (2 * d))
    N = W * (.5 * (1 + np.exp(-1.5 * a)) + t * a * np.exp(-2 * a))
    ell = (N - W * np.exp(-1.5 * a)).sum(1)
    v = y * np.exp(-y * y / 2) * dy / np.sqrt(ell)
    v /= np.linalg.norm(v)
    P = np.eye(len(y)) - np.outer(v, v)
    return np.linalg.eigvalsh(P @ (N / np.sqrt(np.outer(ell, ell))) @ P)[-1]


if __name__ == "__main__":
    want = {.9325: (-1, -1), .96: (-1, -1), .9625: (1, -1), .975: (1, -1), .98: (1, -1), .985: (1, 1)}
    for rho, signs in want.items():
        c, o = top(rho, 0.), top(rho, .25)
        print(f"r={rho}: centred {c:.5f} (finer grid {top(rho, 0., 5.):.5f}), one mode {o:.5f}", flush=True)
        assert (c > 1) == (signs[0] > 0) and (o > 1) == (signs[1] > 0)
    print("Signs of lambda - 1 as recorded. Floating point only.")
