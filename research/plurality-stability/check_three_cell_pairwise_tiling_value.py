"""Floating-point check for THREE_CELL_CENTRED_ARC_CEILING.md, item 8: over pairs of three-label tilings of
one circle with prescribed masses, fragmented tilings beat every pair of connected three-arc tilings once the
mass difference is not small against the kernel width.  Requires NumPy and SciPy.  About two minutes.

Local ascent by alternating exact best responses (assignment problems) from fragmented starts.  A value it
finds is a lower bound for the sharp pairwise value.  It proves no upper bound."""
import numpy as np
from scipy.optimize import linear_sum_assignment

from check_three_cell_fragmentation_charge import kern, onehot, tiled

N = 240


def best_response(K, E, counts):
    psi = onehot(E) @ K
    cost = -np.repeat(psi, counts, axis=0).T
    rows, cols = linear_sum_assignment(cost)
    F = np.empty(N, int)
    F[rows] = np.repeat(np.arange(3), counts)[cols]
    return F, -cost[rows, cols].sum()


def centred(k, n, m):
    total = 0.
    for i in range(3):
        e = np.zeros(N); f = np.zeros(N)
        e[(np.arange(n[i]) - n[i] // 2) % N] = 1
        f[(np.arange(m[i]) - m[i] // 2) % N] = 1
        total += np.fft.irfft(np.conj(np.fft.rfft(e)) * np.fft.rfft(f) * np.fft.rfft(k), N).max()
    return total


def study(a, n, m, starts=30, seed=1):
    rng = np.random.default_rng(seed)
    n, m = np.array(n), np.array(m)
    k, K = kern(a, N)
    T, old, best = tiled(np.fft.rfft(k), n, m, N), centred(k, n, m), -1.
    for _ in range(starts):
        nb = int(rng.choice([3, 4, 6, 8, 12, 24]))
        cuts = np.sort(rng.choice(N, nb, replace=False))
        E = np.empty(N, int)
        for j in range(nb):
            stop = cuts[(j + 1) % nb] + (N if j == nb - 1 else 0)
            E[np.arange(cuts[j], stop) % N] = rng.integers(0, 3)
        E, _ = best_response(np.eye(N) + 1e-6 * rng.random((N, N)), E, n)
        value = -1.
        for _ in range(200):
            F, _ = best_response(K, E, m)
            E, new = best_response(K, F, n)
            if new <= value + 1e-13:
                break
            value = new
        best = max(best, value)
    return old - T, best - T


if __name__ == "__main__":
    # (a, masses of E, masses of F, least recovered fraction of the loss, greatest)
    for a, n, m, lo, hi in ((5., (80, 80, 80), (72, 84, 84), -1e-9, 1e-9),
                            (20., (80, 80, 80), (72, 84, 84), -1e-9, 1e-9),
                            (80., (80, 80, 80), (72, 84, 84), .05, 1.),
                            (20., (80, 80, 80), (60, 90, 90), .2, 1.),
                            (80., (60, 90, 90), (40, 100, 100), .7, 1.)):
        loss, gain = study(a, n, m)
        print(f"a={a:g} p={np.array(n) / N} q={np.array(m) / N}: centred minus connected {loss:.3e}, "
              f"fragmented minus connected {gain:+.3e}", flush=True)
        assert loss > 0 and lo <= gain / loss <= hi + 1e-9
    print("Fragmented tilings recover part of the loss as recorded. Floating point, local search only.")
