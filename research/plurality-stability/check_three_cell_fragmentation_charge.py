"""Floating-point check for THREE_CELL_CENTRED_ARC_CEILING.md: a fragmentation charge on one circle
cannot pay for the gain over connected-arc tilings.  Requires NumPy.  Runs in seconds.

Circle of N cells, kernel k_a(t) = exp(-a(1-cos 2 pi t)) normalized to row sum 1/N.
E: labels 1,2 on the two half circles.  F: label 0 except w cells of label 1 and w cells of label 2
at the centres of those half circles.
  gain    = cross_a(E,F) - max of cross_a over pairs of connected-three-arc tilings with the same masses
  deficit = sum over both partitions and all labels of (arc self-interaction - actual self-interaction)."""
import numpy as np


def kern(a, N):
    t = np.arange(N) / N
    k = np.exp(-a * (1 - np.cos(2 * np.pi * t)))
    k /= k.sum() * N
    return k, k[(np.arange(N)[:, None] - np.arange(N)[None, :]) % N]


def arcself(k, N):
    c = np.concatenate([[0.], np.cumsum(k)])
    cc = np.concatenate([[0.], np.cumsum(np.arange(N) * k)])
    return np.array([0.] + [m * k[0] + 2 * (m * (c[m] - k[0]) - cc[m]) for m in range(1, N + 1)])


def onehot(lab):
    return np.stack([(lab == i).astype(float) for i in range(3)])


def tiled(kf, n, m, N):
    e = np.zeros((3, N)); e[0, :n[0]] = 1; e[1, n[0]:n[0] + n[1]] = 1; e[2, n[0] + n[1]:] = 1
    best = -1.
    for order in ((0, 1, 2), (0, 2, 1)):
        f = np.zeros((3, N)); pos = 0
        for i in order:
            f[i, pos:pos + m[i]] = 1; pos += m[i]
        tot = sum(np.fft.irfft(np.conj(np.fft.rfft(e[i])) * np.fft.rfft(f[i]) * kf, N) for i in range(3))
        best = max(best, tot.max())
    return best


def speck(a, N, w):
    E = np.array([1] * (N // 2) + [2] * (N - N // 2))
    F = np.zeros(N, int)
    F[N // 4 - w // 2:N // 4 - w // 2 + w] = 1
    F[3 * N // 4 - w // 2:3 * N // 4 - w // 2 + w] = 2
    k, K = kern(a, N); S = arcself(k, N)
    e, f = onehot(E), onehot(F)
    n, m = e.sum(1).astype(int), f.sum(1).astype(int)
    gain = np.einsum('ij,jk,ik->', e, K, f) - tiled(np.fft.rfft(k), n, m, N)
    deficit = sum(S[n[i]] - e[i] @ K @ e[i] + S[m[i]] - f[i] @ K @ f[i] for i in range(3))
    return gain, deficit


if __name__ == "__main__":
    for a in (5., 20., 80.):
        prev = None
        for N, w in ((960, 8), (960, 2)):
            g, d = speck(a, N, w)
            mass = w / N
            print(f"a={a:g} speck mass {mass:.5f}: gain {g:.4e} deficit {d:.4e} ratio {g / d:.2f}")
            assert .8 * mass < g < mass and 4 * np.sqrt(a) * mass ** 2 < d < 5.2 * np.sqrt(a) * mass ** 2
            if prev:
                assert g / d > 3.9 * prev
            prev = g / d
        g1, d1 = speck(a, 480, 4)
        g2, d2 = speck(a, 960, 8)
        assert abs(g1 - g2) < 1e-3 * g2 and abs(d1 - d2) < 2e-3 * d2
    print("Gain is linear and deficit quadratic in the speck mass; the ratio is unbounded. Floating point only.")
