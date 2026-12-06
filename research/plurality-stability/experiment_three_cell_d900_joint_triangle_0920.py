"""Numerical D900 same-label triangle pilot at r=.920. No directed replay.

The Bernstein mode uses independent angular-bin jitter with exact Fourier
de-aliasing in the radial block and a one-sided head comparison. Its radial
L1 residuals and all LP arithmetic are floating-point. A stopped cutting-plane
run gives a relaxation upper bound, not a feasible adverse kernel.
"""
import argparse
from itertools import product
from math import factorial
from time import monotonic

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix, vstack
from scipy.special import comb, eval_genlaguerre, eval_laguerre, roots_legendre

from check_three_cell_d900_joint_moment_0920 import directions


RATE = .92
MULTIPLIER = 8
RADIAL_KNOTS = (0., 1., 2., 3.15, 4.9)
ORDER = 4
NODES, WEIGHTS = roots_legendre(120)
UNIT = (NODES + 1) / 2
BERNSTEIN = np.array([
    comb(ORDER, k) * UNIT**k * (1 - UNIT)**(ORDER - k)
    for k in range(ORDER + 1)
])
HEAD = [(m, ell) for m in range(1, MULTIPLIER)
        for ell in range(m % 2, m + 1, 2)]
SIGNED_WEIGHT = np.array([(MULTIPLIER - m) * RATE**m for m, ell in HEAD])
D900 = np.array([list(map(float, c)) for c in directions()])


def probes(x):
    radial = D900 @ np.array([eval_laguerre(j + 1, x*x) for j in range(D900.shape[1])])
    hermite = []
    for m, ell in HEAD:
        j = (m - ell) // 2
        norm = np.sqrt(factorial(j) / factorial(j + ell))
        hermite.append(norm * x**ell * eval_genlaguerre(j, ell, x*x))
    return np.vstack((radial, hermite))


def bernstein_states():
    grid = (1 - np.cos(np.pi * np.arange(ORDER + 1) / ORDER)) / 2
    basis = np.array([comb(ORDER, k) * grid**k * (1 - grid)**(ORDER - k)
                      for k in range(ORDER + 1)])
    probe_error = np.zeros(2)
    head_error = 0.
    masses, coefficients, windows = [], [], []
    for left, right in zip(RADIAL_KNOTS, (*RADIAL_KNOTS[1:], 12.), strict=True):
        x = left + (right - left) * UNIT
        w = (right - left) * WEIGHTS * x * np.exp(-x*x)
        if right == 12.:
            residual = probes(x)
            masses.append(np.array([np.exp(-left*left)]))
            coefficients.append(np.zeros((len(HEAD) + 2, 1)))
        else:
            c = np.linalg.solve(basis.T, probes(left + (right - left) * grid).T).T
            mass = BERNSTEIN @ w
            windows.append((sum(map(len, masses)), w, mass))
            masses.append(mass)
            coefficients.append(c)
            residual = probes(x) - c @ BERNSTEIN
        block = [
            sum(c * u**2 for c, u, (_, m) in zip(SIGNED_WEIGHT, residual[2:], HEAD)
                if m == ell)
            for ell in range(MULTIPLIER)
        ]
        probe_error += np.abs(residual[:2]) @ w
        head_error += np.sqrt(np.max(block, axis=0)) @ w
    return np.concatenate(masses), np.concatenate(coefficients, axis=1), windows, probe_error, head_error


def target():
    a, b = np.arccos(-RATE), np.arccos(RATE / 2)
    energy = 3 * (a*a - b*b) / (4 * np.pi**2)
    slope = 3 * (2*a / np.sqrt(1 - RATE**2) + b / np.sqrt(1 - RATE**2 / 4)) / (4 * np.pi**2)
    return MULTIPLIER * energy - RATE * slope


def solve(n_angles, steps, use_gram):
    masses, coefficients, windows, probe_error, head_error = bernstein_states()
    n_states = len(masses)
    angles = np.arange(n_angles) * 2 * np.pi / n_angles
    shape = n_states, n_states, n_angles
    ids = np.full(shape, -1, dtype=int)
    n_variables = 0
    for i, j, k in product(range(n_states), range(n_states), range(n_angles)):
        if ids[i, j, k] == -1:
            ids[i, j, k] = ids[j, i, -k % n_angles] = n_variables
            n_variables += 1

    def row(coeff):
        return np.bincount(ids.ravel(), weights=coeff.ravel(), minlength=n_variables)

    objective = np.zeros(shape)
    constant = 0.
    for (_, ell), signed, c in zip(HEAD, SIGNED_WEIGHT, coefficients[2:], strict=True):
        v = c * masses
        angular = np.cos(ell*angles)
        angular *= 2 / np.sinc(ell / n_angles)**2 if ell else 1
        objective += signed * np.outer(v, v)[:, :, None] * angular / n_angles
        if not ell:
            constant -= signed * v.sum()**2 / 3

    objective = row(objective)
    balance_rows = []
    for i in range(n_states):
        coeff = np.zeros(shape)
        coeff[i, :, :] = masses[:, None] / n_angles
        balance_rows.append(row(coeff))
    balance = csr_matrix(np.stack(balance_rows))
    lower = np.zeros(n_variables)
    for i in range(n_states):
        lower[ids[i, i, 0]] = 1/3

    def moment(j, k):
        a, b = coefficients[[j, k]] * masses
        coeff = np.broadcast_to(np.outer(a, b)[:, :, None], shape)
        return row(coeff) / n_angles, -a.sum()*b.sum()/3

    g11, c11 = moment(0, 0)
    g22, c22 = moment(1, 1)
    g12, c12 = moment(0, 1)
    err = np.sqrt(2/3) * probe_error[0]
    gram_lo = (np.sqrt(2*(.208**2 + .106**2 - .208*.106)) - err)**2
    gram_hi = (np.sqrt(2*max(.229**2 + y*y - .229*y for y in (.106, .125))) + err)**2
    # On the low-positive branch x2 >= 0 and -.230 <= y2 <= .140.
    # This loose lower cross-probe row also pays for interpolation error.
    linear = csr_matrix(np.stack((g11, -g11, -g12)))
    rhs = np.array((gram_hi - c11, -gram_lo + c11, .09 + c12))
    q_gram = np.diag(1 / masses)
    tv_rows = []
    for first, w, mass in windows:
        density = BERNSTEIN / mass[:, None]
        q_gram[first:first+ORDER+1, first:first+ORDER+1] = (density*w) @ density.T
        for i in range(ORDER + 1):
            for j in range(i + 1, min(i + 4, ORDER + 1)):
                tv = np.abs(density[i] - density[j]) @ w / 2 + 1e-5
                for a, b in zip(ids[first+i].ravel(), ids[first+j].ravel(), strict=True):
                    if a != b:
                        tv_rows.extend(((a, b, tv), (b, a, tv)))
    a, b, v = np.asarray(tv_rows).T
    linear = vstack((linear, coo_matrix(
        (np.tile([1, -1], len(v)),
         (np.repeat(np.arange(len(v)), 2), np.column_stack((a, b)).ravel().astype(int))),
        shape=(len(v), n_variables),
    )), format="csr")
    rhs = np.r_[rhs, v]
    t0 = monotonic()
    cutoff = target()
    weight = masses + .15*np.abs(coefficients[2:]*masses).sum(axis=0)
    common_weights = np.cbrt(
        weight[:, None, None, None]*weight[None, :, None, None]*weight[None, None, :, None]
    )*np.ones((1, 1, 1, n_angles))
    common_weights = common_weights.ravel()
    seen = set()
    print(f"states={n_states} angles={n_angles} variables={n_variables} Gram={gram_lo, gram_hi}")
    print(f"target={cutoff:.12f} radial head L1={head_error:.12f} probe L1={probe_error}")

    for iteration in range(steps):
        result = linprog(-objective, A_eq=balance, b_eq=np.full(n_states, 1/3),
                         A_ub=linear, b_ub=rhs, bounds=np.column_stack((lower, 1+0*lower)))
        if not result.success:
            print(result.message)
            return
        f = result.x[ids]
        candidates = []
        violation = 0.
        for k in range(n_angles):
            shifted = (np.arange(n_angles) - k) % n_angles
            d = (f[:, :, k, None, None] + f[None, :, :, shifted] - f[:, None, :, :] - 1).ravel()
            violation = max(violation, d.max())
            indices = np.flatnonzero(d > 1e-8)
            scores = d[indices]*common_weights[indices]
            if len(indices) > 1000:
                cut = np.argpartition(scores, -1000)[-1000:]
                indices, scores = indices[cut], scores[cut]
            i, j, h, p = np.unravel_index(indices, (n_states, n_states, n_states, n_angles))
            a, b, c = ids[i, j, k], ids[j, h, shifted[p]], ids[i, h, p]
            candidates.extend(zip(scores, np.minimum(a, b), np.maximum(a, b), c, strict=True))
        value = -result.fun + constant
        corrected = (np.sqrt(max(value, 0.)) + head_error)**2
        gram = (g11 @ result.x + c11, g22 @ result.x + c22, g12 @ result.x + c12)
        print(f"{iteration:2d} {monotonic()-t0:6.1f}s"
              f" LP={value:.12f} corrected={corrected:.12f}"
              f" margin={cutoff-corrected:+.12f} triangle violation={violation:.4g}"
              f" Gram=({gram[0]:.8f},{gram[1]:.8f},{gram[2]:.8f})", flush=True)
        if cutoff > corrected:
            return

        if use_gram:
            # One most violated lower row per angular sector; two shared upper rows.
            gram_rows = []
            gram_rhs = []
            for ell in range(n_angles // 2 + 1):
                phase = np.exp(-1j*ell*angles)
                mat = f @ phase / n_angles - (1/3 if ell == 0 else 0)
                spectrum, vectors = np.linalg.eigh(mat)
                if spectrum[0] < -1e-7:
                    z = vectors[:, 0]
                    coeff = -np.real(np.outer(z.conj(), z)[:, :, None]*phase)/n_angles
                    gram_rows.append(row(coeff))
                    gram_rhs.append(-abs(z.sum())**2/3 if ell == 0 else 0)
            center = np.eye(n_states) - masses[:, None]
            spectrum, vectors = np.linalg.eigh(center.T @ (f[:, :, 0] - q_gram/2) @ center)
            for index in (-1, -2):
                if spectrum[index] > 1e-7:
                    z = center @ vectors[:, index]
                    coeff = np.zeros(shape)
                    coeff[:, :, 0] = np.outer(z, z)
                    gram_rows.append(row(coeff))
                    gram_rhs.append(z @ q_gram @ z / 2)
            if gram_rows:
                linear = vstack((linear, csr_matrix(np.stack(gram_rows))), format="csr")
                rhs = np.r_[rhs, gram_rhs]

        selected = []
        for _, a, b, c in sorted(candidates, reverse=True):
            if (a, b, c) not in seen:
                seen.add((a, b, c))
                selected.append((a, b, c))
                if len(selected) == 5500:
                    break
        if not selected:
            if use_gram and gram_rows:
                continue
            return
        count = len(selected)
        triangles = coo_matrix(
            (np.tile([1, 1, -1], count), (np.repeat(np.arange(count), 3), np.ravel(selected))),
            shape=(count, n_variables),
        )
        linear = vstack((linear, triangles), format="csr")
        rhs = np.r_[rhs, np.ones(count)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", type=int, default=16)
    parser.add_argument("--steps", type=int, default=6)
    parser.add_argument("--gram", action="store_true")
    args = parser.parse_args()
    if args.angles < 2*MULTIPLIER or args.steps <= 0:
        parser.error("Use at least 16 angular bins and one iteration.")
    solve(args.angles, args.steps, args.gram)
