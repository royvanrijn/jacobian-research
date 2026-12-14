"""Numerical row-16 relaxation. Objective in the units of SH2 equation (4)."""

from math import comb, pi

import numpy as np
from scipy.optimize import linprog

from check_three_cell_disk_polynomial import COEFFICIENTS, SCALE


def trip(n):
    if n % 2:
        i = n // 2
        return 3 / (4 * pi) * (1 + 2.0 ** (-n)) * (comb(2 * i, i) / 4**i) / n
    i = n // 2
    return 3 / (4 * pi**2) * (1 - 4.0 ** (-i)) * (2 ** (2 * i - 1) / (i * i * comb(2 * i, i)))


def value(x):
    return 3 / (4 * pi * pi) * (np.arccos(-x) ** 2 - np.arccos(x / 2) ** 2)


def run(*, final_only=False):
    n = np.arange(1, 321)
    d, a = 0.92, 0.9025
    b = np.array(
        [
            sum(comb(j, k) * a ** (j - k) * (d - a) ** k for k in range(min(j, 16) + 1))
            for j in range(320)
        ]
    )
    obj = b[::-1].cumsum()[::-1]
    T = np.array([trip(int(j)) for j in n])
    w = np.array(COEFFICIENTS[1:]) / SCALE
    # Feature blocks U, diag(G), p^T G p, E.
    eye = np.eye(482)
    U = eye[:320]
    G = eye[320:480]
    P = eye[480]
    E = eye[-1]
    rows = []
    rhs = []

    def add(left, right):
        rows.append(left)
        rhs.append(right)

    add(U.sum(0), 2 / 3)
    add(-U[0], -0.247)
    add(U[1], 0.167)
    add(U[1] + 0.98 * U[0], T[1] + 0.98 * T[0])
    add(-U[0] - 0.34 * U[1], -0.304)
    add(0.269 * E + U[0], T[0])
    add(-8 * E - U[0], -T[0] + 1e-9)
    add(U[1] - G[0], T[1])
    add(a**n @ U, value(a) - 1.5e-9)
    add(U[0], T[0] - 1.68e-7)
    for v in np.arange(71, 100) / 100:
        add((2 * v**n - (2 * v * v - 1) ** n) @ U, 2 / 3)
    for i, g in enumerate(G):
        add(g - U[2 * i + 1], 0)
        add(g - 2 * E, 0)
    # Price the radial part against the same angular budget.
    add(0.499 * E - d ** n[1::2] @ G, 0)
    add(d**n @ U + 0.499 * E - d ** n[1::2] @ G, value(d))

    # Build Schur complement for the same weighted energy.
    from numpy.polynomial.legendre import leggauss
    from scipy.linalg import eigh
    from scipy.special import eval_laguerre

    # y=sqrt(t) on the support of 1/h - 1.
    y, gw = leggauss(112)
    y = (1 + y) / 2
    L = eval_laguerre(np.arange(161)[:, None], y * y)
    C = np.eye(161) + (L * ((1 - y) * gw * np.exp(-y * y))) @ L.T
    C = C[1:, 1:] - np.outer(C[1:, 0], C[1:, 0]) / C[0, 0]
    W = np.linalg.inv(C)

    # Extra constraints can see off-diagonal entries in the same Gram.
    prices = {}

    def matrix_row(left, right, matrix):
        prices[len(rows)] = matrix
        add(left, right)

    def solve(label):
        if final_only and label != "shared second loss":
            return
        # The last inequality is tr(W G) <= E, with a unit charge per column.
        A = np.array(rows + [-E])
        C0 = A[:, :320]
        Cost = A[:, 320:480]
        B = A[:, 480]
        base = np.c_[C0, A[:, -1]]
        obj0 = np.r_[-obj, 0.0]
        # One column per rank-one Gram matrix with unit energy.
        V = [v / np.sqrt(v @ W @ v) for v in np.eye(160)]
        if prices:
            vector = odd + even
            V.append(vector / np.sqrt(vector @ W @ vector))
        for iteration in range(400):
            v = np.array(V)
            cols = Cost @ (v * v).T + np.outer(B, (v @ w) ** 2)
            for index, matrix in prices.items():
                cols[index] += np.sum((v @ matrix) * v, axis=1)
            cols[-1, :] = 1.0
            result = linprog(
                np.r_[obj0, np.zeros(len(v))],
                np.c_[base, cols],
                rhs + [0.0],
                method="highs",
                options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
            )
            assert result.success, result.message
            z = result.x
            objective = -result.fun - obj @ T
            gram = (v.T * z[321:]) @ v
            val = w @ gram @ w
            dual = -result.ineqlin.marginals
            priced = np.diag(Cost.T @ dual) + (dual @ B) * np.outer(w, w)
            for index, matrix in prices.items():
                priced += dual[index] * matrix
            lam, X = eigh(priced, W, subset_by_index=[0, 0])
            violation = -lam[0] - dual[-1]
            if violation < 1.0e-7:
                print(
                    label,
                    iteration,
                    "value",
                    objective,
                    "E",
                    z[320],
                    "signed",
                    val / z[320],
                    "pricing residual",
                    violation,
                    flush=True,
                )
                if final_only:
                    # Reuse active non-coordinate Gram columns to seed the conic master.
                    return v[160:][z[481:] > 1e-10], A, rhs, W, prices, w, T, obj
                return
            V.append(X[:, 0])
        else:
            raise RuntimeError("no convergence")

    solve("free")
    add(9.0e-6 * E - P, 0)
    solve("proposed")
    rows[-1] = 0.01176 * E - P
    solve("inverse")
    add(d**n @ U + 0.049 * E - P / 0.24, value(d))
    solve("coupled")
    # Tangents to the signed fifth-degree bound.
    for i in range(901, 1001):
        rho = i / 1000
        slope = 3 * (rho - 0.9) / rho
        add(slope * U[0] - U[4], T[0] * (slope * rho * rho - 3 * (rho - 0.9) ** 2))
    solve("coupled plus fifth")

    from check_three_cell_interlaced_probes import EVEN, ODD, N

    odd, even = np.zeros((2, 160))
    odd[:N:2] = np.array(ODD) / 1000
    even[1:N:2] = np.array(EVEN) / 1000
    head = G[:N].sum(0)
    cost = (
        0.2 * (np.outer(odd, odd) + np.outer(even, even))
        - np.outer(odd, even)
        - np.outer(even, odd)
    )
    charge = 0.0003 * E + 0.004 * head
    matrix_row(charge, 0, cost)
    matrix_row(d**n @ U + charge, value(d), cost)
    for g in G[:N]:
        add(1.07 * g - head + 0.0003 * E, 0)
    for i in range(N):
        for j in range(i):
            add(16.002 * (G[i] + G[j]) - 16 * head + 0.0003 * E, 0)
    solve("interlaced")

    # CR2 on the full radial head. The normalized Gamma(1/2) Gram
    # follows by expanding ordinary Laguerres in parameter -1/2.
    from scipy.linalg import toeplitz

    b = np.array([comb(2 * j, j) / 4**j for j in range(161)])
    change = toeplitz(np.r_[1.0, np.zeros(159)], b[:160]).T
    cov = (change * b[1:]) @ change.T
    matrix_row(U[0], T[0], 3 / (2 * pi**2) * np.linalg.inv(cov))
    solve("interlaced plus CR2")

    import json
    from fractions import Fraction
    from pathlib import Path

    path = Path(__file__).with_name("three_cell_sharp_angular_diagonal.json")
    (direction,) = [
        item["direction"]
        for item in json.loads(path.read_text())["point_rank_one"]
        if Fraction(item["rate"]) == Fraction(9, 10)
    ]
    phi = np.zeros(160)
    phi[:48] = np.array(direction) * 0.9 ** np.arange(1, 49) / 2**24
    matrix_row(a**n @ U, value(a), 0.0015 * np.outer(phi, phi))
    solve("interlaced plus CR2 and MS1")
    # Separate signed polynomial tests on each of the two fundamental harmonics.
    from scipy.special import eval_genlaguerre, roots_genlaguerre

    for m in [1, 2]:
        A0 = U[m - 1] - (G[0] if m == 2 else 0)
        t, gw = roots_genlaguerre(240, m / 2)
        gw /= gw.sum()
        for j in range(1, 51):
            L = eval_genlaguerre(j, m, t)
            # absolute costs for a grid of signed tests
            c = np.geomspace(0.0001, 1, 201)
            cost = gw @ np.abs(1 - L[:, None] * c)
            norm = comb(j + m, m)
            A = U[2 * j + m - 1] - (G[j] if m == 2 else 0)
            for rho in [0.92, 0.95, 0.975, 0.99, 0.995, 0.998, 0.999, 0.9998]:
                C = (rho - cost) / c
                k = C.argmax()
                if C[k] > 0:
                    slope = C[k] / (norm * rho * c[k])
                    add(slope * A0 - A, T[m - 1] * (slope * rho * rho - C[k] ** 2 / norm))
        solve("angular " + str(m))
    # Charged second-harmonic loss, with a square-root split at t=c^2.
    for c in np.arange(2, 5.1, 0.1):
        alpha = np.sqrt(3) / 2
        slope = alpha * c / 0.269
        remainder = 2 * alpha / 3 * (c * c + 1) * np.exp(-c * c)
        add(slope * U[0] + G[0] - U[1], slope * T[0] - T[1] + remainder)
    return solve("shared second loss")


if __name__ == "__main__":
    run()
