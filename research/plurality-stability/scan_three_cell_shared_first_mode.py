"""Bounded search with a shared first-mode correction on equal-pair profiles."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, minimize
from scipy.special import gammainc

from scan_three_cell_aligned_arc_objective import CENTER, Objective, matrices

HERE = Path(__file__).resolve().parent
LABEL_DIRECTION = np.array([1., -.5, -.5])
HALF_PI = np.pi / 2


def shared_angles(theta, weighted_beta):
    """Solve the one-dimensional stationarity equation for the rank-one term."""
    high = float(np.max(theta))

    def slope(angle):
        clipped = np.minimum(theta, angle)
        return weighted_beta @ (3 * np.sin(clipped) * np.cos(angle)
                                - np.cos(clipped) * np.sin(angle))

    if slope(high) >= 0:
        return theta
    low = 0.
    for _ in range(32):
        midpoint = (low + high) / 2
        if slope(midpoint) > 0:
            low = midpoint
        else:
            high = midpoint
    return np.minimum(theta, (low + high) / 2)


class SharedFirstModeObjective:
    def __init__(self, rate, edges):
        self.weights = -np.diff(edges)
        t = -np.log(edges[:-1])
        self.mass = np.diff(np.r_[gammainc(1.5, t / (1 - rate)), 1.])
        self.constant = np.pi * rate * (1 - rate) / (2 * (1 + rate)**2)
        roots = np.sqrt(t)
        i, j = np.triu_indices(len(t), 1)
        keep = (self.mass[i] > 0) & (self.mass[j] > 0)
        self.i, self.j = i[keep], j[keep]
        separation = np.maximum(0, roots[self.j] - roots[self.i + 1])
        # Only the excess beyond the rank-one minorant enters the pair terms.
        self.residual = (2 * self.constant * self.mass[self.i] * self.mass[self.j]
                         * np.expm1(rate / (1 - rate**2) * separation**2))
        kernels, self.tail = matrices(rate, edges)
        self.aligned = Objective(kernels, self.weights)

    def gain(self, x):
        aligned, gradient = self.aligned.gain_and_gradient(
            (x - CENTER)[:, None] * LABEL_DIRECTION)
        loss, loss_gradient = self.loss(x)
        return aligned - loss, gradient @ LABEL_DIRECTION - loss_gradient, aligned, loss

    def loss(self, x):
        theta = HALF_PI * x
        sine, cosine = np.sin(theta), np.cos(theta)
        weighted_beta = self.mass * cosine / np.pi
        alpha = shared_angles(theta, weighted_beta)
        sa, ca = np.sin(alpha), np.cos(alpha)
        clamped_to_width = theta == alpha
        b, a0 = np.sum(weighted_beta), weighted_beta @ sine
        a, c = weighted_beta @ sa, weighted_beta @ ca
        loss = self.constant * (4*a0*a0 + 2*b*b - 6*a*a - 2*c*c)
        derivative = self.constant * self.mass * (
            4*a0*np.cos(np.pi*x) - 2*b*sine
            + 6*a*(sine*sa - cosine*ca*clamped_to_width)
            + 2*c*(sine*ca + cosine*sa*clamped_to_width))

        i, j = self.i, self.j
        si, sj, ci, cj = sine[i], sine[j], cosine[i], cosine[j]
        min_i = x[i] <= x[j]
        sm, cm = np.where(min_i, si, sj), np.where(min_i, ci, cj)
        sl, cl = np.where(min_i, sj, si), np.where(min_i, cj, ci)
        use_second = 3*sm*cl < sl*cm
        root = np.sqrt(1 + 8*sm*sm)
        factor = np.where(use_second, 2*si*sj - 8*sm*sm/(root + 1),
                          2*np.sin((theta[i] - theta[j])/2)**2)
        slope_i = np.where(use_second, 2*ci*sj - np.where(min_i, 8*sm*cm/root, 0),
                           np.sin(theta[i] - theta[j]))
        slope_j = np.where(use_second, 2*cj*si - np.where(min_i, 0, 8*sm*cm/root),
                           np.sin(theta[j] - theta[i]))
        p = (2/np.pi**2)*self.residual
        loss += p @ (ci*cj*factor)
        derivative += np.bincount(i, weights=HALF_PI*p*cj*(ci*slope_i - si*factor),
                                  minlength=len(x))
        derivative += np.bincount(j, weights=HALF_PI*p*ci*(cj*slope_j - sj*factor),
                                  minlength=len(x))
        return loss, derivative


def optimize(objective, start):
    scale = np.sqrt(objective.weights)

    def negative_gain(data):
        gain, derivative, *_ = objective.gain(data / scale + CENTER)
        return -gain, -derivative / scale

    result = minimize(negative_gain, scale * (start - CENTER), jac=True,
                      constraints=[LinearConstraint(scale[None, :], 0., 0.)],
                      method="SLSQP",
                      bounds=list(zip(-CENTER * scale, 2 * CENTER * scale, strict=True)),
                      options={"maxiter": 130, "ftol": 5e-14})
    x = result.x / scale + CENTER
    if (abs(objective.weights @ x - CENTER) > 5e-11
            or min(x) < -5e-11 or max(x) > 1 + 5e-11):
        raise ValueError("The reported profile is infeasible")
    return x, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    record = json.loads((HERE / "three_cell_equal_pair_aligned_inputs.json").read_text())
    edges = np.array([float(Fraction(t)) for t in record["survival"]])
    witness = np.array([float(Fraction(x)) for x in record["single_label_mass"]])
    weights = -np.diff(edges)
    random = np.random.default_rng(411).beta(.4, 1.8, len(weights))
    random -= weights @ random
    starts = {"witness": witness, "random": CENTER + random * min(
        CENTER / -min(random), (1 - CENTER) / max(random))}
    rows = []
    for rate in (.963, .98, .99, .995):
        objective = SharedFirstModeObjective(rate, edges)
        direction = np.arange(1, len(weights) + 1, dtype=float)
        direction -= weights @ direction
        direction /= np.linalg.norm(direction)
        test = .9 * witness + .1 * CENTER
        difference = (objective.gain(test + 1e-6 * direction)[0]
                      - objective.gain(test - 1e-6 * direction)[0]) / 2e-6
        if abs(objective.gain(test)[1] @ direction - difference) > 1e-9:
            raise ValueError(f"Gradient control failed at {rate}")
        for tag, start in starts.copy().items():
            initial = objective.gain(start)[0]
            x, result = optimize(objective, start)
            gain, _, aligned, loss = objective.gain(x)
            row = dict(rate=rate, start=tag, initial=initial, gain=gain, aligned=aligned,
                       loss=loss, iterations=int(result.nit), success=bool(result.success))
            print(json.dumps(row), flush=True)
            rows.append(dict(row, single_label_mass=x.tolist()))
            if tag == "witness":
                starts["warm"] = x
    if args.receipt:
        args.receipt.write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
