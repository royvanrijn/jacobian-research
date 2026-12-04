"""Bounded floating-point search of the exact aligned-arc expansion (JR8)."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, null_space
from scipy.optimize import LinearConstraint, minimize
from scipy.special import gammainc, gammaincc, gammaln

HERE = Path(__file__).resolve().parent
CENTER = 1 / 3
RATES = (.788, .85, .90, .94, .95, .96, .963, .965, .97, .98)
TOLERANCE = 2e-12


def log_ratio(degree, harmonic):
    return (2 * gammaln(1 + degree / 2)
            - gammaln(1 + (degree - harmonic) / 2)
            - gammaln(1 + (degree + harmonic) / 2))


def matrices(rate, edges):
    """Use the factorial bound for the omitted radial and angular tails."""
    d = 1 - rate**2
    degree_limit = int(np.ceil(np.log(TOLERANCE / (1 + rate)) / np.log(rate)))
    degree = np.arange(degree_limit + 1)
    weights = d * rate**degree
    radial_tail = (1 + rate) * rate**(degree_limit + 1)
    for harmonic_limit in range(8, degree_limit + 2, 4):
        first_omitted = harmonic_limit + 1 + (degree - harmonic_limit - 1) % 2
        eligible = first_omitted <= degree
        angular_tail = np.sum(weights[eligible] * np.exp(
            log_ratio(degree[eligible], first_omitted[eligible])))
        if angular_tail <= TOLERANCE:
            break

    gamma_shape = (1 + degree / 2)[:, None]
    radial_edges = np.r_[-np.log(edges[:-1]) / d, np.inf][None, :]
    cdf = gammainc(gamma_shape, radial_edges)
    survival = gammaincc(gamma_shape, radial_edges)
    gamma_mass = np.where(cdf[:, 1:] < .5, np.diff(cdf), -np.diff(survival))
    kernels = []
    for harmonic in range(min(harmonic_limit, degree_limit) + 1):
        n = degree[harmonic::2]
        coefficient = weights[n] * np.exp(log_ratio(n, harmonic))
        if harmonic:
            coefficient *= 2 / (np.pi * harmonic)**2
        kernels.append((gamma_mass[n].T * coefficient) @ gamma_mass[n])
    return np.array(kernels), float(radial_tail + angular_tail)


class Objective:
    def __init__(self, kernels, weights):
        self.kernels = kernels
        self.weights = weights
        self.frequency = np.pi * np.arange(1, len(kernels))[:, None, None]
        self.sine = np.sin(self.frequency * CENTER)
        self.cosine = np.cos(self.frequency * CENTER)
        self.row_sums = np.sum(kernels, axis=2)
        self.action_at_center = self.row_sums[1:, :, None] * self.sine

    def gain_and_gradient(self, displacement):
        """Return the head gain with its vanishing linear term removed."""
        phase = self.frequency * displacement[None, :, :]
        change = (2 * np.sin(phase / 2)
                  * np.cos(self.frequency * CENTER + phase / 2))
        nonlinear = (self.cosine * (np.sin(phase) - phase)
                     - 2 * self.sine * np.sin(phase / 2)**2)
        angular_action = self.kernels[1:] @ change
        radial_action = self.kernels[0] @ displacement
        gain = (np.sum(displacement * radial_action)
                + np.sum(change * angular_action)
                + 2 * np.sum(self.action_at_center * nonlinear))
        gradient = 2 * (radial_action + np.sum(
            self.frequency * (
                angular_action * np.cos(self.frequency * CENTER + phase)
                + self.action_at_center * (
                    -2 * self.cosine * np.sin(phase / 2)**2
                    - self.sine * np.sin(phase))), axis=0))
        return float(gain), gradient

    def simplex_head(self):
        return 3 * (CENTER**2 * np.sum(self.row_sums[0])
                    + np.sum(self.sine**2 * self.row_sums[1:, :, None]))

    def leading_balanced_direction(self):
        squared_frequency = self.frequency[:, 0, 0]**2
        curvature = self.kernels[0] + np.einsum(
            "m,mjk->jk", squared_frequency * self.cosine[:, 0, 0]**2,
            self.kernels[1:])
        curvature -= np.diag((squared_frequency * self.sine[:, 0, 0]**2)
                             @ self.row_sums[1:])
        root = np.sqrt(self.weights)
        basis = null_space(root[None, :])
        whitened = basis / root[:, None]
        centered = whitened.T @ curvature @ whitened
        value, vector = eigh(centered, subset_by_index=[len(centered) - 1] * 2)
        direction = whitened @ vector[:, -1]
        return float(value[0]), direction / np.max(np.abs(direction))


def step_displacement(witness, edges):
    locations = [-float(Fraction(x)) for x in witness["survival"]]
    widths = [float(Fraction(x)) for x in witness["displacement"]]
    midpoint = -(edges[:-1] + edges[1:]) / 2
    shift = np.array(widths)[np.searchsorted(locations, midpoint) - 1]
    return np.column_stack((shift, -shift, np.zeros(len(shift))))


def make_feasible(displacement, weights):
    displacement = displacement - np.mean(displacement, axis=1, keepdims=True)
    displacement -= weights @ displacement
    return displacement * min(1., CENTER / max(CENTER, -np.min(displacement)))


def optimize(objective, start, maxiter):
    weights = objective.weights
    count = len(weights)
    # Eliminate the third label exactly. Two quotas and row nonnegativity remain.
    row_sums = np.repeat(np.eye(count), 2, axis=1)
    root = np.sqrt(weights)
    quotas = np.kron(root[None, :], np.eye(2))
    constraint = [LinearConstraint(quotas, 0, 0),
                  LinearConstraint(row_sums, -np.inf, CENTER * root)]

    def minimize_gain(data):
        first_two = data.reshape(count, 2) / root[:, None]
        displacement = np.column_stack((first_two, -first_two.sum(axis=1)))
        gain, gradient = objective.gain_and_gradient(displacement)
        return -gain, (-(gradient[:, :2] - gradient[:, 2, None]) / root[:, None]).ravel()

    result = minimize(minimize_gain, (start[:, :2] * root[:, None]).ravel(), jac=True,
                      method="SLSQP", constraints=constraint,
                      bounds=[(-CENTER * r, 2 * CENTER * r) for r in np.repeat(root, 2)],
                      options={"ftol": 1e-14, "maxiter": maxiter})
    first_two = result.x.reshape(count, 2) / root[:, None]
    displacement = np.column_stack((first_two, -first_two.sum(axis=1)))
    # Rebalance roundoff before using the trial as a warm start.
    displacement = make_feasible(displacement, weights)
    gain = objective.gain_and_gradient(displacement)[0]
    return gain, displacement, bool(result.success), int(result.nit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--maxiter", type=int, default=100)
    parser.add_argument("--inputs", type=Path,
                        default=HERE / "three_cell_compatible_polar_inputs.json")
    args = parser.parse_args()
    witnesses = json.loads(args.inputs.read_text())["witnesses"]
    edges = np.array(sorted({Fraction(edge) for w in witnesses for edge in w["survival"]}
                            | {Fraction(k, 24) for k in range(25)}, reverse=True),
                     dtype=float)
    weights = -np.diff(edges)
    controls = [step_displacement(w, edges) for w in witnesses]
    fixed_direction = np.array([1., -1., 0.])
    equal_pair_direction = np.array([-1., .5, .5])
    results = []
    warm = np.zeros_like(controls[0])
    rng = np.random.default_rng(20261204)
    random_start = make_feasible(rng.dirichlet([.25] * 3, len(weights)) - CENTER,
                                 weights)

    for rate in reversed(RATES):
        kernels, tail = matrices(rate, edges)
        objective = Objective(kernels, weights)
        simplex = CENTER + 3 * (np.arccos(-rate)**2 - np.arccos(rate / 2)**2) / (4 * np.pi**2)
        head_error = simplex - objective.simplex_head()
        if not -3e-13 <= head_error <= tail + 3e-13:
            raise RuntimeError(f"Simplex control failed at {rate}: {head_error}")
        curvature, direction = objective.leading_balanced_direction()
        starts = {
            "control97": controls[0], "control98": controls[1], "warm": warm,
            "eigen": .20 * direction[:, None] * fixed_direction,
            "eigen_unequal": .20 * direction[:, None] * equal_pair_direction,
            "random": random_start,
        }
        best_gain = 0.
        best = np.zeros_like(warm)
        trials = []
        for name, start in starts.items():
            start_gain = objective.gain_and_gradient(start)[0]
            if name == "warm" and not np.any(start):
                continue
            gain, candidate, success, iterations = optimize(objective, start, args.maxiter)
            if start_gain > best_gain:
                best_gain, best = start_gain, start
            if gain > best_gain:
                best_gain, best = gain, candidate
            trials.append({"seed": name, "initial_gain": start_gain, "final_gain": gain,
                           "success": success, "iterations": iterations})
        warm = best if best_gain > 3e-13 else np.zeros_like(best)
        entry = {"rate": rate, "tail_bound": tail, "simplex_head_error": head_error,
                 "largest_balanced_curvature": curvature, "best_gain": best_gain,
                 "best_displacement": best.tolist(), "trials": trials}
        results.append(entry)
        print(f"{rate:.3f}: curvature={curvature:+.6e} gain={best_gain:+.6e} "
              f"tail<={tail:.2e} converged={sum(t['success'] for t in trials)}/{len(trials)}",
              flush=True)
    if args.receipt:
        args.receipt.write_text(json.dumps({"survival": edges.tolist(), "results": results},
                                           indent=2) + "\n")


if __name__ == "__main__":
    main()
