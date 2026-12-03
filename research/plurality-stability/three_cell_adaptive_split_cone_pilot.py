"""Floating-point adaptive-spectator experiment on the broad contact frontier."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from unittest.mock import patch

import clarabel
from flint import arb, ctx
import numpy as np
from scipy import sparse
from scipy.optimize import brentq, linear_sum_assignment
from scipy.special import ndtr, ndtri
from scipy.stats import multivariate_normal

import check_three_cell_signed_contact_signed_transfer as signed
import check_three_cell_signed_contact_coupled as frozen
from check_three_cell_signed_contact_coupled import Affine, HERMITE_DEGREES, PAIRS, arbq, constant, dot
from check_three_cell_signed_contact_parametric_cone import spectrum_model
from three_cell_signed_contact_panel_kernel import rectangular_grid
import three_cell_signed_contact_winner_transport as transport


FEASIBLE = {"Solved", "AlmostSolved"}


def midpoint(value):
    return float(value.mid()) if isinstance(value, arb) else float(value)


def evaluate(expression, primal):
    return sum(midpoint(value) * (1 if index == -1 else primal[index])
               for index, value in expression.coefficients.items())


def solve(problem, maximize=None):
    ii, jj, entries = [], [], []
    b = np.zeros(len(problem.rows()))
    for k, row in enumerate(problem.rows()):
        for j, value in row.coefficients.items():
            if j < 0:
                b[k] = midpoint(value)
            else:
                ii.append(k)
                jj.append(j)
                entries.append(-midpoint(value))
    p = problem.variables
    constraints = sparse.csc_matrix((entries, (ii, jj)), shape=(len(b), p))
    cones = [clarabel.ZeroConeT(len(problem.equalities)),
             clarabel.NonnegativeConeT(len(problem.inequalities)),
             *(clarabel.SecondOrderConeT(len(x)) for x in problem.socs)]
    settings = clarabel.DefaultSettings()
    settings.verbose, settings.max_threads, settings.time_limit = False, 1, 25.0
    objective = np.zeros(p)
    if maximize is not None:
        for index, value in maximize.coefficients.items():
            if index >= 0:
                objective[index] = -midpoint(value)
    return clarabel.DefaultSolver(sparse.csc_matrix((p, p)), objective, constraints,
                                  b, cones, settings).solve()


def signed_assembly(box, rate):
    offsets = []
    pair_rows = transport.pair_rows

    def capture_rows(problem, *args):
        offset = problem.variables
        result = pair_rows(problem, *args)
        offsets.append(offset)
        return result

    with patch.object(transport, "pair_rows", capture_rows):
        problem, grid, head, bounds, coordinates, masses, deviations, z, sizes = (
            transport.transported_model(box, SETUP, rate)
        )
    return problem, grid, head, z, offsets[0], masses, deviations


def unsigned_assembly(box, rate):
    original_rows = frozen.residual_rows
    captured, captured_heads = [], []
    original_head = frozen.head_rows

    def capture_rows(problem, z, masses, charge, pair_charge, head, *args):
        captured.extend((z, masses, pair_charge, head))
        return original_rows(problem, z, masses, charge, pair_charge, head, *args)

    def capture_head(*args):
        head, bounds = original_head(*args)
        captured_heads.append(bounds)
        return head, bounds

    data, whiten = SETUP
    with (patch.object(frozen, "residual_rows", capture_rows),
          patch.object(frozen, "head_rows", capture_head)):
        problem = spectrum_model(box, data, whiten, rate, transport.DEGREE, ())
    z, masses, pair_charge, head = captured
    offset = problem.variables
    z = transport.pair_rows(problem, head, captured_heads[0], masses, z, pair_charge, rate)
    deviations = np.array([Affine({index: arb(1)}) for index in range(masses.size, masses.size * 6)], dtype=object)
    return problem, data.grid, head, z, offset, masses, deviations.reshape((*masses.shape, 5))


def assemble(box, rate, unsigned):
    assemble_base = unsigned_assembly if unsigned else signed_assembly
    problem, grid, head, z, offset, masses, deviations = assemble_base(box, rate)
    pair = {frozenset(labels): [Affine({offset + j * (transport.DEGREE + 1) + m: arb(1)})
                               for m in range(2)]
            for j, labels in enumerate(PAIRS)}
    p_k = []
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        incident_i, incident_j = pair[frozenset((i, k))], pair[frozenset((j, k))]
        opposing = pair[frozenset((i, j))]
        degrees = [(a * 2 + b * 2 - c) * Fraction(1, 9)
                   for a, b, c in zip(incident_i, incident_j, opposing, strict=True)]
        p_k.append(constant(Fraction(1, 9)) + degrees[0] * rate + degrees[1] * rate**2
                   + sum(z[:, k, k]))
    rate_powers = np.array([arbq(rate**m) for m in HERMITE_DEGREES], dtype=object)
    overlap = z.sum(axis=1)
    u = np.array([[constant(p_c * 2 / 3) - overlap[c, k]
                   - dot(grid.features[c, 1:] * rate_powers * p_c, head[k])
                   for k in range(3)] for c, p_c in enumerate(grid.mass)], dtype=object)
    return problem, grid, head, p_k, u, z, masses, deviations


def choose_panel_thresholds(panel_scores, probability, rate):
    c = rate / np.sqrt(1 - rate**2)
    scores = np.maximum(1e-12, panel_scores)

    def thresholds(level):
        return ndtri(np.clip(level / scores - 1, 0.5, 1)) / c

    def mass_error(level):
        return probability @ (2 * ndtr(thresholds(level)) - 1) - 1 / 3

    z = thresholds(brentq(mass_error, 0, 3))
    # Freeze the set as rational conditional masses, each with denominator 3*2^20.
    denominator = 3 * 2**20
    masses = (2 * ndtr(z) - 1) * denominator
    rounded = np.floor(masses).astype(np.int64)
    remainder = len(scores) * 2**20 - np.sum(rounded)
    assert 0 <= remainder <= len(scores)
    order = np.argsort(rounded - masses)
    rounded[order[:remainder]] += 1
    assert sum(rounded) == len(scores) * 2**20 and max(rounded) <= denominator
    return rounded / denominator


def probe_values(conditional_mass, probability, features, rate):
    z = ndtri((1 + conditional_mass) / 2)
    joint = multivariate_normal.cdf(np.column_stack((z, np.zeros_like(z))),
                                   cov=[[1, -rate], [-rate, 1]])
    origin_joint = np.arccos(rate) / (2 * np.pi)
    probe = conditional_mass + 2 * (joint - origin_joint)
    first = (probability * conditional_mass) @ features
    phi0 = 1 / np.sqrt(2 * np.pi)
    auxiliary = 2 * phi0 * (2 / 3 - probability @ np.exp(-z**2 / 2))
    return probe, first, auxiliary


def adaptive_row(p_k, u, head, cut, rate, agreement, optimum):
    probe, first, aux = cut
    delta = (constant(Fraction(1, 3)) - p_k) * (1 + agreement) - dot(probe, u)
    budget = constant(optimum - agreement / 3) - p_k * (1 + agreement) - delta * 2
    v = [constant(a) - b for a, b in zip(first, head[:2], strict=True)]
    term = [x * np.sqrt(1.5 * rate) for x in v] + [constant(aux * np.sqrt(rate / 2))]
    return budget, term


def values(expressions, primal):
    return np.array([evaluate(x, primal) for x in np.asarray(expressions).ravel()]).reshape(np.shape(expressions))


def gram_rows(problem, grid, heads, p, z, rate, primal):
    n = len(z)
    bins = int(np.sqrt(n))
    kernel_grid = rectangular_grid(bins, rate)
    probability = kernel_grid.mass
    kernel = (kernel_grid.kernel_mean * probability[None, :]
              + kernel_grid.kernel_mean.T * probability[:, None]) / 2
    head_panel = kernel_grid.features * probability[:, None]
    energy_weights = rate**np.r_[0, HERMITE_DEGREES]
    kernel -= (head_panel * energy_weights) @ head_panel.T
    eigenvalues, eigenvectors = np.linalg.eigh(kernel)
    valid = eigenvalues > 1e-10
    assert valid.sum() == n - 1
    root = eigenvectors[:, valid].T / np.sqrt(eigenvalues[valid])[:, None]
    norms = []
    for label in range(3):
        measured = [dot(row, z[:, :, label].sum(axis=1)) for row in root]
        head_terms = [x * np.sqrt(w) for x, w in zip(heads[label], energy_weights[1:], strict=True)]
        available = p[label] - constant(Fraction(1, 9))
        problem.energy([*head_terms, *measured], available, constant(1))
        norms.append(np.sum(values([*head_terms, *measured], primal)**2) - evaluate(available, primal))
    for j, k in PAIRS:
        contrast = z[:, :, j].sum(axis=1) - z[:, :, k].sum(axis=1)
        measured = [dot(row, contrast) for row in root]
        available = sum(z[:, j, j] + z[:, k, k] - z[:, j, k] - z[:, k, j])
        problem.energy(measured, available, constant(1))
        norms.append(np.sum(values(measured, primal)**2) - evaluate(available, primal))
    return max(norms)


def auxiliary_gram(mass, rate):
    low, high = ndtri((1 + mass) / 2), ndtri(1 - mass / 2)
    bounds = ((high, np.inf), (0, low))
    covariance = [[1, rate], [rate, 1]]
    result = np.empty((2, 2))
    for i, (a, b) in enumerate(bounds):
        for j, (c, d) in enumerate(bounds):
            same = multivariate_normal.cdf([b, d], cov=covariance, lower_limit=[a, c])
            opposite = multivariate_normal.cdf([b, -c], cov=covariance, lower_limit=[a, -d])
            result[i, j] = 4 * same + 2 * opposite
    return (result + result.T) / 2


def stateful_swap_margin(grid, heads, p, u, z, masses, deviations, rate, agreement, optimum, primal):
    probability = np.array([midpoint(x) for x in grid.mass])
    phi = np.array([[midpoint(x) for x in row[1:]] for row in grid.features])
    m = values(masses, primal)
    d = values(deviations, primal)
    weighted_head = values(heads, primal) * rate**np.array(HERMITE_DEGREES)
    local_residual = values(z, primal).diagonal(axis1=1, axis2=2)
    spectator_miss = 2 * m / 3 - local_residual - np.einsum("cjk,jk->cj", phi[:, None] * m[:, :, None] + d,
                                                          weighted_head)
    panel_miss = values(u, primal)
    gaps = optimum - agreement / 3 - (1 + agreement) * values(p, primal)
    density = m / probability[:, None]
    best = -float("inf")
    for mass in (0.1, 0.2, 0.3, 0.4, 0.5):
        high, low = probe_values(np.array([1 - mass, mass]), np.ones(2)/2, np.zeros((2, 2)), rate)[0]
        high = 1 + agreement - high
        auxiliary = auxiliary_gram(mass, rate)
        for k in range(3):
            # Each panel is used at most once in each of the disjoint windows.
            # Dummy rows and columns allow an unmatched panel on either side.
            src = spectator_miss[:, k, None] - np.outer(panel_miss[:, k], density[:, k])
            matrix = high * src + low * src.T
            np.fill_diagonal(matrix, 0)
            n = len(matrix)
            padded = np.zeros((2 * n, 2 * n))
            padded[:n, :n] = matrix
            rows, columns = linear_sum_assignment(padded, maximize=True)
            active = (rows < n) & (columns < n) & (rows != columns)
            take, donor = rows[active], columns[active]
            active = matrix[take, donor] > 0
            take, donor = take[active], donor[active]
            high_head = ((m[donor, k] - m[take, k]) @ phi[take] - d[take, k].sum(axis=0))
            low_head = ((m[take, k] - m[donor, k]) @ phi[donor] - d[donor, k].sum(axis=0))
            high_mass = np.sum(m[donor, k] - m[take, k])
            delta_head = np.stack((np.r_[high_mass, high_head], np.r_[-high_mass, low_head]))
            gain = np.einsum("ik,ij,jk,k->", delta_head, auxiliary, delta_head,
                             rate**np.r_[0, HERMITE_DEGREES])
            best = max(best, 2 * matrix[take, donor].sum() + gain - gaps[k])
    return float(best)


def adversarial_probe(problem, grid, heads, p, u, rate, agreement, optimum, initial, iterations):
    if not iterations:
        return None
    probability = np.array([midpoint(x) for x in grid.mass])
    features = np.array([[midpoint(x) for x in row[1:3]] for row in grid.features])
    worst = -float("inf")
    for k in range(3):
        primal = initial
        for _ in range(iterations):
            masses = choose_panel_thresholds(values(u[:, k], primal) / probability, probability, rate)
            cut = probe_values(masses, probability, features, rate)
            budget, term = adaptive_row(p[k], u[:, k], heads[k], cut, rate, agreement, optimum)
            mean = values(term, primal)
            linear_lower_bound = dot(2 * mean, term) - constant(mean @ mean) - budget
            result = solve(problem, maximize=linear_lower_bound)
            if str(result.status) not in FEASIBLE:
                break
            primal = result.x
            worst = max(worst, np.sum(values(term, primal)**2) - evaluate(budget, primal))
    return float(worst) if np.isfinite(worst) else None


def test_case(task):
    path, rate, max_rounds, unsigned, adversarial = task
    box = signed.path_box(path)
    problem, grid, heads, p, u, z, masses, deviations = assemble(box, rate, unsigned)
    t = float(rate)
    optimum = midpoint(signed.simplex_stability(rate))
    agreement = 1 - np.arccos(t) / np.pi
    probability = np.array([midpoint(x) for x in grid.mass])
    features = np.array([[midpoint(x) for x in row[1:3]] for row in grid.features])
    assert np.max(np.abs(probability - 1 / len(probability))) < 1e-12
    problem.positive(*u.ravel(), *(constant(p_c) - value for p_c, row in zip(grid.mass, u, strict=True)
                                   for value in row))
    baseline = solve(problem)
    report = {"path": path, "rate": t, "baseline": str(baseline.status)}
    if str(baseline.status) not in FEASIBLE:
        return report
    cap = (optimum - agreement / 3 - (1 - t)**2 / 10000) / (1 + agreement)
    report["initial_stability_cap_excess"] = float(values(p, baseline.x).max() - cap)
    problem.positive(*(constant(cap) - p_k for p_k in p))
    current = solve(problem)
    report["cap"] = str(current.status)
    capped = current
    retained_socs = len(problem.socs)
    report["rounds"] = []
    for _ in range(max_rounds):
        if str(current.status) not in FEASIBLE:
            break
        u_values = values(u, current.x)
        max_violation = -float("inf")
        cuts = 0
        for k in range(3):
            layer_profile = choose_panel_thresholds(u_values[:, k] / probability, probability, t)
            cut = probe_values(layer_profile, probability, features, t)
            budget, term = adaptive_row(p[k], u[:, k], heads[k], cut, t, agreement, optimum)
            violation = np.sum(values(term, current.x)**2) - evaluate(budget, current.x)
            max_violation = max(max_violation, violation)
            if violation > 1e-7:
                problem.energy(term, budget, constant(1))
                cuts += 1
        report["rounds"].append({"violation": float(max_violation), "cuts": cuts})
        if not cuts:
            break
        current = solve(problem)
        report["rounds"][-1]["status"] = str(current.status)
    if str(capped.status) in FEASIBLE:
        del problem.socs[retained_socs:]
        report["stateful_swap_margin"] = stateful_swap_margin(grid, heads, p, u, z, masses, deviations,
                                                              t, agreement, optimum, capped.x)
        report["adversarial_probe_margin"] = adversarial_probe(problem, grid, heads, p, u, t, agreement,
                                                             optimum, capped.x, adversarial)
        report["gram_violation"] = float(gram_rows(problem, grid, heads, p, z, t, capped.x))
        report["gram"] = str(solve(problem).status)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=8)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--adversarial", type=int, default=1)
    parser.add_argument("--unsigned", action="store_true", help="omit the signed spatial regression rows")
    parser.add_argument("--rates", type=Fraction, nargs="+", default=[Fraction(17, 20), Fraction(9, 10)])
    parser.add_argument("--receipt", type=Path, help="write the floating-point outputs and input identities")
    args = parser.parse_args()
    global SETUP
    ctx.prec = 100
    archive = signed.read_record(signed.RECEIPT)
    if args.unsigned:
        grid = frozen.panel_data(signed.BINS)
        whiten = frozen.checked_whitening(archive["whitening"], grid.grams)
        SETUP = grid, whiten
    else:
        _, grid, _, whiten, local, reference = signed.prepare(archive, args.workers)
        SETUP = grid, whiten, local, reference, None

    from check_three_cell_signed_contact_high_centroid_lp import high

    _, frontier = high.band_context("broad")
    paths = sorted(frontier, key=lambda x: (len(x), x))
    rng = np.random.default_rng(20261203)
    chosen = paths[:args.samples//2] + rng.choice(paths[args.samples//2:], size=args.samples-args.samples//2,
                                                   replace=False).tolist()
    tasks = [(path, rate, args.rounds, args.unsigned, args.adversarial) for path, rate in product(chosen, args.rates)]
    print(f"Testing {len(tasks)} matched cases from the broad frontier", flush=True)
    results = []
    with ProcessPoolExecutor(args.workers) as pool:
        for result in pool.map(test_case, tasks):
            print(result, flush=True)
            results.append(result)
    if args.receipt:
        original = high.original_archive("broad")
        record = {
            "scope": "Floating-point screening at point correlations on representative original-root boxes",
            "solver": f"Clarabel {clarabel.__version__}",
            "adversarial_iterations": args.adversarial,
            "maximum_probe_rounds": args.rounds,
            "unsigned": args.unsigned,
            "seed": 20261203,
            "archive_sha256": {src.name: sha256(src.read_bytes()).hexdigest()
                               for src in (original, signed.RECEIPT)},
            "results": results,
        }
        args.receipt.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
