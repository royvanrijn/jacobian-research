"""Floating-point controls for the aligned-arc diagonal–variance comparison."""
import json
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction

import numpy as np

from scan_three_cell_aligned_arc_objective import (
    HERE, Objective, log_ratio, make_feasible, matrices, optimize,
)



from scipy.special import eval_laguerre, gammainc, gammaincc


def head(rate, edges, degree_limit, harmonic_limit):
    """Integrate the polar-degree head on a mesh in survival coordinates."""
    d = 1 - rate**2
    degree = np.arange(degree_limit + 1)
    weights = d * rate**degree
    gamma_shape = (1 + degree / 2)[:, None]
    radial_edges = np.r_[-np.log(edges[:-1]) / d, np.inf][None, :]
    cdf = gammainc(gamma_shape, radial_edges)
    survival = gammaincc(gamma_shape, radial_edges)
    masses = np.where(cdf[:, 1:] < .5, np.diff(cdf), -np.diff(survival))
    blocks = []
    for m in range(harmonic_limit + 1):
        n = degree[m::2]
        coeff = weights[n] * np.exp(log_ratio(n, m))
        if m:
            coeff *= 2 / (np.pi * m)**2
        blocks.append((masses[n].T * coeff) @ masses[n])
    return np.array(blocks)


def angular_variance_model(base, retained):
    """Keep retained pairings and put discarded angular pairings on the diagonal."""
    model = retained.copy()
    ix = np.diag_indices(model.shape[1])
    model[(slice(1, None), *ix)] += (base[1:] - retained[1:]).sum(axis=2)
    return model


def weighted_radial_head(rate, edges, order, weighted=True):
    """Use the direction of DV5, or its unweighted control."""
    t = -np.log(edges[:-1])
    moment = []
    for j in range(1, order + 1):
        primitive = edges[:-1] * (eval_laguerre(j - 1, t) - eval_laguerre(j, t))
        moment.append(np.diff(np.r_[primitive, 0.]))
    moment = np.asarray(moment)
    tail = rate**(2 * (order + 1))
    if weighted:
        t = np.r_[t, np.inf]
        w = (np.sqrt(np.pi) / 2 * np.diff(gammainc(1.5, np.minimum(t, 1)))
             - np.diff(np.exp(-np.maximum(t, 1))))
        tail *= 1 + 1 / (1 - rate**2)
    else:
        w = -np.diff(edges)
    return (moment.T * rate**(2 * np.arange(1, order + 1))) @ moment + np.diag(tail * w)


def mesh_curvature(rate):
    edges = np.array(sorted({j / 24 for j in range(25)}
                            | {1 - 2.**(-j) for j in range(5, 16)}, reverse=True))
    weights = -np.diff(edges)
    base, _ = matrices(rate, edges)
    retained = head(rate, edges, 8, len(base) - 1)
    model = angular_variance_model(base, retained)
    model[0] = weighted_radial_head(rate, edges, 12)
    weighted = Objective(model, weights).leading_balanced_direction()[0]
    model[0] = weighted_radial_head(rate, edges, 6, weighted=False)
    unweighted = Objective(model, weights).leading_balanced_direction()[0]
    return weighted, unweighted


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    witnesses = json.loads((HERE / "three_cell_compatible_polar_inputs.json").read_text())["witnesses"]
    edges = np.array(sorted({Fraction(edge) for w in witnesses for edge in w["survival"]}
                            | {Fraction(k, 24) for k in range(25)}
                            | {Fraction(1, 2**k) for k in range(3, 25)},
                            reverse=True), dtype=float)
    weights = -np.diff(edges)
    survival = (edges[:-1] + edges[1:]) / 2
    pure = np.array([2/3, -1/3, -1/3])
    controls = [make_feasible((survival < cutoff)[:, None] * pure, weights)
                for cutoff in [.01, .001, 2**-13, 2**-20]]
    results = []
    for rate in [.8, .82, .85]:
        base_kernels, tail = matrices(rate, edges)
        base = Objective(base_kernels, weights)
        _, direction = base.leading_balanced_direction()
        starts = [make_feasible(.3 * direction[:, None] * np.array([-1., .5, .5]), weights),
                  *controls[:2]]
        kept = head(rate, edges, 8, len(base_kernels) - 1)
        comparison = []
        for full_zero in [False, True]:
            model = angular_variance_model(base_kernels, kept)
            if full_zero:
                model[0] = base_kernels[0]
            else:
                model[0] += np.diag((base_kernels[0] - kept[0]).sum(axis=1))
            objective = Objective(model, weights)
            fixed = [objective.gain_and_gradient(z)[0] for z in controls]
            trials = []
            for start in starts:
                value, profile, success, steps = optimize(objective, start, 36)
                initial = objective.gain_and_gradient(start)[0]
                if initial > value:
                    value, profile = initial, start
                trials.append(dict(bound=value, exact_head=base.gain_and_gradient(profile)[0],
                                   success=success, steps=steps, displacement=profile.tolist()))
            best = max(0., *fixed, *(row["bound"] for row in trials))
            comparison.append(dict(full_radial=full_zero, best=best,
                                   fixed_controls=fixed, trials=trials))
            print(f"{rate:.2f} full_radial={full_zero}: best={best:+.9g}", flush=True)
        weighted, unweighted = mesh_curvature(rate)
        print(f"{rate:.2f} curvature weighted={weighted:+.9g} "
              f"unweighted={unweighted:+.9g}", flush=True)
        results.append(dict(rate=rate, expansion_tail=tail, models=comparison,
                            weighted_curvature=weighted, unweighted_curvature=unweighted))
    if args.receipt:
        args.receipt.write_text(json.dumps(dict(survival=edges.tolist(), results=results)) + "\n")


if __name__ == "__main__":
    main()
