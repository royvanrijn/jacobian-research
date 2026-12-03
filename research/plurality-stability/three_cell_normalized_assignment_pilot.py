#!/usr/bin/env python3
"""Numerical 12-panel polar-grid pilot for exact-coordinate support ascent."""

from itertools import combinations
from math import log, pi

import numpy as np
from scipy.special import roots_legendre

import three_cell_exact_kernel_core_pilot as kernel_pilot


def assignments():
    all_panels = set(range(12))
    for a in combinations(range(12), 4):
        for b in combinations(sorted(all_panels.difference(a)), 4):
            labels = np.full(12, 2)
            labels[list(a)] = 0
            labels[list(b)] = 1
            yield labels


def gauge(partition, reference, n):
    nodes, weights = roots_legendre(n)
    cut = np.sqrt(2*log(2))
    masses = []
    for left, right in ((0, cut), (cut, np.sqrt(56))):
        x = (nodes+1)*(right-left)/2+left
        masses.append(np.dot(weights, x**2*np.exp(-x**2/2))*(right-left)/2)
    angles = 2*pi*(np.arange(6)+.5)/6
    tangents = np.column_stack((np.cos(angles), np.sin(angles)))
    panel_mean = (np.array(masses)[:, None, None]*
                  tangents[None, :, :]).reshape(-1, 2)/(2*pi)
    cross = np.einsum("pi,pa,fqi,qb->fab", reference, panel_mean, partition, panel_mean)
    return ((np.abs(cross[:, 0, 1]-cross[:, 1, 0])<1e-13)
            & (np.linalg.eigvalsh(cross)[:, 0]>-1e-13))


def ascend(first, losses, vectors):
    index = first
    for step in range(64):
        v = vectors[index]
        norm = np.linalg.norm(v)
        penalty = norm/(2*losses[index])
        scores = vectors @ (v/norm)-penalty*losses
        nxt = np.argmax(scores)
        if scores[nxt]-scores[index] < 1e-13:
            return index, step
        index = nxt
    return index, 64


def max_price_cycle(scores, assignment):
    caps = np.zeros((len(assignment), 3, 3))
    for source in range(3):
        assigned = assignment[:, :, source] == 1
        for target in range(3):
            excess = scores[:, :, target] - scores[:, :, source]
            caps[:, source, target] = np.max(np.where(assigned, excess, -np.inf), axis=1)
    cycles = [
        ((0, 1), (1, 0)),
        ((1, 2), (2, 1)),
        ((2, 0), (0, 2)),
        ((0, 1), (1, 2), (2, 0)),
        ((0, 2), (2, 1), (1, 0)),
    ]
    return [(len(cycle), sum(caps[:, i, j] for i, j in cycle)) for cycle in cycles]


def panel_winner_price_defect(kernel, partition):
    # All panels have mass 1/12. Each directed edge takes the largest
    # average competing-label score excess on a source-label panel.
    scores = 12 * np.einsum("pq,fqi->fpi", kernel, partition)
    return np.max([
        np.maximum(gain, 0)**2 / (24 * length)
        for length, gain in max_price_cycle(scores, partition)
    ], axis=0)


def interior_score_probes(rate, partition, n):
    # Evaluate the Gaussian probability of each colored panel at probes
    # close to both sides of annular and angular panel boundaries.
    split = np.sqrt(2 * log(2))
    nx, nw = roots_legendre(n)
    fractions = np.array([0.025, 0.15, 0.5, 0.85, 0.975])
    angles = np.arange(6) * (pi / 3)
    points, panel_labels = [], []
    for annulus, (lo_r, hi_r) in enumerate(((0, split), (split, 3.4))):
        for sector, lo_a in enumerate(angles):
            probe_r = lo_r + (hi_r - lo_r) * fractions
            probe_a = lo_a + (pi / 3) * fractions
            points.extend(np.stack(np.broadcast_arrays(
                probe_r[:, None] * np.cos(probe_a),
                probe_r[:, None] * np.sin(probe_a),
            ), axis=-1).reshape(-1, 2))
            panel_labels.extend([6 * annulus + sector] * len(fractions)**2)
    points = np.array(points)
    mean = rate * points
    variance = 1 - rate**2
    table = np.empty((len(points), 12))
    for annulus, (lo_r, hi_r) in enumerate(((0, split), (split, 9.0))):
        radial = lo_r + (hi_r - lo_r) * (nx + 1) / 2
        radial_weight = nw * (hi_r - lo_r) * radial / 2
        for sector, lo_a in enumerate(angles):
            angular = lo_a + (pi / 6) * (nx + 1)
            angular_weight = nw * (pi / 6)
            sample = np.stack(np.broadcast_arrays(
                radial[:, None] * np.cos(angular),
                radial[:, None] * np.sin(angular),
            ), axis=-1).reshape(-1, 2)
            weight = np.outer(radial_weight, angular_weight).ravel()
            distance = (np.sum(mean**2, axis=1)[:, None]
                        + np.sum(sample**2, axis=1) - 2 * mean @ sample.T)
            density = np.exp(-distance / (2 * variance)) / (2 * pi * variance)
            table[:, 6 * annulus + sector] = density @ weight
    assert np.max(np.abs(np.sum(table, axis=1) - 1)) < 1e-10
    scores = np.einsum("pq,fqi->fpi", table, partition)
    return np.max([gain for _, gain in max_price_cycle(scores, partition[:, panel_labels])], axis=0)


def check(rate, transfers, reference, n):
    kernel_pilot.ANNULI = 2
    kernel_pilot.SECTORS = 6
    kernel = kernel_pilot.integrated_kernel(rate, n)
    eigenvalues, orthogonal = np.linalg.eigh(kernel)
    assert np.min(eigenvalues) > 0
    root = orthogonal*np.sqrt(eigenvalues)
    losses = -np.einsum("fpi,pq,qi->f", transfers, kernel, reference)
    vectors = np.einsum("fpi,pa->fia", transfers, root).reshape(len(losses), -1)
    assert np.min(losses) > 0
    ratios = np.sum(vectors**2, axis=1)/losses
    idx = np.argmax(ratios)
    best = ratios[idx]
    rng = np.random.default_rng(42)
    trials = [ascend(j, losses, vectors) for j in rng.integers(len(losses), size=64)]
    recovered = sum(abs(ratios[j]-best)<1e-12 for j, _ in trials)
    distinct = len(set(round(ratios[j],10) for j, _ in trials))
    print("rate", rate, "max Q/L", best, "loss", losses[idx], "price",
          np.linalg.norm(vectors[idx])/(2*losses[idx]),
          "support ascent recovered", recovered, "/64 with", distinct, "terminal values")
    defect = panel_winner_price_defect(kernel, transfers + reference)
    remaining = defect < 1e-14
    print(
        "panel price witnesses", len(defect) - np.count_nonzero(remaining),
        "of", len(defect), "tested",
        "largest surviving Q/L", max(ratios[remaining], default=float("nan")),
        "unconstrained maximum's penalty floor", defect[idx],
    )
    probe_cycles = interior_score_probes(rate, transfers + reference, n)
    probe_survivors = probe_cycles < 1e-9
    print(
        "interior score-cycle witnesses", len(defect) - np.count_nonzero(probe_survivors),
        "of", len(defect), "tested",
        "largest surviving Q/L", max(ratios[probe_survivors], default=float("nan")),
        "unconstrained maximum's cycle sum", probe_cycles[idx],
    )




def main():
    n = 64
    labels = np.array(list(assignments()))
    partition = np.eye(3)[labels]
    ref_labels = np.arange(12)%6//2
    reference = np.eye(3)[ref_labels]
    good = gauge(partition, reference, n) & np.any(labels!=ref_labels, axis=1)
    transfers = partition[good] - reference
    print(len(labels), "balanced colorings, of which", len(transfers), "gauge-aligned non-simplex")
    for rate in (.90,.95):
        check(rate, transfers, reference, n)


if __name__ == "__main__":
    main()
