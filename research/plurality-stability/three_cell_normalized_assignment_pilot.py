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

