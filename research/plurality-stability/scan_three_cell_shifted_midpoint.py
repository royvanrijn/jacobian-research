"""Floating-point test of shifted polar midpoint reserves."""
import json
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
from scipy.special import gammaincc, gammaln, roots_legendre

from scan_three_cell_aligned_arc_objective import (
    Objective, make_feasible, matrices, optimize,
)

HERE = Path(__file__).resolve().parent


class ShiftedMidpoint:
    def __init__(self, rate, edges, link_order, hinge_pieces, *, fixed_clips=False):
        kernels, _ = matrices(rate, edges)
        self.weights = -np.diff(edges)
        self.aligned = Objective(kernels, self.weights)
        self.kernels = kernels
        harmonics = np.arange(1, len(kernels))
        factors = 12*(harmonics % 2 == 1) - 13.5*(harmonics % 3 != 0)
        self.midpoint = kernels[0] + np.einsum("m,mst->st", factors, kernels[1:])
        self.midpoint_row = self.midpoint.sum(axis=1)
        self.hinge_pieces = hinge_pieces
        self.fixed_clips = fixed_clips

        nodes, weights = roots_legendre(64)
        self.u = (nodes+1)/4
        self.quadrature = weights/4
        self.reserve = cap_matrices(rate, edges, self.u, link_order)
        self.reserve_row = self.reserve.sum(axis=2)
        reference = np.minimum(self.u, 1-2*self.u)
        self.reserve_midpoint = 12*np.einsum(
            "l,l,lst->st", self.quadrature, reference, self.reserve)
        self.reserve_midpoint_row = self.reserve_midpoint.sum(axis=1)
        self.reserve_constant = 6*np.einsum(
            "l,l,lst->", self.quadrature, np.maximum(0, self.u-1/3), self.reserve)

    def gain_and_gradient(self, z):
        difference = z[:, None, :] - z[None, :, :]
        midpoint = .5*(z[:, None, :] + z[None, :, :])
        midpoint_cost = self.midpoint - self.reserve_midpoint
        value = (np.einsum("st,sti,sti->", midpoint_cost, midpoint, midpoint)
                 - np.einsum("st,sti,sti->", self.kernels[0], difference, difference)/4
                 - self.reserve_constant)
        grad = ((self.midpoint_row-self.reserve_midpoint_row)[:, None]*z
                + midpoint_cost@z
                - np.einsum("st,sti->ti", self.kernels[0], difference))
        for m, kernel in enumerate(self.kernels[1:], 1):
            angle = m*np.pi*difference
            value -= .5*np.einsum("st,sti->", kernel, 1-np.cos(angle))
            grad -= m*np.pi*np.einsum("st,sti->ti", kernel, np.sin(angle))

        p = z+1/3
        for u, weight, kernel, row in zip(
                self.u, self.quadrature, self.reserve, self.reserve_row, strict=True):
            for oriented in (p, 1-p):
                y = u-oriented
                sign = 1 if oriented is p else -1
                value += 2*weight*np.sum(row[:, None]*np.maximum(y, 0))
                grad -= sign*2*weight*row[:, None]*(y > 0)

                step = (.5 if self.fixed_clips else u)/self.hinge_pieces
                for piece in range(self.hinge_pieces):
                    lo, hi = piece*step, (piece+1)*step
                    below = np.clip(y-lo, 0, step)
                    above = np.clip(-y-lo, 0, step)
                    cost = 2*weight/step
                    value -= cost*np.sum(below*(kernel@above))
                    grad += sign*cost*(
                        ((lo < y) & (y < hi))*(kernel@above)
                        - ((lo < -y) & (-y < hi))*(kernel@below))
        return float(value), grad


def cap_matrices(rate, edges, angular_points, link_order):
    """Expand at cosine -1 and retain powers of the squared radial difference."""
    variance = 1-rate**2
    scale = 1-rate
    rate_adjusted = 2*rate/(1+rate)
    degree = np.arange(int(np.ceil(np.log(1e-14)/np.log(rate_adjusted)))+1)
    shape = 1+degree/2
    coefficient = scale**2/variance*np.exp(
        degree*np.log(2*rate_adjusted) + 2*gammaln(shape) - gammaln(degree+1))
    breaks = np.r_[-np.log(edges[:-1]), np.inf]
    masses = []
    for power in range(2*link_order+1):
        tilted = shape+power/2
        moment = scale**(power/2)*np.exp(gammaln(tilted)-gammaln(shape))
        masses.append(-np.diff(gammaincc(tilted[:, None], breaks[None, :]/scale), axis=1)
                      * moment[:, None])

    kernels = []
    for u in angular_points:
        factors = coefficient*np.cos(np.pi*u)**(2*degree)
        factors[:2] = 0
        total = (masses[0].T*factors)@masses[0]
        multiplier = 1.
        for order in range(1, link_order+1):
            multiplier *= (rate/variance)/order
            total += multiplier*sum(
                (-1)**j*comb(2*order, j)*(masses[j].T*factors)@masses[2*order-j]
                for j in range(2*order+1))
        kernels.append(total)
    return np.asarray(kernels)


def main():
    trial = json.loads((HERE/"three_cell_shifted_midpoint_trial.json").read_text())
    width_numerators = np.asarray(trial["widths"], dtype=np.int64)
    denominator = trial["denominator"]
    panels = trial["panel_count"]
    assert width_numerators.shape == (panels, 3) and np.all(width_numerators >= 0)
    assert np.all(width_numerators.sum(axis=1) == denominator)
    assert np.all(3*width_numerators.sum(axis=0) == panels*denominator)
    displacement = width_numerators/denominator-1/3
    rate = float(Fraction(trial["rate"]))
    edges = np.linspace(1., 0., panels+1)

    base = ShiftedMidpoint(rate, edges, 2, 1)
    refined = ShiftedMidpoint(rate, edges, 6, 3)
    print("Fixed balanced profile")
    print("Aligned gain", base.aligned.gain_and_gradient(displacement)[0])
    print("Order two, one hinge piece", base.gain_and_gradient(displacement)[0])
    print("Order six, three hinge pieces", refined.gain_and_gradient(displacement)[0])

    for order in (2, 6):
        fixed = ShiftedMidpoint(rate, edges, order, 10, fixed_clips=True)
        print(f"Order {order}, ten fixed hinge pieces", fixed.gain_and_gradient(displacement)[0])

    rng = np.random.default_rng(4118)
    pure = np.eye(3)[np.arange(panels)//(panels//3)]-1/3
    starts = (displacement, np.roll(displacement, 7, axis=0), pure,
              make_feasible(rng.dirichlet([.25]*3, panels)-1/3, base.weights))
    for k, start in enumerate(starts, 1):
        value, _, success, steps = optimize(refined, start, 170)
        print(f"Refined start {k}: {value:+.12g}, success={success}, steps={steps}")


if __name__ == "__main__":
    main()
