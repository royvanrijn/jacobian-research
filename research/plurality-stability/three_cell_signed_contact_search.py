"""Floating-point price proposals for the directed signed-contact verifier.

Every proposed multiplier is dyadic. These routines can prioritize work,
but a proposal only removes a box after the independent Arb evaluation.
"""

from time import monotonic

import numpy as np


class DualProposer:
    """Reuse the discretized Gaussian cells across different moment boxes."""

    def __init__(self, grid, denominator=2**20, *, time_limit=1.0):
        _, self.masses, self.means = grid.midpoint_arrays()
        self.denominator = denominator
        self.time_limit = time_limit
        self.indices = np.arange(len(self.masses))
        self.raw_lower, self.raw_upper = self._endpoints(grid.features)
        self.mean_lower, self.mean_upper = self._endpoints(grid.mean_features)
        differing = np.arange(3)[:, None] != np.arange(3)
        lower = self.raw_lower[:, :, None, :] - self.raw_upper[:, None, :, :]
        upper = self.raw_upper[:, :, None, :] - self.raw_lower[:, None, :, :]
        # The same-label difference vanishes identically.
        self.difference_lower = np.where(differing[None, :, :, None], lower, 0)
        self.difference_upper = np.where(differing[None, :, :, None], upper, 0)

    @staticmethod
    def _endpoints(cells):
        return tuple(np.asarray([
            [[float(getattr(value, name)()) for value in row] for row in cell]
            for cell in cells
        ]) for name in ("lower", "upper"))

    def _allowed(self, masks):
        return np.asarray(masks)[:, None] & (1 << np.arange(3)) != 0

    @staticmethod
    def _numeric_inputs(coeff, rows, *, shared_penalty=True):
        matrix = np.asarray([[float(value.mid()) for value in row.coefficients] for row in rows])
        shared = None
        if shared_penalty:
            shared = next((row.weight_boxes for row in rows
                           if getattr(row, "weight_boxes", None) is not None), None)
        bounds = np.asarray([float(
            (row.fixed_bound if shared is not None and getattr(row, "fixed_bound", None) is not None
             else row.bound).upper()
        ) for row in rows])
        objective = np.asarray([float(value.mid()) for value in coeff])
        if shared is not None:
            weights = np.asarray([tuple(map(float, getattr(row, "weight_coefficients", (0, 0))))
                                  for row in rows])
            extremes = np.asarray([[float(w.lower()), float(w.upper())] for w in shared])
            shared = weights, extremes
        return matrix, bounds, objective, shared

    @staticmethod
    def _penalty(multipliers, bounds, shared):
        penalty = multipliers @ bounds
        if shared is not None:
            weights, extremes = shared
            penalty += np.max((multipliers @ weights)[:, None] * extremes, axis=1).sum()
        return penalty

    @staticmethod
    def _weight_rows(dimension, start, shared):
        weights, extremes = shared
        n_weights = len(extremes)
        epigraph = np.zeros((2 * n_weights, dimension + n_weights))
        for index, ends in enumerate(extremes):
            rows = slice(2 * index, 2 * index + 2)
            epigraph[rows, start:start + len(weights)] = ends[:, None] * weights[:, index]
            epigraph[rows, dimension + index] = -1
        return epigraph

    def _add_mass_weights(self, lhs, upper, equality, target, domains, shared, n_cells):
        if shared is None:
            return lhs, upper, equality, target, domains
        from scipy.sparse import csr_matrix, hstack, vstack

        epigraph = self._weight_rows(lhs.shape[1], n_cells, shared)
        n_weights = len(shared[1])
        lhs = vstack([hstack([lhs, csr_matrix((lhs.shape[0], n_weights))]),
                      csr_matrix(epigraph)], format="csr")
        if equality is not None:
            equality = hstack([equality, csr_matrix((equality.shape[0], n_weights))], format="csr")
        return (lhs, np.concatenate((upper, np.zeros(len(epigraph)))), equality,
                np.concatenate((target, np.ones(n_weights))), domains + [(None, None)] * n_weights)

    def _adjusted(self, objective, matrix, multipliers, prices):
        multipliers = np.asarray(multipliers, dtype=float) / self.denominator
        prices = np.asarray(prices, dtype=float) / self.denominator
        return objective + multipliers @ matrix, multipliers, prices

    @staticmethod
    def _positive_negative(direction):
        return np.maximum(direction, 0), np.minimum(direction, 0)

    def _core_costs(self, direction, prices, allowed):
        positive, negative = self._positive_negative(direction)
        averages = self.means @ direction + prices
        baseline = np.argmin(np.where(allowed, averages, np.inf), axis=1)
        raw_lo = self.raw_lower @ positive + self.raw_upper @ negative + prices
        diff_lo = self.difference_lower[self.indices, :, baseline, :]
        diff_hi = self.difference_upper[self.indices, :, baseline, :]
        mean_lo = self.mean_lower[self.indices, baseline] @ positive
        mean_hi = self.mean_upper[self.indices, baseline] @ negative
        from_baseline = (mean_lo + mean_hi)[:, None] + diff_lo @ positive + diff_hi @ negative + prices
        better_baseline = np.min(np.where(allowed, from_baseline, np.inf), axis=1)
        better_raw = np.min(np.where(allowed, raw_lo, np.inf), axis=1)
        return baseline, better_baseline > better_raw, np.maximum(better_raw, better_baseline)

    def _floors(self, direction, prices, allowed):
        baseline, use_baseline, _ = self._core_costs(direction, prices, allowed)
        switch = use_baseline[:, None, None]
        return (
            np.where(switch,
                     self.mean_lower[self.indices, baseline, None, :]
                     + self.difference_lower[self.indices, :, baseline, :],
                     self.raw_lower),
            np.where(switch,
                     self.mean_upper[self.indices, baseline, None, :]
                     + self.difference_upper[self.indices, :, baseline, :],
                     self.raw_upper),
        )

    def _cut_proposal(self, matrix, bounds, objective, allowed, floors, shared, seed, limit):
        """Generate one aggregate constraint for a cheapest labeling at a time."""
        from scipy.optimize import linprog

        n_rows, n_features = matrix.shape
        start = 1 + n_rows
        n_weights = 0 if shared is None else len(shared[1])
        target = np.concatenate(([-1], bounds, np.full(3, 1 / 3), np.full(2 * n_features, 1e-8)))
        domains = [(None, None)] + [(0, 8)] * n_rows + [(-8, 8)] * 3 + [(0, None)] * (2 * n_features)
        equality = np.column_stack((np.zeros(n_features), -matrix.T, np.zeros((n_features, 3)),
                                    np.eye(n_features), -np.eye(n_features)))
        fixed = []
        if n_weights:
            fixed.extend(self._weight_rows(len(target), 1, shared))
            equality = np.column_stack((equality, np.zeros((n_features, n_weights))))
            target = np.concatenate((target, np.ones(n_weights)))
            domains += [(None, None)] * n_weights

        low, high = floors
        direction, multipliers, prices = self._adjusted(objective, matrix, *seed)
        best = seed
        best_score = -np.inf
        positive, negative = np.maximum(direction, 0), np.maximum(-direction, 0)
        model_value = np.inf
        deadline = float("inf") if self.time_limit is None else monotonic() + self.time_limit
        for _ in range(limit):
            cell_costs = np.where(allowed, low @ positive - high @ negative + prices, np.inf)
            chosen = np.argmin(cell_costs, axis=1)
            integral = self.masses @ cell_costs[self.indices, chosen]
            score = integral - sum(prices) / 3 - self._penalty(multipliers, bounds, shared)
            if score >= best_score:
                best = (self._snap(multipliers, nonnegative=True), self._snap(prices))
                best_score = score
            if model_value - integral <= 1e-8 * (1 + abs(integral)):
                break
            row = np.zeros(len(target))
            row[0] = 1
            row[start:start + 3] = -np.bincount(chosen, self.masses, minlength=3)
            row[start + 3:start + 3 + n_features] = -self.masses @ low[self.indices, chosen]
            row[start + 3 + n_features:start + 3 + 2 * n_features] = self.masses @ high[self.indices, chosen]
            remaining = deadline - monotonic()
            if remaining <= 0:
                break
            fixed.append(row)
            options = None if self.time_limit is None else {"time_limit": remaining}
            result = linprog(target, A_ub=fixed, b_ub=np.zeros(len(fixed)), A_eq=equality,
                             b_eq=objective, bounds=domains, method="highs", options=options)
            if result.x is None:
                break
            model_value = result.x[0]
            multipliers, prices = result.x[1:start], result.x[start:start + 3]
            positive = result.x[start + 3:start + 3 + n_features]
            negative = result.x[start + 3 + n_features:start + 3 + 2 * n_features]
        return best

    def _snap(self, values, nonnegative=False):
        result = [round(value * self.denominator) for value in values]
        return [max(0, value) for value in result] if nonnegative else result

    def propose(self, coeff, rows, masks, *, robust=True, seed=None, cut_limit=None,
                shared_penalty=True):
        """Propose prices from a numerical cell model, never a proof."""
        from scipy.optimize import linprog
        from scipy.sparse import csr_matrix, hstack

        matrix, bounds, objective, shared = self._numeric_inputs(coeff, rows, shared_penalty=shared_penalty)
        allowed = self._allowed(masks)
        if not allowed.any(axis=1).all():
            return [0] * len(rows), [0, 0, 0]
        if robust:
            if seed is None:
                # Independent row intervals produce a stable initial choice of
                # baseline label, even when the shared nominal model has many
                # degenerate optimizers with large and cancelling multipliers.
                seed = self.propose(coeff, rows, masks, robust=False, cut_limit=cut_limit,
                                    shared_penalty=False)
            direction, _, prices = self._adjusted(objective, matrix, *seed)
            floors = self._floors(direction, prices, allowed)
        else:
            floors = self.means, self.means
        if cut_limit is not None:
            if seed is None:
                seed = [0] * len(rows), [0, 0, 0]
            return self._cut_proposal(matrix, bounds, objective, allowed, floors, shared, seed, cut_limit)

        ids, labels = np.where(allowed)
        n_cells = len(self.masses)
        n_rows, n_features = matrix.shape
        equality = rhs = None
        index = np.arange(len(ids))
        lhs = csr_matrix((np.ones(len(ids)), (index, ids)), shape=(len(ids), n_cells))
        indicator = -np.eye(3)[labels]
        target = np.concatenate((-self.masses, bounds, np.full(3, 1 / 3)))
        domains = [(None, None)] * n_cells + [(0, 8)] * n_rows + [(-8, 8)] * 3

        if robust:
            lo, hi = (table[ids, labels] for table in floors)
            lhs = hstack([lhs, csr_matrix((len(ids), n_rows)), csr_matrix(indicator),
                          csr_matrix(-lo), csr_matrix(hi)], format="csr")
            equality = hstack([csr_matrix((n_features, n_cells)), csr_matrix(-matrix.T),
                               csr_matrix((n_features, 3)), csr_matrix(np.eye(n_features)),
                               csr_matrix(-np.eye(n_features))], format="csr")
            rhs = objective
            upper = np.zeros(len(ids))
            domains += [(0, None)] * (2 * n_features)
            target = np.concatenate((target, np.full(2 * n_features, 1e-8)))
        else:
            samples = self.means[ids, labels]
            lhs = hstack([lhs, csr_matrix(-(samples @ matrix.T)), csr_matrix(indicator)], format="csr")
            upper = samples @ objective

        lhs, upper, equality, target, domains = self._add_mass_weights(
            lhs, upper, equality, target, domains, shared, n_cells
        )
        options = None if self.time_limit is None else {"time_limit": self.time_limit}
        result = linprog(target, A_ub=lhs, b_ub=upper, A_eq=equality, b_eq=rhs,
                         bounds=domains, method="highs", options=options)
        if result.x is None:
            return seed if seed is not None else ([0] * n_rows, [0, 0, 0])
        values = result.x[n_cells:n_cells + n_rows + 3] * self.denominator
        return ([max(0, round(value)) for value in values[:n_rows]],
                [round(value) for value in values[n_rows:]])
