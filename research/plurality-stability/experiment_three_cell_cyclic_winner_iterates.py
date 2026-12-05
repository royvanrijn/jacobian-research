"""Floating-point test of three cyclic competitors on balanced winner iterates."""
import argparse
from itertools import permutations

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.special import ive


class PolarGrid:
    def __init__(self, rate, rings, angles, modes):
        assert rings % 3 == angles % 3 == 0 and 2*modes < angles
        self.rings, self.angles = rings, angles
        self.shape = rings, angles
        self.size = rings*angles
        self.omega = np.exp(2j*np.pi/3)
        self.palette = self.omega**np.arange(3)
        self.theta = 2*np.pi*(np.arange(angles)+.5)/angles
        self.radius = np.sqrt(-2*np.log1p(-(np.arange(rings)+.5)/rings))
        self.modes = np.arange(-modes, modes+1)
        self.fourier_indices = self.modes % angles
        d = 1-rate**2
        outer = rate*np.outer(self.radius, self.radius)/d
        weight = np.exp(outer-rate**2*np.add.outer(self.radius**2, self.radius**2)/(2*d))/(d*rings)
        self.kernel = weight[None, :, :]*ive(np.abs(self.modes)[:, None, None], outer)
        points = np.arange(self.size)
        constraints = np.r_[np.tile(points, 3), np.repeat(self.size+np.arange(3), self.size)]
        variables = np.tile(np.arange(3*self.size), 2)
        self.balance = coo_matrix((np.ones(len(variables)), (constraints, variables)),
                                  shape=(self.size+3, 3*self.size)).tocsr()
        self.masses = np.r_[np.ones(self.size), np.full(3, self.size//3)]
        self.reference = np.broadcast_to(self.angular_labels(self.theta), self.shape)

    def smooth(self, code):
        coeffs = np.fft.fft(code, axis=-1)[..., self.fourier_indices]
        out = np.zeros_like(code, dtype=complex)
        out[..., self.fourier_indices] = np.einsum("mij,...jm->...im", self.kernel, coeffs,
                                                  optimize=True)
        return np.fft.ifft(out, axis=-1)

    def energy(self, code):
        return 2/3*np.mean(np.conj(code)*self.smooth(code), axis=(-1, -2)).real

    def angular_labels(self, angle):
        return np.floor(3*angle/(2*np.pi)+.5).astype(int) % 3

    def response(self, scores):
        objective = -np.asarray(scores).reshape(3, self.size).ravel()
        answer = linprog(objective, A_eq=self.balance, b_eq=self.masses,
                         bounds=(0, 1), method="highs-ds")
        assert answer.success, answer.message
        labels = np.argmax(answer.x.reshape(3, *self.shape), axis=0)
        assert np.all(np.bincount(labels.ravel(), minlength=3) == self.size//3)
        return labels

    def best_pose(self, labels):
        choices = []
        for orientation in (1, -1):
            t = (orientation*self.reference) % 3
            for shift in range(self.angles//3):
                for phase in range(3):
                    choices.append(((np.roll(t, shift, axis=-1)+phase) % 3, orientation))
        return min(choices, key=lambda pose: np.count_nonzero(labels != pose[0]))

    def run(self, start, iterations):
        labels = np.broadcast_to(start, self.shape).copy()
        n = 0
        for n in range(1, iterations+1):
            source = self.smooth(self.palette[labels])
            scores = (np.conj(self.palette)[:, None, None]*source).real
            next_labels = self.response(scores)
            if np.array_equal(next_labels, labels):
                return labels, n, True
            labels = next_labels
        return labels, n, False

    def diagnostics(self, labels, phases):
        t, orientation = self.best_pose(labels)
        if orientation == -1:
            labels, t = (-labels) % 3, (-t) % 3
        z = self.palette[labels]
        codes = np.array([self.omega**j*np.roll(z, j*self.angles//3, axis=-1)
                          for j in range(3)])
        cyclic = np.mean(codes, axis=0)
        residual = self.energy(z-cyclic)
        loss = self.energy(self.palette[t])-self.energy(cyclic)
        smooth_cyclic = self.smooth(cyclic)
        best_average, best_individual = 0.0, 0.0
        order = np.arange(self.angles)
        for phase in np.linspace(0, 2*np.pi, phases, endpoint=False)+.032:
            roots = np.exp(-1j*(self.theta+phase))
            sorted_slots = np.argsort((codes*roots).real, axis=0, kind="stable")
            sorted_code = np.take_along_axis(codes, sorted_slots, axis=0)
            choices = [sorted_code]
            for k in (-5, -2, 1, 4, 7):
                eta = np.floor(3*(k*self.theta+phase)/(2*np.pi)).astype(int) % 3
                choices.append(np.array([codes[(j+eta)%3, :, order].T for j in range(3)]))
            for g in choices:
                assert np.allclose(g.mean(axis=0), cyclic)
                a = g-cyclic
                linear = 4/3*np.mean(a.conj()*smooth_cyclic, axis=(-1, -2)).real
                quadratic = self.energy(a)
                best_average = max(best_average, np.mean(quadratic))
                best_individual = max(best_individual, np.max(quadratic+linear))
        trace = 2/3*np.mean(np.abs(z-cyclic)**2, axis=-1)
        distinct = np.mean(np.abs(cyclic) < 1e-8, axis=-1)
        keep = self.modes % 6 == 1
        modes = self.modes[keep]
        kernels = self.kernel[keep]
        trace_lower = sum(
            np.sum((trace@kernel)*trace)/(self.rings*m*m)*243/(32*np.pi**2)
            + np.sum((distinct@kernel)*distinct)/(self.rings*m*m)*9/(8*np.pi**2)
            for m, kernel in zip(modes, kernels)
        )
        return np.mean(labels != t), loss, residual, trace_lower, best_average, best_individual



    def guided_purifications(self, labels):
        """Optimize an individual or all three slots using the same palette."""
        t, orientation = self.best_pose(labels)
        if orientation == -1:
            labels, t = (-labels) % 3, (-t) % 3
        z = self.palette[labels]
        wedge = self.angles//3
        codes = np.array([self.omega**j*np.roll(z, j*wedge, axis=-1)
                          for j in range(3)])
        cyclic = codes.mean(axis=0)
        forms = np.array([codes[list(order)] for order in permutations(range(3))])

        def choose(profit):
            # Select on one fundamental wedge and extend even at score ties.
            best = profit[..., :wedge].argmax(axis=0)
            values = np.take_along_axis(forms[..., :wedge],
                                        best[None, None, :, :], axis=0)[0]
            return np.concatenate([self.omega**j*values for j in range(3)], axis=-1)

        initial = []
        for phase in np.linspace(0, 1, 12, endpoint=False):
            target = self.palette[np.roll(t, round(self.angles*phase), axis=-1)]
            initial.append(choose((forms[:, 0].conj()*self.smooth(target)).real))

        best_individual = 0.0
        best_average = 0.0
        base = self.energy(cyclic)
        for source in [self.smooth(cyclic)]+[self.smooth(g[0]) for g in initial[:6]]:
            g = choose((forms[:, 0].conj()*source).real)
            for _ in range(12):
                g = choose((forms[:, 0].conj()*self.smooth(g[0])).real)
            assert np.allclose(g.mean(axis=0), cyclic)
            best_individual = max(best_individual, np.max(self.energy(g)-base))

        for g in initial:
            for _ in range(12):
                g = choose((forms.conj()*self.smooth(g)).real.sum(axis=1))
            assert np.allclose(g.mean(axis=0), cyclic)
            best_average = max(best_average, np.mean(self.energy(g-cyclic)))
            best_individual = max(best_individual, np.max(self.energy(g)-base))
        return best_average, best_individual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rings", type=int, default=36)
    parser.add_argument("--angles", type=int, default=144)
    parser.add_argument("--modes", type=int, default=25)
    parser.add_argument("--iterations", type=int, default=30)
    parser.add_argument("--phases", type=int, default=12)
    parser.add_argument("--score-guided", action="store_true")
    args = parser.parse_args()
    grid = PolarGrid(.905, args.rings, args.angles, args.modes)
    radial = np.repeat(np.arange(3), grid.rings//3)[:, None]
    drift = np.linspace(-.9, .9, grid.rings)[:, None]
    stripe = grid.response(np.stack(np.broadcast_arrays(
        grid.radius[:, None]*np.cos(grid.theta), -grid.radius[:, None]*np.cos(grid.theta),
        .2+np.zeros(grid.shape))))
    seeds = {
        "radial bands": radial,
        "angular frequency two": grid.angular_labels(2*grid.theta),
        "angular frequency four": grid.angular_labels(4*grid.theta),
        "radial twist": grid.angular_labels(grid.theta+drift),
        "parallel strips": stripe,
    }
    if args.score_guided:
        x = grid.radius[:, None]*np.cos(grid.theta)
        y = grid.radius[:, None]*np.sin(grid.theta)
        probes = np.stack([x, y, x*x-1, x*y, y*y-1])
        rng = np.random.default_rng(42)
        seeds = {name: seeds[name] for name in ("radial bands", "parallel strips")}
        for j in range(5):
            linear = rng.normal(size=(3, 2))
            quadratic = (j+1)/7*rng.normal(size=(3, 3))
            weights = np.column_stack([linear, quadratic])
            seeds[f"quadratic seed {j}"] = grid.response(
                np.einsum("ic,crs->irs", weights, probes))
    for name, assigned in seeds.items():
        labels, steps, fixed = grid.run(assigned, args.iterations)
        distance, loss, residual, trace, average, gain = grid.diagnostics(labels, args.phases)
        print(name, "steps", steps, "fixed", fixed, "mismatch", distance,
              "cyclic loss", loss, "residual", residual, "trace comparison", trace,
              "best average", average, "best individual", gain, flush=True)
        if args.score_guided:
            guided_average, guided_individual = grid.guided_purifications(labels)
            print("  score-guided average", guided_average,
                  "score-guided individual", guided_individual, flush=True)


if __name__ == "__main__":
    main()
