"""Volume-preserving threshold dynamics for balanced planar three-cell Gaussian partitions.

Numerical exploration only. Nothing here is a proof or a certified bound.

The joint density of a rho-correlated pair of standard planar Gaussians factors as
    phi_rho(x, y) = c a(x) a(y) exp(-rho |x-y|^2 / (2 (1-rho^2))),
    a(x) = exp(-|x|^2 / (2 (1+rho))),  c = 1 / ((2 pi)^2 (1-rho^2)).
Hence S_rho(A) = sum_i <a 1_{A_i}, G * (a 1_{A_i})> with a Gaussian convolution G.
On a uniform grid the sampled Gaussian kernel is positive semidefinite, so the
discrete energy E is a positive semidefinite quadratic form in the label fractions.

Hard step (Esedoglu-Otto). Reassign every grid point to the label maximizing
T_rho 1_{A_i} + c_i, with multipliers c_i making the three Gaussian masses equal.
E never decreases; the replay asserts this up to round-off. Near rho = 1 an
interface moves by about (1-rho) times its driving force per step, far less than
a grid cell, so hard fixed points include grid-pinned artifacts.

Smooth step (used for the search). Replace the argmax by the softmax
F_i = exp((s_i + c_i)/tau) / sum_j exp((s_j + c_j)/tau),  s_i = T_rho F_i,
with c fitted to equal masses. This is the exact mirror-ascent step for
Phi(F) = E(F) + 2 tau sum_x mass(x) H(F(x)), H the label entropy, so Phi never
decreases; tau gives an interface width of about tau_cells grid cells. The fixed
point equation s = T_rho softmax((s + c)/tau) is solved by Anderson acceleration
on the score fields, and an accelerated step is kept only if Phi does not decrease;
otherwise the plain step is taken and the history is reset. The relaxed state is
then hardened by argmax and polished by hard steps to a sharp fixed point, whose
energy is reported. Fixed points are the discrete analogues of the balanced
critical partitions that a maximizer must be.
"""
import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import acos, ceil, pi, sqrt

import numpy as np
import scipy.fft as fft
from scipy import ndimage
from scipy.special import ndtri


def simplex_exact(rho):
    """Exact stability of the three 2pi/3 sectors."""
    return 1/3 + 3*(acos(-rho)**2 - acos(rho/2)**2)/(4*pi**2)


class Grid:
    def __init__(self, rho, per_sigma=8.0, box=5.0, max_h=.025):
        self.rho = rho
        sig2 = 1 - rho*rho
        kernel_sd = sqrt(sig2/rho)
        h = min(kernel_sd/per_sigma, max_h)
        n = int(ceil(2*box/h)) | 1
        x = (np.arange(n) - (n - 1)/2)*h
        X, Y = np.meshgrid(x, x, indexing="ij")
        r2 = X*X + Y*Y
        self.h, self.n, self.X, self.Y = h, n, X, Y
        self.mass = np.exp(-r2/2)/(2*pi)*h*h          # Gaussian mass of each grid cell
        self.total = self.mass.sum()
        self.a = np.exp(-r2/(2*(1 + rho)))
        reach = int(ceil(7.5*kernel_sd/h))
        size = fft.next_fast_len(n + reach + 1)
        k = np.arange(size)
        k = np.minimum(k, size - k)*h
        K1 = np.exp(-rho*k*k/(2*sig2))
        K1[np.minimum(np.arange(size), size - np.arange(size)) > reach] = 0
        self.size = size
        self.khat = fft.rfft2(np.outer(K1, K1))
        self.scale = h*h*h*h/((2*pi)**2*sig2)

    def smooth(self, f):
        """Return T_rho f on the grid (density per unit Gaussian mass) and the energy integrand."""
        b = np.zeros((self.size, self.size))
        b[:self.n, :self.n] = self.a*f
        c = fft.irfft2(fft.rfft2(b, workers=1)*self.khat, s=b.shape, workers=1)[:self.n, :self.n]
        pair = self.scale*self.a*c                    # sum_y phi_rho(x,y) f(y) h^2 h^2
        return pair/self.mass, pair

    def energy(self, F):
        """F has shape (3, n, n): label fractions in each cell (0/1 except a few boundary cells)."""
        total = 0.0
        scores = []
        for i in range(3):
            v, pair = self.smooth(F[i])
            total += float((pair*F[i]).sum())
            scores.append(v)
        return total, np.stack(scores)


def solve_multipliers(scores, mass, target, c, tol=None, sweeps=60):
    """Equal-mass assignment: Gauss-Seidel exact 1D solves for the multipliers.

    The sweeps only need to reach the resolution of a few grid cells; balance()
    then splits boundary cells so that the masses are exactly equal.
    """
    c = c.copy()
    tol = 4*float(mass.max()) if tol is None else tol
    for _ in range(sweeps):
        previous = c.copy()
        for i in (1, 2, 0):
            j1, j2 = [j for j in range(3) if j != i]
            others = np.maximum(scores[j1] + c[j1], scores[j2] + c[j2])
            d = others - scores[i]                    # label i wins iff c_i > d
            win = 0.02
            while True:
                lo, hi = c[i] - win, c[i] + win
                below = mass[d < lo].sum()
                band = (d >= lo) & (d < hi)
                if below <= target and below + mass[band].sum() >= target:
                    break
                win *= 4
                if win > 1e3:
                    raise RuntimeError("multiplier search failed")
            vals = d[band]
            order = np.argsort(vals)
            cum = below + np.cumsum(mass[band][order])
            j = int(np.searchsorted(cum, target))
            j = min(j, len(vals) - 1)
            c[i] = vals[order][j] + 1e-15
        c -= c[0]
        labels = np.argmax(scores + c[:, None, None], axis=0)
        err = max(abs(mass[labels == i].sum() - target) for i in range(3))
        if err < tol or np.max(np.abs(c - previous)) < 1e-13:
            break
    return labels, c, err


def initial(grid, rng, kind):
    X, Y = grid.X, grid.Y
    if kind == "voronoi":
        k = rng.integers(3, 13)
        pts = rng.normal(scale=rng.uniform(.3, 2.), size=(k, 2))
        lab = rng.permutation(np.r_[0, 1, 2, rng.integers(0, 3, k - 3)])
        d = (X[..., None] - pts[:, 0])**2 + (Y[..., None] - pts[:, 1])**2
        return lab[np.argmin(d, axis=-1)]
    if kind == "field":
        ell = rng.uniform(.4, 2.5)
        fields = []
        for _ in range(3):
            m = 24
            w = rng.normal(size=(m, 2))/ell
            ph = rng.uniform(0, 2*pi, m)
            amp = rng.normal(size=m)
            fields.append(sum(A*np.cos(X*u + Y*v + p) for (u, v), p, A in zip(w, ph, amp)))
        return np.argmax(np.stack(fields), axis=0)
    if kind == "sector":
        x0, y0 = rng.normal(scale=.8, size=2)
        cuts = np.sort(rng.uniform(0, 2*pi, 3))
        ang = np.mod(np.arctan2(Y - y0, X - x0), 2*pi)
        return np.searchsorted(cuts, ang) % 3
    if kind == "strips":
        t = rng.uniform(0, pi)
        s = X*np.cos(t) + Y*np.sin(t)
        a, b = np.sort(rng.normal(scale=.8, size=2))
        lab = rng.permutation(3)
        return lab[(s > a).astype(int) + (s > b).astype(int)]
    if kind == "annular":
        rad = np.hypot(X, Y)
        r0 = rng.uniform(.3, 1.6)
        t = rng.uniform(0, 2*pi)
        lab = rng.permutation(3)
        side = (np.cos(np.arctan2(Y, X) - t) > rng.uniform(-.5, .5)).astype(int)
        return np.where(rad < r0, lab[0], lab[1 + side])
    if kind == "noisy-simplex":
        ang = np.mod(np.arctan2(Y, X) + rng.uniform(0, 2*pi), 2*pi)
        base = (ang // (2*pi/3)).astype(int)
        noise = ndimage.gaussian_filter(rng.normal(size=X.shape), rng.uniform(2, 30))
        noise /= noise.std()
        flip = noise > rng.uniform(.5, 2.)
        return np.where(flip, (base + 1) % 3, base)
    if kind == "sym-strips":
        t = rng.uniform(0, pi)
        s = X*np.cos(t) + Y*np.sin(t)
        a = rng.uniform(.1, 1.2)
        return np.where(np.abs(s) < a, 0, np.where(s > 0, 1, 2))
    if kind == "sym-annular":
        t = rng.uniform(0, pi)
        r0 = rng.uniform(.3, 1.6)
        side = X*np.cos(t) + Y*np.sin(t) > 0
        return np.where(np.hypot(X, Y) < r0, 0, np.where(side, 1, 2))
    if kind == "sym-field":
        lab = initial(grid, rng, "field")
        F = one_hot(lab) + rng.uniform(0, 1e-3, (3,) + X.shape)
        return np.argmax(symmetrize(F), axis=0)
    raise ValueError(kind)


KINDS = ("voronoi", "field", "sector", "strips", "annular", "noisy-simplex")
SYM_KINDS = ("sym-strips", "sym-annular", "sym-field")


def symmetrize(F):
    """Average with the image under x -> -x combined with the label swap 1 <-> 2.

    The simplex is not invariant under this action, so ascent restricted to the
    invariant class converges to nonsimplex critical points of the full problem.
    """
    return (F + F[[0, 2, 1], ::-1, ::-1])/2


def simplex_labels(grid, theta):
    ang = np.mod(np.arctan2(grid.Y, grid.X) + theta, 2*pi)
    return np.minimum((ang // (2*pi/3)).astype(int), 2)


def one_hot(labels):
    return np.stack([(labels == i).astype(float) for i in range(3)])


def balance(labels, scores, c, mass, target):
    """Split the few boundary cells fractionally so the three masses are exactly equal.

    Mass moves from an over-full label to an under-full one through the cells with
    the smallest loss in the priced score, so the step stays an (approximate) maximizer
    of the linear functional; the moved mass is a few grid cells.
    """
    F = one_hot(labels)
    priced = scores + c[:, None, None]
    for _ in range(8):
        m = np.array([(mass*F[i]).sum() for i in range(3)])
        excess = m - target
        i, j = int(np.argmax(excess)), int(np.argmin(excess))
        need = min(excess[i], -excess[j])
        if need <= 1e-15:
            break
        idx = np.flatnonzero((F[i] > 0).ravel())
        key = (priced[i] - priced[j]).ravel()[idx]
        take = idx[np.argsort(key)]
        fi, fj, w = F[i].ravel(), F[j].ravel(), mass.ravel()
        for x in take:
            amount = min(fi[x]*w[x], need)
            fi[x] -= amount/w[x]
            fj[x] += amount/w[x]
            need -= amount
            if need <= 0:
                break
    m = np.array([(mass*F[i]).sum() for i in range(3)])
    assert np.max(np.abs(m - target)) < 1e-13, m - target
    return F


def run(grid, labels, max_iter=4000, strict=True):
    """Hard threshold steps until no label changes.

    strict=True asserts that the energy never decreases. With strict=False (the
    polish after the smooth stage) the best balanced state seen is returned, and
    run.max_drop records the largest step decrease. On coarse grids the fractional
    balancing is only an approximate linear maximizer, so small drops can occur.
    """
    target = grid.total/3
    c = np.zeros(3)
    F = one_hot(labels)
    e, scores = grid.energy(F)
    err = 0.0
    best = None
    run.max_drop = 0.0
    for it in range(max_iter):
        new, c, err = solve_multipliers(scores, grid.mass, target, c)
        F_new = balance(new, scores, c, grid.mass, target)
        changed = int((new != labels).sum())
        labels = new
        e_new, scores = grid.energy(F_new)
        if it:
            run.max_drop = max(run.max_drop, e - e_new)
            if strict and e_new < e - 1e-9:
                raise AssertionError(("energy decreased", e, e_new))
        if best is None or e_new > best[1]:
            best = (labels, e_new, err, c)
        F = F_new
        done = changed == 0 and abs(e_new - e) < 1e-12
        e = e_new
        if done:
            break
    run.converged = bool(done)
    if strict:
        return labels, e, it + 1, err, c
    labels, e, err, c = best
    return labels, e, it + 1, err, c


def describe(grid, labels):
    """Invariants of a fixed point used to cluster distinct critical partitions."""
    w = grid.mass
    out = {}
    cents = []
    comps = []
    heavy = w > 1e-9*w.max()
    for i in range(3):
        m = labels == i
        cents.append([float((w*m*grid.X).sum()*3/grid.total), float((w*m*grid.Y).sum()*3/grid.total)])
        _, k = ndimage.label(m & heavy)
        comps.append(int(k))
    out["centroids"] = cents
    out["components"] = comps
    # Circular label masses: rotation-invariant width profile at a few radii.
    rad = np.hypot(grid.X, grid.Y)
    widths = []
    for r in (.25, .5, 1., 1.5, 2., 3.):
        ring = np.abs(rad - r) < grid.h
        widths.append(sorted(float((labels[ring] == i).mean()) for i in range(3)))
    out["widths"] = widths
    # Mass-weighted agreement with the best rotated and relabelled 2pi/3 sector partition.
    bins = 720
    ang = (np.mod(np.arctan2(grid.Y, grid.X), 2*pi)/(2*pi)*bins).astype(int) % bins
    H = np.stack([np.bincount(ang.ravel(), weights=(w*(labels == i)).ravel(), minlength=bins) for i in range(3)])
    C = np.concatenate([np.zeros((3, 1)), np.cumsum(np.concatenate([H, H], axis=1), axis=1)], axis=1)
    third = bins//3
    best = 0.0
    for k in range(bins):
        sect = [C[:, k + j*third + third] - C[:, k + j*third] for j in range(3)]   # mass of each label in sector j
        for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            best = max(best, sum(sect[j][perm[j]] for j in range(3)))
    out["simplex_agreement"] = float(best/w.sum())
    return out


def softmax3(z):
    z = z - z.max(axis=0, keepdims=True)
    np.exp(z, out=z)
    z /= z.sum(axis=0, keepdims=True)
    return z


def assign_soft(s, c, tau, mass, target):
    """Softmax labels with multipliers c (c_0 = 0) fitted to equal masses by clipped Newton."""
    for _ in range(200):
        F = softmax3((s + c[:, None, None])/tau)
        mF = F*mass
        m = mF.sum(axis=(1, 2))
        r = m - target
        if np.max(np.abs(r)) < 1e-14:
            break
        J = np.array([[m[i]*(i == j) - (mF[i]*F[j]).sum() for j in (1, 2)] for i in (1, 2)])/tau
        step = -np.linalg.lstsq(J, r[1:], rcond=1e-12)[0]
        if not np.all(np.isfinite(step)) or np.max(np.abs(step)) == 0:
            step = -np.sign(r[1:])*tau
        c = c.copy()
        c[1:] += np.clip(step, -tau, tau)
    return F, c


def entropy(F, mass):
    t = F*np.log(np.maximum(F, 1e-300))
    return -float((t.sum(axis=0)*mass).sum())


def tau_for(grid, cells):
    """Score scale giving an interface width of about `cells` grid cells.

    Across a straight interface the score difference has slope 2 rho phi(0)/sqrt(1-rho^2).
    """
    return cells*grid.h*2*grid.rho/(sqrt(1 - grid.rho**2)*sqrt(2*pi))


def relax(grid, F0, tau, history=8, max_iter=3000, tol=1e-6, sym=False):
    """Anderson-accelerated smooth plurality iteration with a monotone Phi safeguard.

    With sym=True every iterate is projected onto the centrally symmetric class.
    """
    fit = assign_soft
    if sym:
        def fit(s, c, tau, mass, target):
            F, c = assign_soft(s, c, tau, mass, target)
            return symmetrize(F), c
    target = grid.total/3
    w = np.broadcast_to(np.sqrt(grid.mass/grid.total), (3,) + grid.mass.shape).ravel()
    _, s = grid.energy(F0)
    _, c, _ = solve_multipliers(s, grid.mass, target, np.zeros(3))
    F, c = fit(s, c, tau, grid.mass, target)
    E, g = grid.energy(F)
    phi = E + 2*tau*entropy(F, grid.mass)
    Hf, Hg = [], []
    rejects = 0
    res = np.inf
    for k in range(max_iter):
        f = (g - s).ravel()*w
        res = float(np.sqrt(f @ f))
        if res < tol:
            break
        gr = g.ravel()
        cand = g
        if Hf:
            dF = np.stack([f - h for h in Hf])
            dG = np.stack([gr - h for h in Hg])
            A = dF @ dF.T
            A += 1e-12*np.trace(A)*np.eye(len(A))
            cand = (gr - np.linalg.solve(A, dF @ f) @ dG).reshape(g.shape)
        Fn, cn = fit(cand, c, tau, grid.mass, target)
        En, gn = grid.energy(Fn)
        phin = En + 2*tau*entropy(Fn, grid.mass)
        if Hf and phin < phi - 1e-12:
            rejects += 1
            Hf, Hg = [], []
            cand = g
            Fn, cn = fit(cand, c, tau, grid.mass, target)
            En, gn = grid.energy(Fn)
            phin = En + 2*tau*entropy(Fn, grid.mass)
        assert phin >= phi - 1e-11, ("Phi decreased", phi, phin)
        Hf.append(f)
        Hg.append(gr)
        if len(Hf) > history:
            Hf.pop(0)
            Hg.pop(0)
        s, F, c, E, g, phi = cand, Fn, cn, En, gn, phin
    return F, E, phi, k, res, rejects


def worker(args):
    rho, per_sigma, tau_cells, seed, count, save_dir, sym = args
    kinds = SYM_KINDS if sym else KINDS
    grid = Grid(rho, per_sigma)
    tau = tau_for(grid, tau_cells)
    Fs, _, phi_ref, _, _, _ = relax(grid, one_hot(simplex_labels(grid, .3)), tau)
    _, e_ref, _, _, _ = run(grid, np.argmax(Fs, axis=0), max_iter=200, strict=False)
    rng = np.random.default_rng(seed)
    rows = []
    for k in range(count):
        kind = kinds[k % len(kinds)]
        t0 = time.time()
        F0 = one_hot(initial(grid, rng, kind))
        F, e_soft, phi, its, res, rejects = relax(grid, symmetrize(F0) if sym else F0, tau, sym=sym)
        # A symmetric critical point is a saddle of the full problem: polish it only briefly.
        labels, e, hard_its, err, c = run(grid, np.argmax(F, axis=0), max_iter=2 if sym else 400, strict=False)
        row = {"rho": rho, "kind": kind, "seed": seed, "index": k, "tau": tau, "symmetric": sym,
               "energy": e, "deficit_vs_exact": e - simplex_exact(rho),
               "deficit_vs_reference": e - e_ref, "phi_minus_reference": phi - phi_ref,
               "smooth_iterations": its, "smooth_residual": res, "rejected_steps": rejects,
               "hard_iterations": hard_its, "hard_converged": run.converged, "hard_max_drop": run.max_drop,
               "mass_error": err, "seconds": time.time() - t0}
        row.update(describe(grid, labels))
        rows.append(row)
        if save_dir and (sym or row["simplex_agreement"] < .99):
            np.savez_compressed(f"{save_dir}/{'sym' if sym else 'fp'}_{rho}_{seed}_{k}.npz", labels=labels.astype(np.uint8),
                                F=F.astype(np.float32), rho=rho, per_sigma=per_sigma, tau=tau)
    return rows


def instability(args):
    """Perturb a saved nonsimplex state and relax it without symmetry.

    The perturbation flips labels in a disk of radius `radius` about a random
    interface point and then relaxes. A state that moves to the simplex class with
    a higher energy is recorded as unstable (a saddle); one that returns to its own
    energy is recorded as locally stable under this test.
    """
    path, per_sigma, tau_cells, seed, radius = args
    d = np.load(path)
    rho = float(d["rho"])
    grid = Grid(rho, float(d["per_sigma"]))          # the grid the state was computed on
    tau = tau_for(grid, tau_cells)
    rng = np.random.default_rng(seed)
    labels = d["labels"].astype(int)
    F0 = one_hot(labels)
    e0, _ = grid.energy(F0)
    edge = np.flatnonzero((np.diff(labels, axis=0, prepend=labels[:1]) != 0).ravel()
                          & (np.hypot(grid.X, grid.Y).ravel() < 1.5))
    x = edge[rng.integers(len(edge))]
    cx, cy = grid.X.ravel()[x], grid.Y.ravel()[x]
    blob = np.hypot(grid.X - cx, grid.Y - cy) < radius
    pert = labels.copy()
    pert[blob] = rng.integers(0, 3, blob.sum())
    t0 = time.time()
    F, e_soft, phi, its, res, rejects = relax(grid, one_hot(pert), tau)
    lab, e, hard_its, err, c = run(grid, np.argmax(F, axis=0), max_iter=400, strict=False)
    row = {"path": path.split("/")[-1], "rho": rho, "seed": seed, "radius": radius,
           "energy_before": e0, "energy_after": e, "gain": e - e0,
           "deficit_after_vs_exact": e - simplex_exact(rho), "smooth_iterations": its,
           "seconds": time.time() - t0}
    row.update(describe(grid, lab))
    return row


def strip_tilt(args):
    """Relax two lines at distance a = Phi^{-1}(2/3), tilted toward each other by slopes +-t.

    t = 0 is the parallel-strip critical partition. For t > 0 the lines cross at
    x = -a/t; a run that ends in the simplex class shows the strip is unstable.
    """
    rho, per_sigma, tau_cells, t = args
    grid = Grid(rho, per_sigma)
    tau = tau_for(grid, tau_cells)
    a = ndtri(2/3)
    lab = np.where(grid.Y > a + t*grid.X, 1, np.where(grid.Y < -a - t*grid.X, 2, 0))
    t0 = time.time()
    F, e_soft, phi, its, res, rejects = relax(grid, one_hot(lab), tau, max_iter=8000, tol=1e-9)
    labels, e, _, _, _ = run(grid, np.argmax(F, axis=0), max_iter=2, strict=False)
    row = {"rho": rho, "tilt": t, "crossing_x": (-a/t if t else None), "phi": phi,
           "deficit_vs_exact": e - simplex_exact(rho), "smooth_iterations": its,
           "smooth_residual": res, "seconds": time.time() - t0}
    row.update(describe(grid, labels))
    return row


def calibrate(rho, per_sigma):
    grid = Grid(rho, per_sigma)
    vals = []
    for theta in np.linspace(0, 2*pi/3, 7, endpoint=False):
        lab = simplex_labels(grid, theta)
        e0, _ = grid.energy(one_hot(lab))
        lab, e, its, err, _ = run(grid, lab)
        vals.append((float(theta), e0, e, its))
    return {"rho": rho, "grid_n": grid.n, "h": grid.h, "total_mass": grid.total,
            "exact_simplex": simplex_exact(rho), "simplex_grid": vals}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rhos", default=".90,.95,.98,.99,.995")
    ap.add_argument("--starts", default="1008", help="one count, or one count per rho")
    ap.add_argument("--jobs", type=int, default=14)
    ap.add_argument("--per-sigma", type=float, default=8.0)
    ap.add_argument("--tau-cells", type=float, default=.5)
    ap.add_argument("--chunk", type=int, default=12)
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--instability", nargs="*", default=None,
                    help="saved nonsimplex .npz states to perturb and relax (seeds 0..2 each)")
    ap.add_argument("--strip-tilt", default="",
                    help="comma-separated rho:tilt pairs for the parallel-strip instability test")
    ap.add_argument("--symmetric", action="store_true",
                    help="restrict to the class invariant under x -> -x with labels 1 <-> 2")
    ap.add_argument("--output", required=True)
    ap.add_argument("--save-dir", default="")
    a = ap.parse_args()
    rhos = [float(r) for r in a.rhos.split(",")]
    if a.strip_tilt:
        pairs = [tuple(map(float, x.split(":"))) for x in a.strip_tilt.split(",")]
        with ProcessPoolExecutor(a.jobs) as pool:
            res = list(pool.map(strip_tilt, [(r, a.per_sigma, a.tau_cells, t) for r, t in pairs]))
        json.dump(res, open(a.output, "w"), indent=1)
        for r in res:
            print(r["rho"], r["tilt"], f"deficit {r['deficit_vs_exact']:+.4e}", f"agree {r['simplex_agreement']:.4f}",
                  r["smooth_iterations"], f"res {r['smooth_residual']:.1e}")
        return
    if a.instability is not None:
        tasks = [(p, a.per_sigma, a.tau_cells, seed, .25) for p in a.instability for seed in range(3)]
        with ProcessPoolExecutor(a.jobs) as pool:
            res = list(pool.map(instability, tasks))
        json.dump(res, open(a.output, "w"), indent=1)
        for r in res:
            print(r["path"], r["seed"], f"gain {r['gain']:+.3e}", f"after vs exact {r['deficit_after_vs_exact']:+.3e}",
                  f"agree {r['simplex_agreement']:.4f}", r["components"])
        return
    if a.calibrate:
        with ProcessPoolExecutor(a.jobs) as pool:
            res = list(pool.map(calibrate, rhos, [a.per_sigma]*len(rhos)))
        json.dump(res, open(a.output, "w"), indent=1)
        for r in res:
            print(r["rho"], r["grid_n"], "exact", r["exact_simplex"],
                  "grid", [(round(e0, 7), round(e, 7), its) for _, e0, e, its in r["simplex_grid"]])
        return
    starts = [int(x) for x in a.starts.split(",")]
    starts = starts*len(rhos) if len(starts) == 1 else starts
    tasks = [(rho, a.per_sigma, a.tau_cells, 1000*int(round(rho*1000)) + s, a.chunk, a.save_dir, a.symmetric)
             for rho, n in zip(rhos, starts) for s in range(n//a.chunk)]
    rows = []
    with ProcessPoolExecutor(a.jobs) as pool:
        futures = [pool.submit(worker, t) for t in tasks]
        for fut in as_completed(futures):
            rows.extend(fut.result())
            with open(a.output, "w") as f:
                json.dump(rows, f)
            print("rows", len(rows), flush=True)
    print("done", len(rows))


if __name__ == "__main__":
    main()
