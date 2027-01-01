"""Find rational spectral certificates for a proposed size at length 22.

Uses SciPy only for discovery. The exact test in binary_moments.py accepts or
rejects each rounded row and determines its coverage, including any holes.
"""
import argparse

import numpy as np
from scipy.optimize import linprog

from binary_moments import covered, energy_range, profiles


def coefficients(size):
    """Row minorant slack in the basis 1,u,y,u^2,uy,y^2,A,H,Q."""
    t, _, b, g, r, z, bonus = np.array(list(profiles(size)), dtype=float).T
    h = (g == 4).astype(float)
    r = r/2
    Y, X, W = t+6*b, 2*t+60*b, t+36*b
    v = 16*r-4*size-80
    return np.column_stack((
        z*z/22,
        2*z*X/22+2*(v*Y+(size-40)*X+64*bonus),
        2*z*14*h/22+2*(v*h+(size-40)*14*h),
        X*X/22-20*W-2*Y*Y, 2*X*14*h/22-4*Y*h, h*(196/22-22),
        -z, -r, r*r))


def search(size, energy, rows):
    U = size+energy**0.5
    floor = 5.5*(size%2)/size
    objective = np.array([0, 0, energy/size, floor, -floor*U/4])
    x = np.array([1., 15., 135., 2300., 60.])
    cuts = [[0, 0, 0, -1, U/4, 0], [2, -1, 0, 0, 0, 0]]
    rhs = [0, 0]
    for _ in range(60):
        u, y = x[:2]
        slack = rows @ np.r_[1, u, y, u*u, u*y, y*y, x[2:]]
        idx = np.argsort(slack)[:10]
        active = rows[idx]
        grad = np.column_stack((
            active[:, 1]+2*u*active[:, 3]+y*active[:, 4],
            active[:, 2]+2*y*active[:, 5]+u*active[:, 4], active[:, 6:]))
        cuts.extend(np.column_stack([-grad, np.ones(len(idx))]))
        rhs.extend(slack[idx]-grad@x)
        lp = linprog(-np.r_[objective, 1], cuts, rhs, method='highs', bounds=[
            (0, 10), (0, 100), (-2000, 2000), (0, 50000), (0, 500), (None, None)])
        if not lp.success:
            raise RuntimeError(lp.message)
        if -lp.fun-(slack.min()+objective@x) < .001:
            break
        x = lp.x[:-1]
    D = 100000
    return [D, *np.rint(D*x).astype(int).tolist()]


def generate(size, probes):
    if size < 2:
        raise ValueError('size must be at least two')
    energies = set(energy_range(size))
    rows = coefficients(size)
    for probe in probes:
        if not energies:
            break
        cert = search(size, probe, rows)
        valid = covered(size, cert, energies)
        if valid:
            print(cert, '#', len(valid), 'new energies', min(valid), 'to', max(valid))
            energies -= valid
    if energies:
        print('Incomplete. Uncovered energies', len(energies), 'starting at', min(energies))
    else:
        print('Full spectral coverage. Also verify the local triangle lemma.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('size', type=int, nargs='?', default=81)
    parser.add_argument('--probes', type=int, nargs='+',
                        default=[1000, 1160, 1310, 1800, 4400, 5600])
    args = parser.parse_args()
    generate(args.size, args.probes)
