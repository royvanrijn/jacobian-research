"""Floating pilot for PM4–PM6. No directed integral or global search claim."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr, ndtri, roots_legendre


class Costs:
    """One smooth constraint per price and reveal, using the BC4 formula."""

    def __init__(self):
        t, l = np.meshgrid(
            np.array([0, .045, .08, .105, .135, .165, .19, .205, .22, .235,
                      .245, .25, .252, .255, .26, .27]),
            np.arange(.25, .581, .01))
        t, self.l = t.ravel(), l.ravel()
        self.r = r = np.sqrt((1/3 - t)/(1 - t))
        self.a = np.sqrt(1 - r*r)
        self.h = ndtri(self.l)
        twice_k = self.a/r * np.exp(self.h**2/(2 - 4*r*r))
        self.D = np.maximum(0, twice_k*t*t - 1/9)
        self.E = np.maximum(self.D, twice_k*t**3 + 1/27)
        self.B = twice_k*t + 1/3 - self.E
        nodes, weights = roots_legendre(12)
        self.t = r[:, None]*(nodes + 1)/2
        self.scale = np.sqrt(1 - self.t**2)
        self.w = r[:, None]*weights/(4*np.pi*self.scale)

    def tangents(self, p):
        z = ndtri(p)
        w = (z - self.a*self.h)/self.r
        q = ndtr(w)
        residual = (w[:, None] - z*self.t)/self.scale
        L = (p - self.l)*q + np.sum(self.w*np.exp(-.5*(z*z + residual**2)), axis=1)
        A = 2*L - (1 + self.D)*p**2 + (self.D + self.E)*p/2
        Ap = (2*ndtr((self.a*z - self.h)/self.r)
              - 2*(1 + self.D)*p + (self.D + self.E)/2)
        return A, Ap


def pilot(n, rate, seed, method, ratio=1.5):
    """The input ratio is the wide variance divided by the suspect variance."""
    t, w = roots_legendre(n)
    w = w/2
    t = -np.log((1 + t)/2)
    L = ratio*np.exp(-(ratio - 1)*t)
    R = 3*rate**2
    U = R*np.exp(-(R - 1)*t)
    rad = np.sqrt(2*t)
    a0 = np.linspace(0, np.pi/2, 23)
    ang = np.r_[-a0[1:][::-1], a0]
    if method == 'control':
        multipliers = [0]
    elif method == 'one':
        multipliers = [(2*ratio - 1)**1.5/ratio**2.5]
    elif method == 'six':
        multipliers = [.78, .90, 1.02, 1.14, 1.26, 1.4]
    else:
        raise ValueError(method)
    ss, cc, H = map(np.asarray, zip(*[(np.sin(a), np.cos(a), h)
                                      for a in ang for h in multipliers]))
    coeff = np.hypot(cc[:, None], ss[:, None]*(1 - H[:, None]*L))*rad*w/np.pi
    # Variables are two width rows, two X and two Y moments, three costs.
    nvar = 2*n + 7
    eye = np.eye(nvar)
    dv = np.array([eye[:n], eye[n:2*n], -eye[:n] - eye[n:2*n]])
    dx = np.array([eye[-7], eye[-6], -eye[-7] - eye[-6]])
    dy = np.array([eye[-5], eye[-4], -eye[-5] - eye[-4]])
    dp = w @ dv
    du = (w*U) @ dv
    eq = ((w*L) @ dv)[:2]
    off = np.array([0., 0., 1.])[:, None]

    def moments(param):
        v = dv @ param + off
        return v, v @ w, v @ (w*U), dx @ param, dy @ param

    sign = np.array([1, -1, -1])
    cost = Costs()

    def inequalities(param):
        v, p, u, x, y = moments(param)
        a = np.sin(np.pi*v) @ coeff.T
        constraints = a - x[:, None]*ss - (sign*y)[:, None]*cc
        costs = np.array([cost.tangents(pi)[0] + 2*cost.l*ui
                          + cost.B*(xi**2 + yi**2) - q
                          for pi, ui, xi, yi, q in zip(p, u, x, y, param[-3:])])
        return np.r_[-y[2], y[2] - y[1], v[-1], constraints.ravel(), costs.ravel()]

    def jac(param):
        v, p, u, x, y = moments(param)
        da = coeff @ (np.pi*np.cos(np.pi*v)[:, :, None]*dv)
        dc = (da - dx[:, None, :]*ss[:, None]
              - (sign[:, None]*dy)[:, None, :]*cc[:, None])
        der = np.array([cost.tangents(p[i])[1][:, None]*dp[i]
                        + 2*cost.l[:, None]*du[i]
                        + 2*cost.B[:, None]*(x[i]*dx[i] + y[i]*dy[i]) - eye[-3+i]
                        for i in range(3)])
        return np.vstack([-dy[2], dy[2] - dy[1], dv[-1],
                          dc.reshape(-1, nvar), der.reshape(-1, nvar)])

    bounds = [(0, 1)]*(2*n) + [(-.41, .41)]*2 + [(0, .41), (-.41, 0)] + [(0, .6)]*3
    rng = np.random.default_rng(seed)
    q = np.r_[np.full(2*n, 1/3), rng.uniform(-.1, .1, 2), .3, -.25, np.full(3, .19)]
    res = minimize(lambda x: -x[-3:].sum(), q, jac=lambda x: -eye[-3:].sum(axis=0),
                   constraints=[dict(type='eq', fun=lambda x: eq @ x - 1/3,
                                     jac=lambda x: eq),
                                dict(type='ineq', fun=inequalities, jac=jac)],
                   bounds=bounds, method="SLSQP", options=dict(ftol=1e-8, maxiter=180))
    violation = max(-inequalities(res.x).min(), np.abs(eq @ res.x - 1/3).max())
    print(rate, ratio, method, n, seed, res.success, res.nit, round((1 + res.fun)/2, 7),
          violation, '  '.join(str(v.round(4)) for v in moments(res.x)[1:]), flush=True)
    return res


if __name__ == '__main__':
    for nodes in (16, 32):
        for model in ('control', 'one', 'six'):
            for r in (.899, .95, 1.):
                for start in range(2):
                    pilot(nodes, r, start, model)
    for var in (15/16, 1, 1.125, 1.25, 1.375):
        for r in (.899, .95, 1.):
            pilot(32, r, 0, 'one', var)
