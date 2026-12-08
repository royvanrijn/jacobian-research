"""Closed-form controls for THREE_CELL_LEVEL_SET_CHAIN.md (LS2-LS4, TR1-TR4, EC1-EC4, EC6).

The proofs in the note are analytic; this script only evaluates the closed forms they use,
in mpmath at 20-40 digits, and rejects eleven incorrect variants.  For EC1 it compares the
identity with independent evaluations on hyperplanes, centred circles and three parallel
strips.  It does not replay the grid or Monte Carlo experiments (see
explore_three_cell_level_set_chain.py and explore_three_cell_excess_crossings.py) and
proves nothing by itself.
"""
import sys
import mpmath as mp

mp.mp.dps = 40
phi = lambda t: mp.exp(-t * t / 2) / mp.sqrt(2 * mp.pi)
Phibar = lambda t: mp.erfc(t / mp.sqrt(2)) / 2
I = lambda p: phi(mp.sqrt(2) * mp.erfinv(2 * p - 1))      # I = phi o Phi^{-1}
TOL = mp.mpf(10) ** -30
fails = []


def check(name, ok, detail):
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}")
    if not ok:
        fails.append(name)


# LS4(a): int_0^1 (1-u)/I((1+u)/2) du = 4/sqrt(2 pi), and its substituted form 4 int_0^inf Phibar.
lhs = mp.quad(lambda t: 4 * Phibar(t), [0, mp.inf])        # u = 2 Phi(t) - 1
direct = mp.quad(lambda u: (1 - u) / I((1 + u) / 2), [0, mp.mpf(1) / 2, mp.mpf(9) / 10, 1])
target = 4 / mp.sqrt(2 * mp.pi)
check("LS4a substituted integral", abs(lhs - target) < TOL, mp.nstr(lhs - target, 5))
check("LS4a direct integral", abs(direct - target) < mp.mpf(10) ** -12, mp.nstr(direct - target, 5))

# LS4(b): centred half-space pair, right side of LS3 equals theta/pi for several theta.
for th in [mp.mpf(1) / 1000, mp.mpf(1) / 10, mp.acos(mp.mpf(99) / 100), mp.acos(mp.mpf(9) / 10), mp.mpf(1)]:
    k = mp.tan(th)
    rhs = 2 * k * mp.quad(lambda t: Phibar(t) * phi(k * t), [0, mp.inf])
    check(f"LS4b half-space equality theta={mp.nstr(th, 6)}", abs(rhs - th / mp.pi) < TOL,
          mp.nstr(rhs - th / mp.pi, 5))
    # same quantity from the level-set form sigma/(4 rho) int (1-u) P(u)/I((1+u)/2) du, P(u)=2 phi(sigma t_u/rho)
    rho, sig = mp.cos(th), mp.sin(th)
    lev = sig / (4 * rho) * mp.quad(
        lambda u: (1 - u) * 2 * phi(sig / rho * mp.sqrt(2) * mp.erfinv(u)) / I((1 + u) / 2),
        [0, mp.mpf(1) / 2, mp.mpf(9) / 10, 1])
    check(f"LS4b level-set form theta={mp.nstr(th, 6)}", abs(lev - th / mp.pi) < mp.mpf(10) ** -12,
          mp.nstr(lev - th / mp.pi, 5))

# LS2 second inequality: s -> I((s+u)/2)+I((s-u)/2) nondecreasing on [u,1]; sampled control only.
worst = mp.inf
for i in range(1, 40):
    u = mp.mpf(i) / 40
    for j in range(0, 40):
        s0 = u + (1 - u) * mp.mpf(j) / 40
        s1 = u + (1 - u) * mp.mpf(j + 1) / 40
        h = lambda s: I((s + u) / 2) + I((s - u) / 2)
        worst = min(worst, h(s1) - h(s0))
check("LS2 monotonicity samples", worst >= 0, f"min increment {mp.nstr(worst, 5)}")

# Controls that must be rejected.
bad = mp.quad(lambda u: (1 - u) / I(u / 2 + mp.mpf(1) / 4), [0, 1])        # wrong argument of I
check("control: wrong profile argument is rejected", abs(bad - target) > mp.mpf(10) ** -3, mp.nstr(bad - target, 5))
th = mp.mpf(1) / 10; k = mp.tan(th)
bad = 4 * k * mp.quad(lambda t: Phibar(t) * phi(k * t), [0, mp.inf])       # dropped factor 1/2
check("control: dropped factor 1/2 exceeds 1-S", bad > th / mp.pi * (1 + mp.mpf(1) / 10), mp.nstr(bad - th / mp.pi, 5))
u = mp.mpf(1) / 2
bad = (I((1.2 + u) / 2) + I((1.2 - u) / 2)) - (I((1.1 + u) / 2) + I((1.1 - u) / 2))   # beyond s=1 it decreases
check("control: monotonicity fails beyond s=1", bad < 0, mp.nstr(bad, 5))

# ---------------------------------------------------------------- tripod rounding (TR2, TR3, TR4)
SQ = mp.sqrt(mp.pi / 2)
w = lambda v: SQ * (1 - abs(v)) / (4 * I((1 + abs(v)) / 2))

# TR2: int_{-1}^{1} w = 1, directly and in probit form w dv = sqrt(pi/2) Phibar(|t|) dt.
direct = 2 * mp.quad(w, [0, mp.mpf(1) / 2, mp.mpf(9) / 10, mp.mpf(99) / 100, 1])
probit = 2 * SQ * mp.quad(Phibar, [0, mp.inf])
check("TR2 int w = 1 (direct)", abs(direct - 1) < mp.mpf(10) ** -10, mp.nstr(direct - 1, 5))
check("TR2 int w = 1 (probit)", abs(probit - 1) < TOL, mp.nstr(probit - 1, 5))
# TR2 edge identity 2 I((1+|v|)/2) w(v) = sqrt(pi/2)(1-|v|)/2.
worst = max(abs(2 * I((1 + v) / 2) * w(v) - SQ * (1 - v) / 2) for v in [mp.mpf(k) / 37 for k in range(37)])
check("TR2 edge identity", worst < TOL, mp.nstr(worst, 5))

# Area factor dq1 dq2 = (1/2) dv ds for each pair (a, b; third k): q_k = s, q_a = (1-s+v)/2, q_b = (1-s-v)/2.
def qcoords(pair, v, s):
    a, b, k = pair
    q = [None] * 3
    q[k], q[a], q[b] = s, (1 - s + v) / 2, (1 - s - v) / 2
    return q


PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
for pair in PAIRS:
    J = mp.matrix(2, 2)
    for c, (dv, ds) in enumerate([(1, 0), (0, 1)]):
        q0 = qcoords(pair, mp.mpf(0), mp.mpf(0))
        q1 = qcoords(pair, mp.mpf(dv), mp.mpf(ds))
        J[0, c], J[1, c] = q1[0] - q0[0], q1[1] - q0[1]
    check(f"TR1 area factor pair {pair[:2]}", abs(abs(mp.det(J)) - mp.mpf(1) / 2) < TOL, mp.nstr(mp.det(J), 5))


# TR3: first-order coefficient for an explicit (non-edge-exact) polynomial design, by line integration.
def design(q):
    return 2 + 3 * q[0] + q[1] ** 2 + 5 * q[2] + 7 * q[0] * q[1] * q[2]


def psit(pair, p):
    a, b, k = pair
    v = p[a] - p[b]
    hi = 1 - abs(v)
    if hi <= p[k]:
        return mp.mpf(0)
    return mp.quad(lambda s: design(qcoords(pair, v, s)), [p[k], hi]) / 2


def D(p):
    Psi = sum((I(p[a]) + I(p[b])) * psit((a, b, k), p) for a, b, k in PAIRS)
    return Psi - SQ * (1 - max(p))


for v in [mp.mpf(0), mp.mpf(3) / 10, mp.mpf(-7) / 10]:
    e_v = [(1 + v) / 2, (1 - v) / 2, mp.mpf(0)]
    coef = I((1 + abs(v)) / 2) * design(e_v) - SQ / 2
    D0 = D(e_v)
    g12 = mp.quad(lambda s: design(qcoords((0, 1, 2), v, s)), [0, 1 - abs(v)]) / 2
    check(f"TR3 edge value v={mp.nstr(v, 3)}", abs(D0 - 2 * I((1 + abs(v)) / 2) * (g12 - w(v))) < TOL,
          mp.nstr(D0, 8))
    errs = []
    for eps in [mp.mpf(10) ** -6, mp.mpf(10) ** -8]:
        p = [(1 - eps + v) / 2, (1 - eps - v) / 2, eps]
        errs.append(abs((D(p) - D0) / eps - coef))
    check(f"TR3 first-order coefficient v={mp.nstr(v, 3)}", errs[1] < errs[0] and errs[1] < mp.mpf(10) ** -5,
          f"errors {mp.nstr(errs[0], 3)}, {mp.nstr(errs[1], 3)}")
    p = [(1 - mp.mpf(10) ** -8 + v) / 2, (1 - mp.mpf(10) ** -8 - v) / 2, mp.mpf(10) ** -8]
    bad = abs((D(p) - D0) / mp.mpf(10) ** -8 + coef)
    check(f"control: reversed TR3 sign is rejected v={mp.nstr(v, 3)}", bad > mp.mpf(10) ** -2, mp.nstr(bad, 5))

# TR4 constant sqrt(pi/2) beta_3 with beta_3 = 3/(4 pi^2) - 1/(4 pi sqrt 3) from (D4).
beta3 = 3 / (4 * mp.pi ** 2) - 1 / (4 * mp.pi * mp.sqrt(3))
check("TR4 sqrt(pi/2) beta_3 = .0377", abs(SQ * beta3 - mp.mpf("0.0377")) < mp.mpf("0.00005"), mp.nstr(SQ * beta3, 8))

# Controls that must be rejected.
bad = max(abs(2 * I((1 + v) / 2) * SQ * (1 - v) / 4 - SQ * (1 - v) / 2) for v in [mp.mpf(k) / 7 for k in range(7)])
check("control: design density without 1/I is rejected", bad > mp.mpf(10) ** -2, mp.nstr(bad, 5))
bad = 2 * mp.quad(lambda v: 2 * (1 - v), [0, 1])      # uniform psi = 2 with area factor 1 instead of 1/2
check("control: area factor 1 gives marginal mass 2", abs(bad - 2) < TOL and abs(bad - 1) > mp.mpf(1) / 2, mp.nstr(bad, 5))

# ---------------------------------------------------------------- excess crossings (EC1-EC4)
Phi = lambda t: mp.erfc(-t / mp.sqrt(2)) / 2


def exc_T(th):
    """EC2(1): 3 theta/(2 pi) - N(T), with N(T) = 1 - S_rho(T) from the closed form (D0)."""
    rho = mp.cos(th)
    S = mp.mpf(1) / 3 + 3 / (4 * mp.pi ** 2) * (mp.acos(-rho) ** 2 - mp.acos(rho / 2) ** 2)
    return 3 * th / (2 * mp.pi) - (1 - S)


def angle_density(p, rho):
    """Density of arg Y - arg X for a planar rho-correlated Gaussian pair (independent control)."""
    c = rho * mp.cos(p)
    return (1 - rho ** 2) / (2 * mp.pi * (1 - c * c)) * (1 + c / mp.sqrt(1 - c * c) * (mp.pi / 2 + mp.asin(c)))


def NT_angles(th):
    rho, a = mp.cos(th), 2 * mp.pi / 3
    same = 2 * mp.quad(lambda p: (a - p) * angle_density(p, rho), [0, th / 4, th, 4 * th, a]) / a
    return 1 - same


for th in [mp.mpf(1) / 10, mp.mpf(1) / 2, mp.mpf(1), mp.mpf(3) / 2]:
    rho = mp.cos(th)
    mass = 2 * mp.quad(lambda p: angle_density(p, rho), [0, th / 4, th, 4 * th, mp.pi])
    check(f"EC2 angle density normalised theta={mp.nstr(th, 3)}", abs(mass - 1) < mp.mpf(10) ** -25, mp.nstr(mass - 1, 5))
    diff = 3 * th / (2 * mp.pi) - NT_angles(th) - exc_T(th)
    check(f"EC2 Exc_T from (D0) = Exc_T from angles theta={mp.nstr(th, 3)}", abs(diff) < mp.mpf(10) ** -25, mp.nstr(diff, 5))
    check(f"EC2 Exc_T > 0 theta={mp.nstr(th, 3)}", exc_T(th) > 0, mp.nstr(exc_T(th), 8))
errs = [abs(exc_T(th) / th ** 2 - beta3) for th in [mp.mpf(10) ** -2, mp.mpf(10) ** -3]]
check("EC2 Exc_T / theta^2 -> beta_3 at rate theta^2", errs[1] < mp.mpf(10) ** -7 and errs[1] < errs[0] / 50,
      f"errors {mp.nstr(errs[0], 3)}, {mp.nstr(errs[1], 3)}")

# EC1(1) for a hyperplane: X_t . e = R cos(t - beta), R Rayleigh, beta uniform.  Each of the two
# solutions of R cos(u) = c lies in a window of length theta with probability theta/(2 pi).
for c in [mp.mpf(0), mp.mpf(1) / 2, mp.mpf(2)]:
    th = mp.mpf(3) / 10
    EJ = 2 * th / (2 * mp.pi) * mp.quad(lambda R: R * mp.exp(-R * R / 2), [abs(c), mp.inf])
    check(f"EC1(1) hyperplane crossing rate c={mp.nstr(c, 3)}", abs(EJ - th * mp.sqrt(2 / mp.pi) * phi(c)) < TOL,
          mp.nstr(EJ - th * mp.sqrt(2 / mp.pi) * phi(c), 5))

# EC1(1) for the centred circle |x| = r in R^2: |X_t|^2 = M + D cos(2t - beta), where M -+ D are
# the eigenvalues of the Gram matrix of (X, V), a real Wishart W_2(2, I).  Over t in (0, pi) the
# arc hits the circle twice if M - D < r^2 < M + D, else never.  Per_gamma = r e^{-r^2/2}.
wish = lambda u, v: (mp.exp(-(u * u + v * v) / 2) * (u * u - v * v) * 4 if u > v else mp.mpf(0))  # a=u^2, b=v^2
Zw = mp.quad(lambda u: mp.quad(lambda v: wish(u, v), [0, u]), [0, mp.inf])
for r in [mp.mpf(1) / 2, mp.mpf(1), mp.mpf(17) / 10]:
    Pc = mp.quad(lambda u: mp.quad(lambda v: wish(u, v), [0, r]), [r, mp.inf]) / Zw
    EJ = 2 * Pc
    target = mp.pi * mp.sqrt(2 / mp.pi) * r * mp.exp(-r * r / 2)
    check(f"EC1(1) centred circle r={mp.nstr(r, 3)}", abs(EJ - target) < mp.mpf(10) ** -20, mp.nstr(EJ - target, 5))
bad = 2 * mp.quad(lambda u: mp.quad(lambda v: wish(u, v), [0, 1]), [1, mp.inf]) / Zw - mp.pi / mp.sqrt(mp.pi) * mp.exp(-mp.mpf(1) / 2)
check("control: crossing constant sqrt(1/pi) is rejected", abs(bad) > mp.mpf(10) ** -2, mp.nstr(bad, 5))


# EC1 for the three strips x_1 < a < x_1 < b < x_1: N by bivariate quadrature, E J by EC1(1), and
# the excess E[J - 1{labels differ}] directly from the arc geometry R cos(u), u in (u0, u0 + theta).
def strip_N(a, b, th):
    rho, sig = mp.cos(th), mp.sin(th)
    stay = lambda lo, hi: mp.quad(lambda x: phi(x) * (Phi((hi - rho * x) / sig) - Phi((lo - rho * x) / sig)), [lo, hi])
    return 1 - stay(-mp.inf, a) - stay(a, b) - stay(b, mp.inf)


def strip_exc_geometry(a, b, th, jump_excess=True):
    lab = lambda y: 0 if y < a else (1 if y < b else 2)
    # hit angles of R cos(u) = c on the circle: acos(c/R) and 2 pi - acos(c/R), for R > |c|
    spec = [(c, sgn) for c in (a, b) for sgn in (1, -1)]
    hit = lambda c, sgn, R: mp.acos(c / R) if sgn > 0 else 2 * mp.pi - mp.acos(c / R)

    def avg(R):                       # average over a uniform start u0 of J - 1{labels differ}
        hits = [hit(c, sgn, R) for c, sgn in spec if R > abs(c)]
        if not hits:
            return mp.mpf(0)
        cuts = sorted(set([mp.mpf(0), 2 * mp.pi] + hits + [mp.fmod(h - th + 2 * mp.pi, 2 * mp.pi) for h in hits]))
        tot = mp.mpf(0)
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            u0 = (lo + hi) / 2
            J = sum(1 for h in hits if 0 < mp.fmod(h - u0 + 2 * mp.pi, 2 * mp.pi) < th)
            dis = lab(R * mp.cos(u0)) != lab(R * mp.cos(u0 + th))
            val = J - dis if jump_excess else min(J, 1) - dis
            tot += (hi - lo) * val
        return tot / (2 * mp.pi)

    # avg is smooth in R except where hits appear (R = |c|) or two cut points meet:
    # h_i(R) - th = h_j(R) mod 2 pi.  Locate those R by sign changes of sin((h_i - h_j - th)/2).
    br = {mp.mpf(0), abs(a), abs(b)}
    for c1, s1 in spec:
        for c2, s2 in spec:
            lo = max(abs(c1), abs(c2)) + mp.mpf(10) ** -9
            f = lambda R: mp.sin((hit(c1, s1, R) - hit(c2, s2, R) - th) / 2)
            grid = [lo + (15 - lo) * mp.mpf(k) / 1500 for k in range(1501)]
            vals = [f(R) for R in grid]
            for R0, R1, v0, v1 in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
                if v0 * v1 < 0:
                    br.add(mp.findroot(f, (R0, R1), solver="illinois"))
    br = sorted(br)
    return mp.quad(lambda R: avg(R) * R * mp.exp(-R * R / 2), br + [br[-1] + 2, mp.inf])


mp.mp.dps = 20
for a, b, th in [(mp.mpf(-1) / 2, mp.mpf(1) / 4, mp.mpf(1) / 2), (mp.mpf(-1) / 5, mp.mpf(3) / 10, mp.mpf(1)),
                 (mp.mpf(1) / 2, mp.mpf(3) / 2, mp.mpf(4) / 5)]:
    lhs = th * mp.sqrt(2 / mp.pi) * (phi(a) + phi(b)) - strip_N(a, b, th)
    rhs = strip_exc_geometry(a, b, th)
    check(f"EC1 strip identity a={mp.nstr(a, 3)} b={mp.nstr(b, 3)} theta={mp.nstr(th, 3)}",
          abs(lhs - rhs) < mp.mpf(10) ** -12 and rhs > 0, f"Exc {mp.nstr(rhs, 10)}, diff {mp.nstr(lhs - rhs, 3)}")
bad = strip_exc_geometry(mp.mpf(-1) / 5, mp.mpf(3) / 10, mp.mpf(1), jump_excess=False)
good = mp.mpf(1) * mp.sqrt(2 / mp.pi) * (phi(mp.mpf(-1) / 5) + phi(mp.mpf(3) / 10)) - strip_N(mp.mpf(-1) / 5, mp.mpf(3) / 10, mp.mpf(1))
check("control: counting each crossing path once is rejected", abs(bad - good) > mp.mpf(10) ** -3, mp.nstr(bad - good, 5))
mp.mp.dps = 40

# EC4: half-space at distance c.  N = 2 P(X_1 > c > Y_1) by quadrature against Plackett's form, and
# the third-order coefficient c^2 e^{-c^2/2} / (24 pi).
for c in [mp.mpf(1) / 2, mp.mpf(1), mp.mpf(2)]:
    for th in [mp.mpf(1) / 2, mp.mpf(13) / 10]:
        rho, sig = mp.cos(th), mp.sin(th)
        N_direct = 2 * mp.quad(lambda x: phi(x) * Phi((c - rho * x) / sig), [c, c + 5, mp.inf])
        N_plackett = mp.quad(lambda s: mp.exp(-c * c / (1 + mp.cos(s))), [0, th]) / mp.pi
        check(f"EC4 Plackett form c={mp.nstr(c, 3)} theta={mp.nstr(th, 3)}", abs(N_direct - N_plackett) < mp.mpf(10) ** -25,
              mp.nstr(N_direct - N_plackett, 5))
    th = mp.mpf(10) ** -3
    exc = mp.quad(lambda s: mp.exp(-c * c / 2) - mp.exp(-c * c / (1 + mp.cos(s))), [0, th]) / mp.pi
    coef = c * c * mp.exp(-c * c / 2) / (24 * mp.pi)
    check(f"EC4 third-order coefficient c={mp.nstr(c, 3)}", abs(exc / th ** 3 - coef) < mp.mpf(10) ** -6 and exc > 0,
          mp.nstr(exc / th ** 3 - coef, 5))
c, th = mp.mpf(1), mp.mpf(10) ** -3
exc = mp.quad(lambda s: mp.exp(-c * c / 2) - mp.exp(-c * c / (1 + mp.cos(s))), [0, th]) / mp.pi
check("control: second-order excess coefficient for a flat interface is rejected", exc / th ** 2 < mp.mpf(10) ** -4,
      mp.nstr(exc / th ** 2, 5))
check("control: reversed sign of Exc_T is rejected", abs(-exc_T(mp.mpf(10) ** -3) / mp.mpf(10) ** -6 - beta3) > mp.mpf(1) / 100,
      mp.nstr(-exc_T(mp.mpf(10) ** -3) / mp.mpf(10) ** -6, 8))

# Flat strip of a third label (exact): excess E(|Z| - w)_+ = 2 psi(w), lambda_F = sqrt(2 pi) psi(w).
psi = lambda t: phi(t) - t * Phibar(t)
w0 = 2 * mp.sqrt(2) * mp.erfinv(mp.mpf(1) / 3)                       # 2 Phi^{-1}(2/3)
check("strip winner width: midline scores tie at w0", abs((2 * Phi(w0 / 2) - 1) - Phibar(w0 / 2)) < TOL, mp.nstr(w0, 10))
direct = 2 * mp.quad(lambda z: (z - w0) * phi(z), [w0, mp.inf])
check("strip excess E(|Z|-w)_+ = 2 psi(w)", abs(direct - 2 * psi(w0)) < TOL, mp.nstr(direct - 2 * psi(w0), 5))
lam0 = mp.sqrt(2 * mp.pi) * psi(w0)
check("strip lambda_F(w0) = .2700 and lambda_F(0) = 1",
      abs(lam0 - mp.mpf("0.2700")) < mp.mpf("0.00005") and abs(mp.sqrt(2 * mp.pi) * psi(0) - 1) < TOL, mp.nstr(lam0, 8))

# EC6: transfer from the proved range rho <= 1791/2000 by angle subadditivity.
NTc = lambda th: 3 * th / (2 * mp.pi) - exc_T(th)                      # N_T from (D0)
T0 = mp.acos(mp.mpf(1791) / 2000)
check("EC6 Theta_0 = .46124", abs(T0 - mp.mpf("0.46124")) < mp.mpf("0.000005"), mp.nstr(T0, 10))


def dNT(th):                                                           # (D3)
    return (3 / (2 * mp.pi) - 3 * th / (2 * mp.pi ** 2)
            + 3 * mp.sin(th) / (2 * mp.pi * mp.sqrt(1 - mp.cos(th) ** 2 / 4))
            * (mp.mpf(1) / 4 - mp.asin(mp.cos(th) / 2) / (2 * mp.pi)))


worst = max(abs(dNT(t) - mp.diff(NTc, t)) for t in [mp.mpf(k) / 10 for k in range(1, 16)])
check("EC6 (D3) is the derivative of (D0)", worst < mp.mpf(10) ** -25, mp.nstr(worst, 5))
check("EC6 N_T increasing: (D3) > 0 on samples", min(dNT(mp.pi / 2 * k / 200) for k in range(1, 201)) > 0, "")
K = 4000
grid = [T0 + T0 * k / K for k in range(K + 1)]
lb = min(NTc(grid[k]) / grid[k + 1] for k in range(K))
check("EC6 bracket: N_T(Theta)/Theta >= .44860 on [Theta_0, 2 Theta_0]", lb >= mp.mpf("0.44860"), mp.nstr(lb, 10))
check("EC6 constants .9395 and .0289", 2 * mp.pi / 3 * mp.mpf("0.44860") > mp.mpf("0.9395")
      and 3 / (2 * mp.pi) - mp.mpf("0.44860") < mp.mpf("0.0289"), "")
lim = 2 * mp.pi / 3 * NTc(T0) / T0
check("EC6 small-angle ratio limit .9707", abs(lim - mp.mpf("0.9707")) < mp.mpf("0.00005"), mp.nstr(lim, 8))
a3 = mp.sqrt(2) * mp.erfinv(mp.mpf(1) / 3)
borell = mp.exp(-a3 ** 2 / 2)
direct = 3 * (Phibar(a3) - mp.quad(lambda x: phi(x) * Phibar((a3 - mp.cos(mp.mpf(10) ** -4) * x) / mp.sin(mp.mpf(10) ** -4)),
                                    [a3, a3 + mp.mpf(10) ** -3, a3 + 1, mp.inf])) / NTc(mp.mpf(10) ** -4)
check("EC6 cellwise Borell ratio e^{-Phi^{-1}(2/3)^2/2} = .9114", abs(borell - mp.mpf("0.9114")) < mp.mpf("0.00005")
      and abs(direct - borell) < mp.mpf(10) ** -3, f"{mp.nstr(borell, 8)}, direct {mp.nstr(direct, 8)}")
th = T0 * (1 - mp.mpf(10) ** -6)
bad = NTc(2 * th) / (2 * NTc(th))
check("control: a uniform ratio .97 is rejected near Theta_0", bad < mp.mpf("0.97"), mp.nstr(bad, 8))

print("PASS" if not fails else f"FAILED: {fails}")
sys.exit(1 if fails else 0)
