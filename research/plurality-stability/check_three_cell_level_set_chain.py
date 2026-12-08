"""Closed-form controls for THREE_CELL_LEVEL_SET_CHAIN.md (LS2-LS4, TR1-TR4).

The proofs in the note are analytic; this script only evaluates the closed forms they use,
in mpmath at 40 digits, and rejects six incorrect variants.  It does not replay the grid
experiment (see explore_three_cell_level_set_chain.py) and proves nothing by itself.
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

print("PASS" if not fails else f"FAILED: {fails}")
sys.exit(1 if fails else 0)
