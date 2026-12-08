"""Closed-form controls for THREE_CELL_LEVEL_SET_CHAIN.md (LS2-LS4).

The proofs in the note are analytic; this script only evaluates the closed forms they use,
in mpmath at 40 digits, and rejects three incorrect variants.  It does not replay the grid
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

print("PASS" if not fails else f"FAILED: {fails}")
sys.exit(1 if fails else 0)
