"""Closed-form controls for THREE_CELL_TWO_SCALE_EXCESS.md (TS0-TS3).

The proofs in the note are analytic.  This script checks the finite label identity behind
(TS0), evaluates the simplex quantities from the closed form (D0) in mpmath at 40 digits,
reproduces the table, and checks the scalar algebra of TS2 and TS3.  It rejects three
incorrect variants.  It does not replay the Monte Carlo run and proves nothing by itself.
"""
import itertools
import random
import sys
import mpmath as mp

mp.mp.dps = 40
fails = []


def check(name, ok, detail):
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}")
    if not ok:
        fails.append(name)


def NT(t):
    t = mp.mpf(t)
    return mp.mpf(2) / 3 - (3 / (4 * mp.pi ** 2)) * ((mp.pi - t) ** 2 - mp.acos(mp.cos(t) / 2) ** 2)


def exc(t):
    return 3 * mp.mpf(t) / (2 * mp.pi) - NT(t)


def W(t):
    return 2 * NT(t) - NT(2 * mp.mpf(t))


# (TS0): label identity on all 27 triples, and the weight comparison used in TS1.
triples = list(itertools.product(range(3), repeat=3))
lhs = lambda a, b, c: (a != b) + (b != c) - (a != c)
rhs = lambda a, b, c, wr=2: wr * (a == c != b) + (len({a, b, c}) == 3)
check("TS0 label identity", all(lhs(*t) == rhs(*t) for t in triples), "27 triples")
check("TS1 weight", all(rhs(*t) >= ((t[0] != t[1]) and (t[2] != t[1])) for t in triples),
      "both neighbours differ implies weight at least 1")
check("reject return weight 1", any(lhs(*t) != rhs(*t, wr=1) for t in triples), "identity fails")

# (TS0'): W_T = Exc_T(2 theta) - 2 Exc_T(theta), and the wrong factor 4.
t0 = mp.mpf("0.3")
check("TS0' simplex", abs(W(t0) - (exc(2 * t0) - 2 * exc(t0))) < mp.mpf(10) ** -35, mp.nstr(W(t0), 12))
check("reject factor 4", abs(W(t0) - (exc(2 * t0) - 4 * exc(t0))) > mp.mpf(10) ** -4, "differs")

beta3 = mp.limit(lambda t: exc(t) / t ** 2, 0)
check("beta_3", abs(beta3 - mp.mpf("0.0300468131")) < mp.mpf(10) ** -9, mp.nstr(beta3, 12))
check("W_T/theta^2 -> 2 beta_3", abs(W(mp.mpf(10) ** -4) / mp.mpf(10) ** -8 - 2 * beta3) < mp.mpf(10) ** -8, "theta=1e-4")
check("sqrt(pi/2) beta_3", abs(mp.sqrt(mp.pi / 2) * beta3 - mp.mpf("0.0377")) < mp.mpf("5e-5"),
      mp.nstr(mp.sqrt(mp.pi / 2) * beta3, 8))

# Table.
const = lambda t: 324 * mp.cos(t) ** 2 * W(t) / (mp.pi * mp.sin(t) ** 2)
eta_T = lambda t: exc(2 * mp.mpf(t)) / (2 * exc(t)) - 1
table = {
    "0.01": ("0.99995", "0.060095", "1.000026", "6.1974"),
    "0.1": ("0.99500", "0.060280", "1.002651", "6.1754"),
    "0.2": ("0.98007", "0.060842", "1.010674", "6.1082"),
    "0.3": ("0.95534", "0.061798", "1.024277", "5.9945"),
    "0.4": ("0.92106", "0.063173", "1.043821", "5.8317"),
    "0.45": ("0.90045", "0.064030", "1.055977", "5.7307"),
}
limit = 648 * beta3 / mp.pi
for key, row in table.items():
    t = mp.mpf(key)
    vals = (mp.cos(t), W(t) / t ** 2, eta_T(t), const(t))
    shown = (mp.nstr(vals[0], 5), mp.nstr(vals[1], 5), mp.nstr(vals[2], 7), mp.nstr(vals[3], 5))
    if row is None:
        print(f"     row theta={key}: rho={float(vals[0]):.5f} W/theta^2={float(vals[1]):.6f} "
              f"eta_T={float(vals[2]):.6f} const={float(vals[3]):.4f}")
        ok = True
    else:
        tol = (mp.mpf("6e-6"), mp.mpf("6e-7"), mp.mpf("6e-7"), mp.mpf("6e-5"))
        ok = all(abs(v - mp.mpf(r)) < e for v, r, e in zip(vals, row, tol))
    check(f"table theta={key}", ok and vals[2] > 1 and vals[3] < limit, " ".join(shown))
check("TS2 limit 648 beta_3/pi", abs(limit - mp.mpf("6.198")) < mp.mpf("5e-4"), mp.nstr(limit, 8))

# TS2: cone integral over the disk and the resulting constant, for tau = 0 and tau = 1/20.
for tau in (mp.mpf(0), mp.mpf(1) / 20):
    th = mp.mpf("0.25")
    rho, sig = mp.cos(th), mp.sin(th)
    a = mp.mpf(1) / 3 - 2 * tau
    Lam = rho / (sig * mp.sqrt(2 * mp.pi))
    r = a / (2 * Lam)
    integral = mp.quad(lambda s: (a - 2 * Lam * s) * 2 * mp.pi * s, [0, r])
    check(f"TS2 cone integral tau={mp.nstr(tau, 3)}", abs(integral - mp.pi * a * r ** 2 / 3) < mp.mpf(10) ** -30,
          mp.nstr(integral, 10))
    c1 = 6 / (a * r ** 2)                       # sum of weights <= c1 * W_T
    c2 = 12 * rho ** 2 / (mp.pi * a ** 3 * sig ** 2)
    check(f"TS2 constant tau={mp.nstr(tau, 3)}", abs(c1 - c2) < mp.mpf(10) ** -30 * c2, mp.nstr(c2, 10))
    full = 2 / (a * r ** 2)                     # wrong: integrates the constant a over the whole disk
    check(f"reject full-disk constant tau={mp.nstr(tau, 3)}", abs(full - c2) > c2 / 2, "differs by factor 3")

# TS3: algebra on random admissible values.  Unknowns: d = c theta (P_A - P_T) >= 0, Exc_A(theta),
# Exc_A(2 theta).  Constraints: (H2) E2 <= 2 d + T2, (NS) E2 >= 2 (1+eta) E1, (H1) d <= E1 - T1.
random.seed(7)
worst1 = worst2 = mp.mpf(-1)
count = 0
while count < 20000:
    th = mp.mpf(random.uniform(0.02, 0.75))
    T1, T2 = exc(th), exc(2 * th)
    eta = mp.mpf(random.uniform(0.01, 1.0))
    d = mp.mpf(random.uniform(0, 0.2))
    E2 = mp.mpf(random.uniform(0, 1)) * (2 * d + T2)           # (H2)
    E1 = mp.mpf(random.uniform(0, 1)) * E2 / (2 * (1 + eta))    # (NS)
    count += 1
    worst1 = max(worst1, E1 - (d / (1 + eta) + T2 / (2 * (1 + eta))))
    if d <= E1 - T1:                                            # (H1)
        worst2 = max(worst2, d - (T2 - 2 * (1 + eta) * T1) / (2 * eta))
check("TS3 first bound", worst1 <= mp.mpf(10) ** -30, "20000 random admissible values")
check("TS3 second bound", worst2 <= mp.mpf(10) ** -30, "subset with (H1)")

# TS4: the unconditional range.
check("TS4 range", abs(mp.sqrt(mp.mpf(1899) / 2000) - mp.mpf("0.97442")) < mp.mpf("5e-6")
      and abs(2 * mp.sqrt(mp.mpf(1899) / 2000) ** 2 - 1 - mp.mpf(899) / 1000) < mp.mpf(10) ** -35,
      mp.nstr(mp.sqrt(mp.mpf(1899) / 2000), 10))

# TS5: the two identities, and the doubling ratio of the simplex three-point mass.
random.seed(11)
worst = mp.mpf(0)
for _ in range(2000):
    th = mp.mpf(random.uniform(0.02, 0.78))
    nh, n1, n2 = (mp.mpf(random.uniform(0, 1)) for _ in range(3))      # N_A at th/2, th, 2 th
    lhs1 = (2 * n1 - n2) - W(th)
    lhs2 = (2 * nh - n1) - W(th / 2)
    worst = max(worst, abs(lhs1 - (2 * (n1 - NT(th)) - (n2 - NT(2 * th)))),
                abs(lhs2 - (2 * (nh - NT(th / 2)) - (n1 - NT(th)))))
check("TS5 identities", worst < mp.mpf(10) ** -30, "2000 random values")
for th, val in (("0.05", "4.0023"), ("0.2267", "4.0481"), ("0.3", "4.0849"), ("0.4", "4.1532"), ("0.4533", "4.1987")):
    k = W(mp.mpf(th)) / W(mp.mpf(th) / 2)
    check(f"TS5 kappa({th})", abs(k - mp.mpf(val)) < mp.mpf("6e-5") and 4 < k < mp.mpf("4.2"), mp.nstr(k, 10))
# Two cells: the halfplane has N(theta) = theta/pi, computed here from the conditional normal law.
worst = mp.mpf(0)
for th in ("0.1", "0.3", "0.6", "1.2"):
    th = mp.mpf(th)
    rho, sig = mp.cos(th), mp.sin(th)
    n_half = 2 * mp.quad(lambda x: mp.npdf(x) * mp.ncdf(rho * x / sig), [-mp.inf, -8, 0])
    worst = max(worst, abs(n_half - th / mp.pi))
check("halfplane N = theta/pi", worst < mp.mpf(10) ** -25, mp.nstr(worst, 3))

print("FAILED: " + ", ".join(fails) if fails else "all checks passed")
sys.exit(1 if fails else 0)
