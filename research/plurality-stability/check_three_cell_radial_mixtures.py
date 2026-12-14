"""Common radial residuals and the balanced three-cell comparison through .90365."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
from itertools import permutations

from flint import arb, arb_mat, ctx

import check_three_cell_joint_angular_mixtures as jam
from check_three_cell_d900_exterior_0890 import DIRECTION, EDGES, REF
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows

ms, A, C = jam.ms, jam.A, jam.C
B, RIGHT = Q(".90365"), Q(".9037")
REL, ABS = Q(".0507"), Q(".0000691")
ALPHA, GAMMA = Q(".477"), Q(".0167")
CUTOFF = Q(".0128")
N = len(DIRECTION)
ORDERS = list(permutations(range(3)))


def probe():
    assert N == 48 and REF == Q(".9") and jam.SCALE == 2**24
    return arb_mat([[enclose(Q(v, jam.SCALE) * REF**j)] for j, v in enumerate(DIRECTION, 1)])


@cache
def form(schedule, tail, tau):
    weighted = []
    for left, right, coefficient, near in sharp_rows(A, True):
        for i, (start, c) in enumerate(schedule):
            lo = max(left, start)
            stop = schedule[i+1][0] if i+1 < len(schedule) else None
            hi = right if stop is None else stop if right is None else min(right, stop)
            if hi is None or lo < hi:
                assert c > tail
                weighted.append((lo, hi, coefficient * enclose(c-tail), near))
    gram, _ = sharp_gram(weighted, A, N)
    scale = arb_mat([[enclose(A**(i+1)) if i == j else 0 for j in range(N)] for i in range(N)])
    eye = arb_mat([[int(i == j) for j in range(N)] for i in range(N)])
    d = probe()
    return scale * (gram.inv() - eye) * scale + enclose(tau) * d * d.transpose()


@cache
def integrals():
    cols = []
    for edge in EDGES[:-1]:
        t = -enclose(edge).log()
        values = laguerre_values(t, N)
        cols.append([enclose(edge) * (a-b) for a, b in zip(values[:-1], values[1:], strict=True)])
    cols.append([arb(0)] * N)
    return arb_mat([[b-a for a, b in zip(u, v, strict=True)]
                    for u, v in zip(cols[:-1], cols[1:], strict=True)]).transpose()


def dot(x, y):
    return sum((x.transpose() * y)[j, j] for j in range(3))


@cache
def singles():
    return jam.packets_at_a()[0]


@cache
def radial(index):
    i, j = divmod(index, 6)
    packet, _ = singles()[i]
    schedule = tuple(tuple(map(Q, step)) for step in packet["schedule"])
    h = form(schedule, Q(packet["tail"]), Q(packet["tau"]))
    template = arb_mat([[enclose(Q(row[k])) for k in ORDERS[j]] for row in packet["radial_test"]])
    z = integrals() * template
    hz = h * z
    return h, hz, dot(z, hz)


def correction(weights, x, y):
    # Evaluate the dual at the multiplier for the box center, then
    # round each coefficient upwards. Both box coordinates are nonnegative.
    ctx.prec = 512
    h, g, cost = arb_mat(N, N), arb_mat(N, 3), arb(0)
    total = sum(v for i, v in weights)
    assert total > 0
    for i, v in weights:
        assert 0 <= i < 156 and v >= 0
        hi, gi, ci = radial(i)
        w = enclose(Q(v, total))
        h += hi * w
        g += gi * w
        cost += ci * w
    d = probe()
    center = arb_mat([[enclose(x), enclose(y-x), -enclose(y)]])
    solution = h.solve(arb_mat([a+b for a, b in zip(g.tolist(), d.tolist(), strict=True)]))
    u = arb_mat([r[:3] for r in solution.tolist()])
    v = arb_mat([[r[3]] for r in solution.tolist()])
    denom = (d.transpose() * v)[0, 0]
    assert denom > 0
    q = (center - d.transpose() * u) * (1 / denom)
    intercept = dot(g + d*q, u + v*q) - cost
    coeff = [intercept, 2*(q[0, 1]-q[0, 0]), 2*(q[0, 2]-q[0, 1])]
    return [Q(int((a.upper()*10**16).ceil().unique_fmpz()), 10**16) for a in coeff] + [0]*5


def inner(case):
    lo, hi, grouped, reserve = case
    data = ms.read("contact_9025")["annuli"][0]
    witness = data["witness"]
    schedule = []
    for u, c in witness["schedule"]:
        extra = -40 if u == 165 else -20 if u in (45, 55, 65) else 150
        schedule.append([u, str(min(Q(".995"), Q(c) + Q(extra, 10000)))])
    record = dict(data, witness=dict(witness, schedule=schedule, tau=".65498757"),
                  rate=str(RIGHT), width=480, density=1100, tail=".0007454477",
                  bounds=[lo, hi], grouped_contrasts=grouped, reserve=reserve)
    x, y, sector, r = ms.band.evaluate_inner((record, RIGHT))
    assert (x, y, sector, r) == (Q(lo), Q(hi), (0, 1), Q(reserve))
    print("verified inner", case, flush=True)


LARGE, DEFICIT = Q(".04"), Q(".0000698")


def spectrum(rows, distances):
    x, y = Q(".0247"), Q(".0345")
    weights = [(84, 293654), (72, 381142), (90, 325204)]
    row = jam.combine(rows, distances, weights)
    change = correction(weights, x, y)
    assert row[3:5] == [0, 0] and row[6:] == [0, 0]
    z = [1, x, y, 0, 0, 2*(x*x+y*y-x*y), 0, 0]
    a = sum(p*q for p, q in zip(row, z, strict=True))
    b = sum(p*q for p, q in zip(change, z, strict=True))
    assert a > -Q(".000062") and b < -Q(".000011") and a+b < -Q(".00007285")
    print("JAM3 point", float(a), float(b), flush=True)
    for d, n, bound in [(Q(".92"), 256, Q(".023824")), (Q(".95"), 512, Q(".008777"))]:
        tail = Q(2, 3)*d**(n-1)*(n-(n-1)*d)/(1-d)**2
        assert (bound + tail)*A*(1-A*A)*(d-A) < DEFICIT
    assert 15/(64*arb.pi()**2) < enclose(Q(".023824"))


def endpoints():
    ctx.prec = 256
    v, u = Q(".9476"), Q(".42")
    h, k, ell, delta = map(Q, ("6.205367", ".413991", "5.838913", ".015406"))
    w = 2*v*v-1
    gap = B-A
    assert 0 < w < v and 0 < u < A < B < RIGHT < C < v < 1 and 0 < h*gap < 1
    for n in range(1, 50):
        odd = delta * (Q(n == 1, 2) - int(n == 3))
        assert (B**n-A**n)/gap + h*A**n < k*u**n + ell*(2*v**n-w**n) + odd, n
    assert (50/B+h)*(B/v)**50 < ell and 51*B < 50*v
    ta = simplex_terms(enclose(A))[0]
    tb, db, _ = simplex_terms(enclose(B))
    charge = (enclose(k)*simplex_terms(enclose(u))[0] + enclose(2*ell/3)
              + enclose(delta*27/64)/arb.pi())
    slack = tb - enclose(1-h*gap)*(ta-enclose(ABS)) - enclose(gap)*charge
    assert slack > enclose(Q(".0000002"))
    assert ta - enclose(ABS) < tb - enclose(gap)*db
    s0 = ms.noise(A)
    t = (s0-ms.noise(B))/(s0-ms.noise(C))
    t1 = (s0-ms.noise(RIGHT))/(s0-ms.noise(C))
    assert 0 < t < t1 < 1
    assert enclose(Q(".02422"))*t1*t1 < enclose(Q(".0255"))*s0
    assert t*ms.noise(C)/((1-t)*s0) < enclose(ALPHA)
    assert t*enclose(Q(".02422"))/s0 < enclose(GAMMA)
    assert GAMMA < min(jam.av.REL, jam.av.ABS/Q(".05")**2)
    z = (s0-ms.noise(B))/(s0-ms.noise(Q(".9165")))
    assert (1-z)*s0*enclose(REL) > z*enclose(Q(".2753"))
    print("secant slack", slack.lower(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cover-only", action="store_true", help="assume the new inner comparisons")
    args = parser.parse_args()
    endpoints()
    cases = [("0", ".003", False, ".037"), (".003", ".006", False, ".022"),
             (".006", ".012", False, ".006"), (".012", str(CUTOFF), True, ".002")]
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [] if args.cover_only else [pool.submit(inner, case) for case in cases]
        bank = jam.bank()
        spectrum(*bank[:2])
        jam.cover(*bank, cutoff=LARGE, rel=None, absolute=DEFICIT, correction=correction)
        jam.cover(*bank, cutoff=CUTOFF, rel=REL, absolute=ABS,
                  alpha=ALPHA, gamma=GAMMA, correction=correction)
        for job in jobs:
            job.result()
    print("Verified through", B, flush=True)
