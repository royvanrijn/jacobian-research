"""Angular variance of differently priced packets and the .9031 comparison."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations

from flint import arb_mat, ctx

import check_three_cell_d900_stopping as ms
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

START, END = Q(".9025"), Q(".9031")
REL, ABS = Q(".0255"), Q(".000042")
# Index in the WC1 right bank, amplitude and upper intercept in trillionths.
EXTRA = (
    (10, "4/5", 151419694),
    (8, "3/4", 182051038),
    (7, "3/4", 133733029),
    (10, "7/10", 116897066),
    (9, "3/4", 135369715),
    (8, "13/20", 137623937),
    (10, "13/20", 101097386),
)
FULL = ms.prices.full


def rescale(packet, factor):
    def scale(v):
        if isinstance(v, list):
            return [scale(x) for x in v]
        return round(factor*v)

    price = {key: scale(value) for key, value in packet["price"].items()}
    test = [[str(factor*Q(x)) for x in row] for row in packet["radial_test"]]
    return dict(packet, price=price, radial_test=test)


def intercept(job):
    i, packet, cap = job
    value = ms.prices.evaluate((START, packet))
    assert value <= cap, (i, value, cap)
    print("verified cap", i, cap, flush=True)


def angular_distance(pair):
    i, j = pair
    # Zero radial tests in this calculation isolate the angular variance.
    # Both original radial comparisons have already been paid separately.
    ctx.prec = 320
    distance = FULL.common_moments(i, j, Q(0))
    floor = int((distance.lower()*10**13).floor().unique_fmpz())
    return i, j, Q(max(0, floor), 10**13)


def bank(workers, reuse):
    old = ms.read("weighted")["right"]
    packets, caps = map(list, zip(*old, strict=True))
    caps = list(map(Q, caps))
    assert len(packets) == 19
    for i, factor, bound in EXTRA:
        packets.append(rescale(old[i][0], Q(factor)))
        caps.append(Q(bound, 10**12))
    if not reuse:
        with ProcessPoolExecutor(workers) as pool:
            list(pool.map(intercept, [(i, packets[i], caps[i]) for i in range(19, len(caps))]))
    ctx.prec = 320
    angular = [{k: v for k, v in p.items() if k != "radial_test"} for p in packets]
    FULL.make_price_bank(START, angular, caps, [])
    # Use the same initialization in each child on platforms using spawn.
    with ProcessPoolExecutor(workers, initializer=initialize, initargs=(angular, caps)) as pool:
        distances = list(pool.map(angular_distance, combinations(range(len(packets)), 2)))
    single, joint, theta = ms.bank()
    rows = []
    for packet, cap in zip(packets, caps, strict=True):
        x, y, z = sorted(Q(t, ms.prices.SCALE) for t in packet["price"]["eta"])
        rows.append((cap, x-y, y-z, Q(packet["tau"])))
    assert rows[:19] == single and all(row[3] > 0 for row in rows)
    for i, j, discount in distances:
        for k in range(1, 10):
            t = Q(k, 10)
            c, x, y, tau = [(1-t)*u+t*v for u, v in zip(rows[i], rows[j], strict=True)]
            rows.append((c-t*(1-t)*discount, x, y, tau))
    print("single prices including mixtures", len(rows), flush=True)
    return rows, joint, theta


def initialize(packets, caps):
    ctx.prec = 320
    FULL.make_price_bank(START, packets, caps, [])


def relative():
    ctx.prec = 2000
    r, n = ms.RATES[-1], 68
    assert r == Q(".9165")
    gram, cap = ms.ap.gram(r, r, n, 1, "reciprocal")
    assert ms.ap.tail(r, n, 64, cap) < enclose(Q(".0002"))
    energy = ms.ap.energy(r, r, n, 64)
    p = ms.tp.probes(r)[0]
    v = gram*arb_mat([[p[i, 0] if i < ms.tp.DEGREE else 0] for i in range(2*n)])
    tau = Q(".621")
    ms.tp.positive_pivots(enclose(Q(".93"))*gram - gram*energy*gram
                          + enclose(tau)*v*v.transpose())
    ctx.prec = 220
    charge = enclose(Q(".03017"))
    coeff = enclose(tau)*ms.noise(r) + enclose(Q(".13")*Q("1.077"))*charge
    assert coeff < enclose(Q(".2753"))
    t = (ms.noise(START)-ms.noise(END))/(ms.noise(START)-ms.noise(r))
    slack = (1-t)*enclose(REL)*ms.noise(START) - t*enclose(Q(".2753"))
    assert slack > enclose(Q(".00007"))
    print("relative slack", slack.lower(), flush=True)


def absolute():
    ctx.prec = 220
    v, u, h, k, f = map(Q, (".9476", ".42", "6.2489", ".45650", "5.86885"))
    w = 2*v*v-1
    assert 0 < w < v and 0 < u < START < END < v < 1
    for n in range(1, 50):
        assert (n/END+h)*END**n < k*u**n + f*(2*v**n-w**n)
    assert (50/END+h)*(END/v)**50 < f and 51*END < 50*v
    ta, pa, _ = simplex_terms(enclose(START))
    slope = enclose(k)*simplex_terms(enclose(u))[0]+enclose(2*f/3)-enclose(h)*ta-pa
    assert slope < enclose(Q(".0675"))
    assert (1-h*(END-START))*ABS-Q(".0675")*(END-START) > Q(".0000013")
    print("absolute slope excess", slope.upper(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=7)
    parser.add_argument("--reuse-caps", action="store_true", help="skip the seven new continuum integrations")
    args = parser.parse_args()
    absolute()
    with ProcessPoolExecutor(1) as pool:
        gram = pool.submit(relative)
        ms.cover(*bank(args.workers, args.reuse_caps), Q(".012"), REL, ABS)
        gram.result()
    print("Verified through", END)
