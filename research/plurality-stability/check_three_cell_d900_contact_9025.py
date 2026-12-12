"""Directed D900 reserves, two product covers and rotation tests through .9025."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import arb, ctx

import check_three_cell_d900_band_slabs as band
import check_three_cell_d900_global_prices as prices
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

DATA = Path(__file__).with_name("three_cell_d900_contact_9025.json.xz")
A, B, C = map(Q, (".9005", ".900625", ".9025"))
MARGIN = Q(".00000575")
OUTER = Q(".097")


def left_inner(x, y, s, upper, size):
    # The first nine annular records plus the strengthened tenth.
    return (20000**2*upper <= (469*size)**2 or
            (10000**2*upper <= (259*size)**2 and 100*(x-s) >= 83*(y+s)))


def right_inner(x, y, s, upper, size):
    return upper*OUTER.denominator**2 < (size*OUTER.numerator)**2


def assemble(data):
    base = prices.load()
    assert prices.RATE == A and len(base["joint"]) == 31
    record = dict(base["single"][15][0], resolution=data["resolution"])
    base["single"][15] = [record, data["single_cap"]]
    for i, j in data["pairs"]:
        base["recipes"].append(["mix_tau", i, j, "1/2"])
    joint = [r for r, _ in base["joint"]] + data["new"]
    left = list(zip(data["new"][:5], data["left_caps"], strict=True))
    base["joint"].extend(left)
    right = [(dict(joint[int(i)], rate=str(C), tail=".000025"), cap)
             for i, cap in data["right_caps"].items()]
    jobs = [(A, "single", record, data["single_cap"])]
    jobs += [(A, "joint", packet, cap) for packet, cap in left]
    jobs += [(C, "joint", packet, cap) for packet, cap in right]
    jobs += [(C, "single", packet, cap) for packet, cap in data["right_single"] + data["ring"]]
    assert len(jobs) == 44
    return base, right, jobs


def verify(job):
    rate, kind, packet, cap = job
    value = (prices.joint_cost(packet, rate) if kind == "joint"
             else prices.evaluate((rate, packet)))
    assert value <= Q(cap), (rate, kind, value, cap)
    print("verified", rate, kind, cap, flush=True)


def middle(records, lower, upper, cap):
    # Convex prices on first-moment squares meeting the closed annulus.
    rows = []
    for packet, bound in records:
        i, j, k = sorted(Q(v, prices.SCALE) for v in packet["price"]["eta"])
        tau = Q(packet["tau"])
        assert tau > 0
        rows.append((Q(bound), i-j, j-k, tau))

    def visit(x, y, s):
        if x-s > 2*(y+s) or y-s > 2*(x+s):
            return 1
        e = 2*(x*x+y*y-x*y)
        h, k = 4*x-2*y, 4*y-2*x
        radius = s*(abs(h)+abs(k)+6*s)
        if e+radius < lower**2 or e-radius > upper**2:
            return 1
        for w, i, j, tau in rows:
            error = s*(abs(i+tau*h)+abs(j+tau*k)+6*tau*s)
            if w+i*x+j*y+tau*e+error <= cap:
                return 1
        assert s > Q(1, 2**25), (x, y)
        return sum(visit(x+i, y+j, s/2) for i in (-s/2, s/2) for j in (-s/2, s/2))

    assert upper < Q(1, 8)
    side = Q(1, 16)
    print("first moment cover", lower, upper, cap, "leaves", visit(side, side, side))


def covers(base, right, records, ring):
    assert Q(2, 9)*sum(v*v for v in prices.joint.directions()[1]) < Q(1, 4)
    left = prices.price_rows(base)
    prices.cover(*left, margin=Q(".0000062"), inner=left_inner)
    prices.cover(*left, margin=Q(".0000078"),
                 inner=lambda x, y, s, upper, size: 200**2*upper < (7*size)**2)
    prices.cover([], *prices.joint_rows(right), margin=Q(".000006"), inner=right_inner)
    for lo, hi, cap, reserve in [(".01675", ".019", ".00009", ".00000709"),
                                 (".019", ".035", ".000061", MARGIN)]:
        middle(records, Q(lo), Q(hi), Q(cap))
        assert (B-A)*Q(cap) + Q("5.5")*(B-A)*(C-B)*(C-A)/2 < (C-B)*Q(reserve)

    middle(ring, Q(".039"), Q(".044"), -Q(".0000005"))
    band_r = arb(".9015 +/- .001")
    assert band_r.contains(enclose(A)) and band_r.contains(enclose(C))
    assert 10*simplex_terms(band_r)[2] < 55
    assert Q(55, 10)*(C-A)**2/8 < min(MARGIN, Q(".000006"))


def cuts():
    ctx.prec = 200
    v, s, h, k, f = map(Q, (".9464", ".42", "6.08844", ".44200", "5.71769"))
    w = 2*v*v - 1
    assert 0 < w < v
    for n in range(1, 50):
        assert (n/B + h)*B**n < k*s**n + f*(2*v**n - w**n)
    assert (50/B + h)*(B/v)**50 < f and 51*B < 50*v
    ta, pa, _ = simplex_terms(enclose(A))
    cap = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3) - enclose(h)*ta
    assert cap < enclose(Q("1.09616")) and pa > enclose(Q("1.03468"))
    assert Q(".06148")*(B-A) < Q(".0000078")
    print("upper slope at B for centered value >= T(A):", cap.upper())

    v, s, h, d, k, f = map(Q, (".914", ".001", "88.29353", "16.59928", "1613.36927", "81.80971"))
    w = 2*v*v - 1
    assert 0 < w < v

    def remainder(n):
        return 2*((A/C)**n - 1 + n*(C-A)/C)/(C-A)**2

    for n in range(1, 50):
        assert remainder(n) > h + d*n/C - k*(s/C)**n - f*(2*(v/C)**n - (w/C)**n)
    assert remainder(50) > h + d*50/C and remainder(51)-remainder(50) > d/C
    base = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3)
    eps = Q(".00025")
    surplus = arb(1)
    for i in range(256):
        lo, hi = (A + (C-A)*j/256 for j in (i, i+1))
        r = enclose((lo+hi)/2) + arb(0, enclose((hi-lo)/2))
        t, p, _ = simplex_terms(r)
        # Uniform upper on T'' from A to hi.
        u = enclose((A+hi)/2) + arb(0, enclose((hi-A)/2))
        q = simplex_terms(u)[2]
        lower = enclose(h)*t + enclose(d/C)*r*(p-enclose(eps)) - base
        loss = enclose((hi-A)**2/2)*max(arb(0), (q-lower).upper()) + enclose((hi-A)*eps)
        surplus = min(surplus, (enclose(MARGIN)-loss).lower())
    print("reverse tangent surplus for slope excess <= 0.00025:", surplus)
    assert surplus > enclose(Q(".0000000959"))

    # Propagate a tie at or before r0 by integrating (gain / (r-A))'.
    r0 = Q(".9016")
    average = arb(0)
    for i in range(256):
        lo, hi = (r0 + (C-r0)*j/256 for j in (i, i+1))
        r = enclose((lo+hi)/2) + arb(0, enclose((hi-lo)/2))
        t, p, q = simplex_terms(r)
        # t'' is increasing by Hermite positivity.
        kappa = (q - enclose(h)*t - enclose(d/C)*r*p + base)/2
        average += kappa.upper()/256
    print("mean relative gain loss coefficient at most", average.upper())
    assert average < enclose(Q("1.313"))
    minimum = MARGIN*((C-A)/(r0-A)-1) - Q("1.313")*(C-A)*(C-r0)
    assert minimum > Q(".00000234")
    print("necessary gain at .9025 after contact by .9016 exceeds", minimum)


def inner(data, replay):
    ctx.prec = 256
    previous = json.loads(band.files(A)[0].read_text())
    assert Q(previous["rate"]) == A
    records = [dict(previous["ball"], rate=str(C), reserve=".0277"), *data["annuli"]]
    cells = band.cells(records)
    assert [r[:3] for r in cells] == [(Q(lo), Q(hi), (0, 1)) for lo, hi in
                                      [("0", ".006"), (".006", ".012"), (".012", ".01675")]]
    # SB1. A right reserve alone already works on the first two cells.
    debit = band.slab(A, C)[0]
    left = band.cells([previous["ball"], *previous["point"]])
    for (lo, hi, sector, reserve), other in zip(cells, left):
        assert other[:3] == (lo, hi, sector) and reserve > 0
        assert (enclose(other[3])*band.noise(A)).sqrt() + (enclose(reserve)*band.noise(C)).sqrt() > debit.sqrt()
    assert Q(".16859")*Q(".01675")**2 > Q(".0000473")
    tenth = dict(previous["point"][9], width=1002, density=2500, reserve=".01047")
    left[10] = band.cells([tenth])[0]
    assert arb(2*arb.pi()/9).cos() < enclose(Q(".83"))*(arb.pi()/9).cos()
    radii = [".01675", ".019", ".020", ".0215", ".02345", ".0259"]
    assert left[3][0] <= Q(".01675") and left[3][1] >= Q(".019") and left[3][2] == (0, 1)
    assert left[3][3]*Q(".01675")**2 > Q(".00000709")
    for j, (lo, hi) in enumerate(zip(radii, radii[1:])):
        sectors = [(Q(0), Q(1))] if j < 3 else [(Q(i, 3), Q(i+1, 3)) for i in range(3 if j == 3 else 2)]
        for sector in sectors:
            assert any(a <= Q(lo) < Q(hi) <= b and sector == sec and reserve*Q(lo)**2 >= MARGIN
                       for a, b, sec, reserve in left[3:11]), (lo, hi, sector)
    print("annuli checked, chord debit", debit.upper(), flush=True)
    if replay:
        for record in records:
            band.evaluate_inner((record, C))
        band.evaluate_inner((tenth, A))


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cover-only", action="store_true", help="assume directed costs and inner reserves")
    args = parser.parse_args()
    data = json.loads(lzma.decompress(DATA.read_bytes()))
    base, right, jobs = assemble(data)
    cuts()
    if args.cover_only:
        print("conditional on stored bounds")
        inner(data, False)
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            result = [pool.submit(verify, job) for job in jobs]
            inner(data, True)
            for future in result:
                future.result()
    covers(base, right, data["right_single"], data["ring"])
