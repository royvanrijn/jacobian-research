"""Directed common radial and angular tests down to zero first moment."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import ctx
import check_three_cell_d900_band_slabs as band
import check_three_cell_d900_signed_band_0920 as signed

DATA = Path(__file__).with_name("three_cell_d900_inner_0920.json")
RADIUS = Q(".001")
TAIL = Q(".000313")
DEGREE = 64
GRID = 480
DENSITY = 1000


def verify_endpoint(k):
    ctx.prec = 640
    data = json.loads(DATA.read_text())
    rate, tau, gamma, xi, steps = data["rows"][k-4]
    r = Q(rate)
    assert r == band.TP.EDGES[k]
    inner = band.inner
    direction = tuple(band.probe()) + (0,)*(DEGREE-len(band.probe()))
    row = band.sharp_rows(r, fine=True)
    schedule = [(Q(u, 100)**2, Q(c)) for u, c in data["schedule"]]
    band.verify_annular_gram(r, DEGREE, band.probe_vector(direction, DEGREE, r, band.PROBE),
                             Q(tau), schedule, TAIL, True)
    witness = dict(c=data["schedule"][0][1], tau=tau, gamma=gamma, xi=xi, eta=".34",
                   schedule=data["schedule"], cuts_numerator=data["cuts"],
                   core_numerator=6, core_steps=[6]*16, degrees=1, tail_numerator=54,
                   steps_denominator=2**24, steps_numerator=steps,
                   mode_steps_numerator=[steps]*16,
                   radial_steps_denominator=2**24, radial_steps_numerator=steps)
    inner.configure_comparison(group_diagonal=True, common_contrasts=True, moment_arcs=0)
    inner.configure_width_grid(GRID, Q(1, 20), diagonal_degrees=56)
    inner.load_case(r, r, witness, probe=(direction, band.PROBE), radial_row=row,
                    signed_remainder=True)
    inner.configure_radial_residual(witness, r, direction, band.PROBE, TAIL, row, physical=True)
    value = inner.run_test(band.enclose(r), band.enclose(r), band.enclose(RADIUS), DENSITY,
                           lower_radius=None)
    reserve = [".096", ".079", ".064", ".043", ".026"][k-4]
    assert value < -band.enclose(Q(reserve))
    print("verified endpoint", r, "reserve", reserve, flush=True)


def consequences():
    ctx.prec = 500
    # SC92 with possible gain >= -.001 b^2 and the same radial fraction.
    j, q = Q("13.48"), Q("17.2")
    assert Q(".681") < Q(".0498")*Q("1.015")*j
    assert j+Q(".13")*(q-j) < 14
    for k in range(3, 8):
        t1, t2, c, _ = band.TP.WITNESSES[k]
        assert c*j+t1+t2*Q(".641")/Q(".06") < q
        for a, b, w, origin in signed.ap.lower_rows(band.TP.EDGES[k], 1):
            scale = band.arb(1) if origin or b is None or b >= 1 else band.enclose(b).sqrt()
            assert w > scale/50
    # Direct interval evaluation of the physical polynomial on [0,22].
    inner = band.inner
    p = tuple(band.probe())
    inner.RADIAL_ROW = []
    inner.PHI_POLY = [
        sum(band.arb(p[j-1])/2**24*band.enclose(band.PROBE)**j*(-1)**k*
            inner.comb(j, k)/inner.factorial(k) for j in range(max(1, k), len(p)+1))
        for k in range(len(p)+1)]
    center = Q(".67")
    for i in range(2200):
        v = inner.univ_phi(band.enclose(Q(i, 100)), band.enclose(Q(i+1, 100)))
        assert abs(v-band.enclose(center)) < band.enclose(Q("1.35"))
    norm2 = center**2+sum((Q(c, 2**24)*band.PROBE**j)**2 for j, c in enumerate(p, 1))
    bound = (band.arb(2).sqrt()*band.enclose(Q("1.35")*Q(".0005")) +
             (band.enclose(Q(2, 3)*norm2)).sqrt()*band.arb(-11).exp())
    assert bound < band.enclose(RADIUS)
    assert Q(".16859")*RADIUS**2 > Q("1.68e-7")
    print("verified interpolation and circular mass cutoffs", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    assert __debug__
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(verify_endpoint, range(4, 9)))
    consequences()
