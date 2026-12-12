"""Small-ball continuation and rotation inequalities after the .9005 price cover."""
from fractions import Fraction as Q
import json

from flint import arb, ctx

import check_three_cell_d900_band_slabs as band
from check_three_cell_scaled_hermite_chord import enclose, simplex_terms

A, B, C = map(Q, (".9005", ".900525", ".9016"))
MARGIN = Q(".00000155")


def small_ball():
    data = json.loads(band.files(A)[0].read_text())
    assert Q(data["rate"]) == A and Q(data["radius"]) == Q(".0259")
    radius = Q(".006")
    origin = data["ball"]
    assert tuple(map(Q, origin["bounds"])) == (0, radius)
    # Use the established ball and annular reserves at A. Verify their
    # coverage and the absolute reserve away from the first ball.
    annuli = band.cells(data["point"])
    for lo, hi, sector, reserve in annuli:
        assert lo >= radius and reserve*lo**2 > MARGIN
    assert Q(".16859")*radius**2 > Q(".00000606")
    band.verify_inner_join(Q(".899"), A, band.slab(Q(".899"), A)[0],
                           json.loads(band.files(Q(".899"))[0].read_text()),
                           band.cells([origin])+annuli)
    new = dict(origin, rate=str(C), tail=".00076", reserve=".0278")
    lo, hi, sector, reserve = band.evaluate_inner((new, C))
    assert lo == 0 and hi == radius and sector == (0, 1)
    debit = band.slab(A, C)[0]
    assert debit < band.noise(C)*enclose(reserve)
    print("small ball through", C, "right reserve coefficient", reserve, "debit", debit.upper())


def cuts():
    ctx.prec = 200
    v, s, h, k, f = map(Q, (".9451", ".454", "6.35168", ".57863", "5.85009"))
    w = 2*v*v - 1
    assert 0 < w < v
    for n in range(1, 50):
        assert (n/B + h)*B**n < k*s**n + f*(2*v**n - w**n)
    assert (50/B + h)*(B/v)**50 < f and 51*B < 50*v
    ta, pa, _ = simplex_terms(enclose(A))
    cap = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3) - enclose(h)*ta
    assert cap < enclose(Q("1.0952")) and pa > enclose(Q("1.0346"))
    assert Q(".0606")*(B-A) < MARGIN
    print("upper slope at B for centered value >= T(A):", cap.upper())

    v, s, h, d, k, f = map(Q, (".9132", ".001", "87.95935", "16.56651", "1646.27155", "81.3309"))
    w = 2*v*v - 1
    assert 0 < w < v
    def remainder(n):
        return 2*((A/C)**n - 1 + n*(C-A)/C)/(C-A)**2
    for n in range(1, 50):
        assert remainder(n) > h + d*n/C - k*(s/C)**n - f*(2*(v/C)**n - (w/C)**n)
    assert remainder(50) > h + d*50/C and remainder(51)-remainder(50) > d/C
    base = enclose(k)*simplex_terms(enclose(s))[0] + enclose(2*f/3)
    eps = Q(".00001")
    surplus = arb(1)
    for i in range(512):
        lo, hi = (A + (C-A)*j/512 for j in (i, i+1))
        r = enclose((lo+hi)/2) + arb(0, enclose((hi-lo)/2))
        t, p, _ = simplex_terms(r)
        # Uniform upper on T'' from A to hi.
        u = enclose((A+hi)/2) + arb(0, enclose((hi-A)/2))
        q = simplex_terms(u)[2]
        lower = enclose(h)*t + enclose(d/C)*r*(p-enclose(eps)) - base
        loss = enclose((hi-A)**2/2)*max(arb(0), (q-lower).upper()) + enclose((hi-A)*eps)
        surplus = min(surplus, (enclose(MARGIN)-loss).lower())
    print("reverse tangent surplus for slope excess <= 1e-5:", surplus)
    assert surplus > 0


if __name__ == "__main__":
    assert __debug__
    cuts()
    small_ball()
