"""Replay the same-angle annular switch and the odd score residue bound."""

from fractions import Fraction as Q
from math import factorial

from flint import arb, ctx

from check_three_cell_d900_annular_winner_gate_0920 import (
    W,
    head_distance,
    l1,
    norm2,
    weighted,
)
from check_three_cell_d900_two_end_trace_0920 import (
    PACKET,
    TT_ETA,
    TT_GATE,
    TT_HEAD,
    TT_LAMBDA,
    gate,
    lower_debit,
    metrics,
    step_profile,
    weights_from_ref,
)
from three_cell_d900_labelled_radial import ac, moments


INNER_SURVIVAL = Q(".95850"), Q(".95920")
OUTER_SURVIVAL = Q(".95565"), Q(".95635")
PURE_START = Q(11, 12)
CORRECTION = Q(1, 4), Q(1, 3)
ORDER = 18


def width_law(target):
    switches = (
        (INNER_SURVIVAL, (1 - target, Q(0), target)),
        (OUTER_SURVIVAL, (target, Q(0), 1 - target)),
    )
    changed_mass = sum(hi - lo for (lo, hi), _ in switches)
    removed_width = W[-1][2]
    mass_delta = [
        sum((hi - lo) * width[i] for (lo, hi), width in switches)
        + (1 - PURE_START - changed_mass) * int(i == 0)
        - (1 - PURE_START) * removed_width[i]
        for i in range(3)
    ]
    edges = sorted(
        {x for lo, hi, _ in W for x in (lo, hi)}
        | {PURE_START, *CORRECTION, *INNER_SURVIVAL, *OUTER_SURVIVAL}
    )
    profile = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        if lo >= PURE_START:
            width = next(
                (p for (a, b), p in switches if a <= lo and hi <= b),
                (Q(1), Q(0), Q(0)),
            )
        else:
            width = next(p for a, b, p in W if a <= lo and hi <= b)
            if CORRECTION[0] <= lo and hi <= CORRECTION[1]:
                width = tuple(
                    w - delta / (CORRECTION[1] - CORRECTION[0])
                    for w, delta in zip(width, mass_delta, strict=True)
                )
        assert min(width) >= 0 and sum(width) == 1
        if profile and width == profile[-1][2]:
            profile[-1] = (profile[-1][0], hi, width)
        else:
            profile.append((lo, hi, width))
    assert all(
        sum((b - a) * width[i] for a, b, width in profile) == Q(1, 3)
        for i in range(3)
    )
    for (lo, hi), endpoints in zip(
        (INNER_SURVIVAL, OUTER_SURVIVAL),
        ((".289", ".291"), (".299", ".301")),
        strict=True,
    ):
        for s in endpoints:
            assert ac(lo) < (-arb(s)**2 / 2).exp() < ac(hi)
    assert all(w[0] == 1 for a, b, w in profile if ac(b) > (-arb(".02")**2 / 2).exp())
    return profile


def outside_earlier_tests(profile):
    # The hull separation of W is supported on [1/12, 1/4], unchanged here.
    assert ac(l1) > arb(".02727644") and weighted > arb(".00371654")
    cuts = sorted({x for a, b, _ in profile + W for x in (a, b)})
    distance_square = Q(0)
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        x = next(width for lo, hi, width in profile if lo <= a and b <= hi)
        y = next(width for lo, hi, width in W if lo <= a and b <= hi)
        distance_square += (b-a)*sum((u-v)**2 for u,v in zip(x,y,strict=True))
    distance = ac(distance_square).sqrt()
    assert ac(norm2).sqrt() - distance > arb(".29")
    assert head_distance - distance > arb(".135")
    rows = [(a, b, p, p) for a, b, p in profile]
    trace, head = metrics(rows)
    x1, y1, x2, y2 = head
    assert x1 > y1 and 2*y1 > x1
    assert arb(".208") < x1 < arb(".229") and arb(".106") < y1 < arb(".125")
    assert x2 > 0 and y2 < arb(".140") and y2-5*x2/9 > arb("-.230")
    assert gate(trace, head, TT_ETA, TT_LAMBDA, TT_GATE, TT_HEAD) > arb(".11")
    for record in PACKET["cases"]:
        edges, widths = step_profile(record["anchor"])
        reference = [
            (a, b, p, p) for a, b, p in zip(edges[:-1], edges[1:], widths, strict=True)
        ]
        kernel_edges, kernel = weights_from_ref(reference)
        debit = lower_debit(rows, reference, kernel_edges, kernel)
        score = gate(
            trace, head, record["head_prices"], record["lambda"],
            record["trace_threshold"], tuple(map(Q, record["head_center"])),
        )
        assert score - debit > arb(".05")
    return head


def signed_radial_moments(profile, r):
    d = 1-r*r
    sqh = d.sqrt()
    radial = [(-ac(y).log()).sqrt() if y else None for y in [profile[0][0],*[b for _,b,_ in profile]]]
    sums = [arb(0)]*(ORDER+1)
    for j, (_, _, width) in enumerate(profile):
        a, b = radial[j+1], radial[j]
        vals = moments(a/sqh,b/sqh if b is not None else None,2*ORDER)
        for n in range(ORDER+1):
            sums[n] += vals[2*n]*d**(1+n)*ac(width[0]-width[2])
    return sums


def slope(r, s, radial_moments):
    d = 1-r*r
    scale = r*r/d
    a = r*r*s*s/(2*d*d)
    coefficient = [a**n/factorial(n)**2 for n in range(ORDER+1)]
    prefactor = (-scale*s*s/2).exp()/d
    value = prefactor*sum(
        (scale*s-2*arb(n)/s)*coefficient[n]*radial_moments[n]
        for n in range(ORDER+1)
    )

    # The complete tilted radial moments bound the absolute derivative of the omitted series.
    n = ORDER+1
    first = d*(a*d)**n/factorial(n)
    ratio = a*d/n
    assert ratio < 1
    tail = prefactor*first*(scale*s+2*n/s)/(1-ratio)
    assert tail < arb("1e-14")
    return value+arb(0,tail.upper())


def derivative_bounds(r):
    d = 1-r*r
    L = r/d.sqrt()*(2/arb.pi()).sqrt()
    H = 4*r*r*(-arb(1)/2).exp()/(d*(2*arb.pi()).sqrt())
    return L,H


def verify_examples():
    for target in (Q(".90"),Q(".84")):
        profile = width_law(target)
        head = outside_earlier_tests(profile)
        lower_slope, cap, transport = arb(1),arb(0),arb(0)
        for k in range(150):
            r = ac(Q(892,1000)+Q(2*k+1,10000))+arb(0,ac(Q(1,10000)).upper())
            rm = signed_radial_moments(profile,r)
            for h in range(60):
                s = ac(Q(289,1000)+Q(2*h+1,10000))+arb(0,ac(Q(1,10000)).upper())
                lower_slope = min(lower_slope,slope(r,s,rm).lower())
            L,H = derivative_bounds(r)
            cap = max(cap,(arb.pi()/2*(L+arb(".301")*H)*ac(2*(1-target))**2).upper())
            transport = max(transport,(arb(".003")*H).upper())
        assert lower_slope > arb(".358") and transport < arb(".017")
        if target == Q(".90"):
            assert cap < arb(".224")
        else:
            assert cap < arb(".572")
            r,s = arb(".920"),arb(".295")
            L,H = derivative_bounds(r)
            assert slope(r,s,signed_radial_moments(profile,r)) < arb(".53")
            assert arb.pi()/2*(L+arb(".301")*H)*ac(2*(1-target))**2 > arb(".55")
        print(
            "target, heads, lower slope, full cap, transport",
            target, *(x.str(12) for x in head),
            lower_slope.str(14),cap.str(14),transport.str(14),
            flush=True,
        )


def verify_odd_tail():
    r,x = arb(".922"),arb(".295")
    d = 1-r*r
    scale = r*r*x/d
    normal = r*(2/d).sqrt()
    z = x*normal

    def tail(n,gamma):
        first = z**n*(gamma+arb(n)/2).gamma()/factorial(n)
        ratio = z*(gamma+arb(n)/2).sqrt()/(n+1)
        assert ratio < 1
        return first/(1-ratio)

    bound = (scale*tail(9,arb(1))+normal*tail(8,arb(3)/2))/arb.pi()
    assert 2*bound*bound < arb(".00001")
    print("omitted odd score energy at most", (2*bound*bound).upper().str(16))


if __name__ == "__main__":
    ctx.prec = 150
    verify_examples()
    verify_odd_tail()
