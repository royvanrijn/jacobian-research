"""Replay a balanced joint degree-two and degree-four radial head bound."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
import lzma
from pathlib import Path

from flint import arb, ctx


RECEIPT = Path(__file__).with_name("three_cell_joint_radial_head_verification.json.xz")
HEAD = Q(71, 1000)
A, B = Q(531, 1000), Q(71, 200)
GRAM = (2, 6, 2, 6)
LO, HI = Q(8985, 10000), Q(9028, 10000)


def enclosed(q):
    return arb(q.numerator) / q.denominator


def dot(x, y):
    return sum(c * u * v for c, u, v in zip(GRAM, x, y, strict=True))


def scores(v, prices):
    """Polynomial coefficients ordered from constant to quadratic."""
    x0, x1, y0, y1 = v
    u = (x0 + x1, -x0 + x1, -2 * x1)
    w = (y0 + y1, -y0 + y1, -2 * y1)
    return [(A * x + B * y - p, -A * x - 2 * B * y, B * y / 2)
            for x, y, p in zip(u, w, (*prices, Q(0)), strict=True)]


def positive_roots(poly):
    c, b, a = poly
    if a == 0:
        return [enclosed(-c / b)] if b and -c / b > 0 else []
    delta = b * b - 4 * a * c
    if delta < 0:
        return []
    if delta == 0:
        return [enclosed(-b / (2 * a))] if -b / (2 * a) > 0 else []
    s = enclosed(delta).sqrt()
    roots = [(enclosed(-b) - s) / enclosed(2 * a),
             (enclosed(-b) + s) / enclosed(2 * a)]
    return [root for root in roots if root.upper() > 0]


def root_cover(polynomials):
    roots = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        poly = tuple(x - y for x, y in zip(polynomials[i], polynomials[j], strict=True))
        roots.extend((max(arb(0), r.lower()), r.upper()) for r in positive_roots(poly))

    # The endpoints are exact dyadic numbers, even when the roots
    # are irrational. Combine intersecting enclosures.
    boxes = []
    for left, right in sorted(roots, key=lambda pair: pair[0]):
        if boxes and left <= boxes[-1][1]:
            boxes[-1] = boxes[-1][0], max(boxes[-1][1], right)
        else:
            boxes.append((left, right))
    return boxes


def envelope_integral(polynomials):
    """Bound the integral of the largest score under exp(-t) dt."""
    coeff = [tuple(map(enclosed, poly)) for poly in polynomials]

    def tail(x, index):
        c, b, a = coeff[index]
        return (-x).exp() * ((a * x + b + 2 * a) * x + c + b + 2 * a)

    result = arb(0)
    previous = arb(0)
    for left, right in root_cover(polynomials):
        # The maximum on an interval free of crossings is attained by
        # a single polynomial throughout, allowing tied polynomials.
        result += max((tail(previous, i) - tail(left, i)).upper()
                      for i in range(3))
        # On an uncertain crossing interval any score is bounded by
        # its coefficient absolute sum weighted at the outer endpoint.
        bound = max((abs(c) + right * abs(b) + right**2 * abs(a)).upper()
                    for c, b, a in coeff)
        result += (right - left) * (-left).exp() * bound
        previous = right
    return (result + max(tail(previous, i).upper() for i in range(3))).upper()


@lru_cache(maxsize=None)
def support_upper(v, price):
    return (envelope_integral(scores(v, price)) + enclosed(sum(price) / 3)).upper()


def check_face(axis, sign, rows):
    """Replay a full binary cover of one face and its vertex supports."""
    assert axis in range(4) and sign in (-1, 1)
    paths = {}
    bound = enclosed(HEAD).sqrt()
    max_ratio = arb(0)
    for row in rows:
        path, prices = row[2:]
        assert isinstance(path, str) and path not in paths
        assert all(c in "01234567" for c in path)
        paths[path] = prices

    def visit(l, u, prefix, subpaths):
        nonlocal max_ratio
        if "" in subpaths:
            assert len(subpaths) == 1
            prices = paths[prefix]
            center = tuple((x + y) / 2 for x, y in zip(l, u, strict=True))
            norm = enclosed(dot(center, center)).sqrt()
            unique_ends = [(x, y) if x != y else (x,) for x, y in zip(l, u, strict=True)]
            for v, price in zip(product(*unique_ends), prices, strict=True):
                assert isinstance(price, list) and len(price) == 2
                assert all(isinstance(z, int) for z in price)
                projection = enclosed(dot(v, center)) / norm
                assert projection > 0
                price = tuple(Q(z, PRICE_DENOM) for z in price)
                ratio = support_upper(v, price) / projection
                assert ratio < bound, (axis, sign, prefix, ratio)
                max_ratio = max(max_ratio, ratio.upper())
            return
        assert subpaths
        codes = sorted({int(p[0]) for p in subpaths})
        assert len(codes) == 2 and codes[0] % 2 == 0 and codes[1] == codes[0] + 1
        cut = codes[0] // 2
        assert l[cut] < u[cut]
        m = (l[cut] + u[cut]) / 2
        upper = u[:cut] + (m,) + u[cut + 1:]
        lower = l[:cut] + (m,) + l[cut + 1:]
        visit(l, upper, prefix + str(codes[0]), [p[1:] for p in subpaths if int(p[0]) == codes[0]])
        visit(lower, u, prefix + str(codes[1]), [p[1:] for p in subpaths if int(p[0]) == codes[1]])

    l = [Q(-1)] * 4
    u = [Q(1)] * 4
    l[axis] = u[axis] = Q(sign)
    visit(tuple(l), tuple(u), "", list(paths))
    return max_ratio


def simplex_value(r):
    r = enclosed(r)
    return arb(1) / 3 + 3 * ((-r).acos()**2 - (r / 2).acos()**2) / (4 * arb.pi()**2)


def angular_operator_upper(rate):
    """Semicircle covariance operator bound with a geometric tail."""
    tail_start = 83
    head = sum(rate**m / m**2 for m in range(1, tail_start, 2))
    tail = rate**tail_start / (tail_start**2 * (1 - rate**2))
    return (8 * (head + tail) / arb.pi()**2).upper()


def compare(rate_lower, rate_upper, mixing, *, angular=False):
    # Decreasing positive weights on the two radial head energies.
    l = enclosed(rate_lower)
    assert l**4 > arb(1) / 3 and l**2 > arb(2) / 3
    assert l**2 - l**6 < enclosed(A**2)
    assert l**4 - l**6 < enclosed(B**2)

    # The full expression before the declared mixing cutoff is
    # 1/3+HEAD+(2/3-M) r^6 + M(c r+(1-c)r²).
    M = enclosed(mixing)
    r = enclosed(rate_upper)
    c = 8 / arb.pi()**2
    assert 0 < c < 1 and 0 <= M <= arb(2) / 3
    if angular:
        assert enclosed(HI)**5 < c
        nonradial = angular_operator_upper(r)
    else:
        nonradial = c*r+(1-c)*r**2
    upper = arb(1) / 3 + enclosed(HEAD) + (arb(2) / 3 - M) * r**6 + M*nonradial
    lower = simplex_value(rate_lower)
    assert lower > upper,(rate_lower, rate_upper, upper, lower)
    return (lower - upper).lower()


def compare_through_six(rate_lower, rate_upper, mixing, cap4, cap6):
    """Use the joint degree-two/four budget with separate caps at four and six."""
    low, high = map(enclosed, (rate_lower, rate_upper))
    # (r^4-r^8)/(r^2-r^8) = r^2(1+r^2)/(1+r^2+r^4).
    ratio_lower = low**2*(1+low**2)/(1+high**2+high**4)
    assert ratio_lower > enclosed(B**2/A**2)
    assert high**5 < 8/arb.pi()**2
    cap2 = (HEAD-B**2*cap4)/A**2
    tail = Q(2, 3)-mixing-cap2-cap4-cap6
    assert min(tail, cap2, cap4, cap6, mixing) >= 0
    upper = (arb(1)/3+enclosed(cap2)*high**2+enclosed(cap4)*high**4
             +enclosed(cap6)*high**6+enclosed(tail)*high**8
             +enclosed(mixing)*angular_operator_upper(high))
    lower = simplex_value(rate_lower)
    assert lower > upper,(rate_lower, rate_upper, upper, lower)
    return (lower-upper).lower()


def main():
    ctx.prec = 100
    tape = json.loads(lzma.decompress(RECEIPT.read_bytes()))
    assert Q(tape["bound"]) == HEAD and tape["prices_denominator"] == PRICE_DENOM
    faces = defaultdict(list)
    for row in tape["leaves"]:
        axis, sign = row[:2]
        faces[axis, sign].append(row)
    assert set(faces) == set(product(range(4), (-1, 1)))
    maximum = max(check_face(axis, sign, ls) for (axis, sign), ls in faces.items())
    print("Joint radial head: squared support at most", (maximum**2).upper(),
          "from", len(tape["leaves"]), "leaves")
    intervals = 43
    slack = min(compare(LO + j*(HI-LO)/intervals,
                        LO + (j+1)*(HI-LO)/intervals, Q(2, 25))
                for j in range(intervals))
    print("Full width-band strict stability margin at M<=2/25:", slack)
    centered = Q(9, 10)
    print("Single rate M<=9/100 margin:", compare(centered, centered, Q(9, 100)))
    slack = min(compare(LO+j*(HI-LO)/intervals, LO+(j+1)*(HI-LO)/intervals,
                        Q(12, 125), angular=True)
                for j in range(intervals))
    print("Semicircle covariance full-band margin at M<=12/125:", slack)
    print("Semicircle covariance r=.90 margin at M<=107/1000:",
          compare(centered, centered, Q(107, 1000), angular=True))

    from check_three_cell_half_binary_radial_comparison import verify_radial_caps
    _, cap4, cap6, _ = map(lambda q: Q(str(q)), verify_radial_caps())
    intervals = 172
    slack = min(compare_through_six(LO+j*(HI-LO)/intervals,
                                   LO+(j+1)*(HI-LO)/intervals,
                                   Q(259, 2000), cap4, cap6)
                for j in range(intervals))
    print("Joint angular and radial margin on the full band at M<=259/2000:", slack)
    print("Joint angular and radial r=.90 margin at M<=67/500:",
          compare_through_six(centered, centered, Q(67, 500), cap4, cap6))


PRICE_DENOM = 2**27
if __name__ == "__main__":
    main()
