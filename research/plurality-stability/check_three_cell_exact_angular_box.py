"""Directed angular loss for three stored balanced profiles, using EAB1–EAB4."""
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx


def ball(x):
    return arb(x.numerator) / x.denominator


# (maximum scaled distance, price multiplier, fraction of sharp correction)
ROWS = [(60, 87, 70), (75, 83, 59), (90, 79, 48), (100, 77, 42),
        (110, 75, 35), (125, 72, 26), (140, 70, 18), (155, 68, 10)]


def bands():
    out = [(Q(45, 100), Q(1))]
    for row in ROWS:
        z, b, fraction = (Q(x, 100) for x in row)
        t = 2*b*b*z*z/9
        assert t <= Q(1, 4) and (2*b-1)*z <= 1
        assert 1-4*(1-b)**2-24*t*t/((1+t)*z*z) > fraction
        out.append((z, fraction))
    return out


def panels(s, n):
    # Uniform in t. Drop the last unbounded annulus.
    result = []
    for a, b in zip(s[:-2], s[1:-1], strict=True):
        left, right = -ball(a).log(), -ball(b).log()
        step = (right-left)/n
        part = []
        for j in range(n):
            x, y = left+j*step, left+(j+1)*step
            # E sqrt(t), rationalized to avoid cancellation
            part.append((x.sqrt(), (x+y)/2, 2*(x+y+(x*y).sqrt())/(3*(x.sqrt()+y.sqrt())), step))
        result.append(part)
    return result


def compare(path, n, floor):
    data = json.loads(Path(__file__).with_name(path).read_text())
    r = Q(data["rate"])
    s = list(map(Q, data["survival"]))
    p = list(map(Q, data["single_label_mass"]))
    assert len(p)+1 == len(s) and s[0] == 1 and s[-1] == 0
    assert all(x > y for x, y in zip(s[:-1], s[1:], strict=True))
    assert 0 <= min(p) <= max(p) <= 1
    assert sum((x-y)*z for x, y, z in zip(s[:-1], s[1:], p, strict=True)) == Q(1, 3)
    d, rate = ball(1-r*r), ball(r)
    grid = panels(s, n)
    total = arb(0)
    sharp = arb(0)
    rows = bands()
    for i, left in enumerate(grid):
        for j, right in enumerate(grid[:i]):
            x, y = p[i], p[j]
            m = min(x, y, (1-x)/2, (1-y)/2)
            v2 = Q(3, 2)*(x-y)**2
            if not m or not v2:
                continue
            v = ball(v2).sqrt()
            # Disjoint box radii. Use the best applicable row.
            layers = []
            for k, (z, f) in enumerate(rows):
                cap = m/(5 if k else 2)
                if v2 >= (z*cap)**2:
                    continue
                lo = 2*v/ball(z)
                hi = 2*ball(cap)
                if k and v2 < (rows[k-1][0]*cap)**2:
                    hi = 2*v/ball(rows[k-1][0])
                c, e = lo.cos_pi(), hi.cos_pi()
                assert c > e > 0
                layers.append((k, ball(f*v2/6)/d, c, e))
            if not layers:
                continue
            for u, t, a, dt in left:
                for w, h, b, dh in right:
                    amin = 2*rate*u*w/d
                    mean = 2*rate*a*b/d
                    base = -(t+h)/d
                    for k, factor, c, e in layers:
                        debit = dt*dh*factor*(base+mean*c).exp()*(-((e-c)*amin).expm1())
                        total += debit
                        if not k:
                            sharp += debit
    print(path, 'r', r, 'sharp alone', sharp, 'combined', total, flush=True)
    assert total > ball(Q(floor))


if __name__ == "__main__":
    ctx.prec = 128
    compare("three_cell_equal_pair_aligned_inputs.json", 1, "8.575e-6")
    compare("three_cell_equal_pair_aligned_refined_inputs.json", 1, "5.347e-6")
    compare("three_cell_signed_two_mode_no_go_995.json", 2, "3.564e-5")
