"""Enclose the relative radial cutoff errors for three-cell transfers."""
from flint import arb, ctx

def certify(b, inner, start):
    # All lengths are in physical Gaussian coordinates.
    a=arb(9)/10
    b=arb(b)
    length=arb(3)
    height=arb(2)/5
    separation=start-inner
    sigmax2=(1-a*a)/a
    sigmin=((1-b*b)/b).sqrt()
    angular=(arb.pi()/(2*length))**2
    normal=(2*arb.pi()).sqrt()*sigmin
    wide_normal=arb(2).sqrt()*normal
    def conjugated_weight(left, right):
        return (-(1-b)*(left**2+right**2)/(4*(1+b))).exp()/a
    exponential=(height**2/4).exp()
    outer_shallow=arb(29)/20
    outer_deep=arb(49)/100
    wide_exterior=24*exponential/(outer_shallow*wide_normal)+2/outer_deep
    wide_generic=48*exponential/wide_normal+10
    overlap=(4*angular*sigmax2/arb(1).exp())*conjugated_weight(inner,start)*wide_exterior
    gap_square=(arb(separation)**2)/(4*sigmax2)
    separated=(angular*conjugated_weight(0,start))*(16*sigmax2**2/separation**2)*(-2-gap_square).exp()*wide_generic
    tail=conjugated_weight(start,start)*(6*exponential/(outer_shallow*normal)+2/outer_deep)
    return overlap,separated,tail,2-overlap-separated-tail

def certify_core_transfer_budget():
    r = arb(9) / 10
    threshold = arb(1) / 1000
    phi0 = 1 / (2 * arb.pi()).sqrt()
    depth_factor = arb(82) / 100
    capacity = arb(6) / 5
    k = (arb(2) / 3).sqrt() * threshold / 2
    normal_depth_cap = 6 * phi0 * (1 + k.erf()) / 2
    assert normal_depth_cap < capacity
    sigma = (1 - r * r).sqrt()
    score_at_threshold = ((arb(2).sqrt() * r / sigma) * threshold).erf() / 4
    assert score_at_threshold > depth_factor * threshold

    minimum_mismatch = arb(1) / 2500
    core_mismatch = minimum_mismatch - (-arb(49) / 2).exp()
    assert 0 < core_mismatch < capacity * threshold
    loss = depth_factor * core_mismatch**2 / (2 * capacity)
    assert loss > arb("5.46e-8")
    assert arb("1.9988") * loss > arb("1.09e-7")
    assert 2 * minimum_mismatch / loss < 14650
    assert 14650 * (arb(91) / 100)**161 < arb(4) / 1000
    print("B7 score-loss lower bound", loss,
          "relative Hermite tail after degree 160", 14650 * (arb(91) / 100)**161)

    minimum_mismatch = arb(1) / 20000
    core_mismatch = minimum_mismatch - (-arb(49) / 2).exp()
    assert 0 < core_mismatch < capacity * threshold
    loss = depth_factor * core_mismatch**2 / (2 * capacity)
    assert loss > arb("8.54e-10")
    assert arb("1.9988") * loss > arb("1.70e-9")
    assert 2 * minimum_mismatch / loss < 117100
    high_tail = 117100 * (arb(19) / 20)**341
    assert high_tail < arb(4) / 1000
    print("High-band B7 score-loss lower bound", loss,
          "relative Hermite tail after degree 340", high_tail)


def certify_affine_panel_error():
    b = arb(91) / 100
    lam = ((1 - b*b) / b).sqrt()
    scale = 10 * (-arb(57)/50).exp()
    convolution = 24 * (arb(1)/25).exp() / (arb.pi().sqrt()*lam) + 10
    coefficient = 2*scale*convolution/(1 - b*b)
    assert coefficient < arb("1578.66")
    assert coefficient * (arb(3)/2000)**2 < arb(36)/10000
    print("Relative affine interaction error factor", coefficient)


if __name__=="__main__":
    ctx.prec=128
    certify_core_transfer_budget()
    certify_affine_panel_error()
    a = arb(9)/10
    height = arb(2)/5
    score_at_height = (arb(2).sqrt()*a*height/(1-a*a).sqrt()).erf()/4
    assert score_at_height > arb(1)/5
    cases = [
        ("0.91", 7, 9, "0.313", "0.360"),
        ("0.95", 11, 13, "0.285", "0.510"),
    ]
    for b, inner, start, annular, remainder in cases:
        overlap, separated, tail, _ = certify(b, inner, start)
        assert overlap < arb(annular)
        assert separated < arb("0.0012")
        assert 2 - tail - arb(annular) - arb("0.0012") > arb(remainder)
        print("band upper", b, "overlap", overlap, "separated", separated,
              "outer self", tail, "outer reserve >", remainder)
