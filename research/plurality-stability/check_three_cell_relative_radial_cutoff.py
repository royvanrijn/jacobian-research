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

if __name__=="__main__":
    ctx.prec=128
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
