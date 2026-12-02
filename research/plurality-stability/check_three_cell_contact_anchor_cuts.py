"""Replay the exact anchor feasibility examples and a directed score patch."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

from three_cell_contact_anchor_cuts import (
    anchor_budget,
    degree_cut,
    necessary_mean_window,
    parseval_cut,
    residual_from_contact,
)


def enclose(number):
    value = F(number)
    return arb(value.numerator)/value.denominator


def envelope_examples():
    r, a, b = F(3,4), F(69,100), F(7,8)
    q = F(1,10)
    p = q*(r**-4+r**-5)/2
    tail = p,q,5*q
    lower = (a,q*(a/r)**4,True)
    upper = (b,q*((b/r)**3+(b/r)**4)/2,True)
    assert necessary_mean_window(r,tail,[lower])==(F(4),F(9,2),True,False)
    assert necessary_mean_window(r,tail,[upper])==(F(3),F(7,2),True,True)
    assert necessary_mean_window(r,tail,[lower,upper]) is None

    assert q*((a/r)**4+(a/r)**5)/2 < lower[1]
    high_degree = 40
    escaped = (p/q-r**-3)/(r**-high_degree-r**-3)
    assert 0<escaped<1
    assert (1-escaped)*3+escaped*high_degree < 5
    assert q*((1-escaped)*(b/r)**3+escaped*(b/r)**high_degree) < upper[1]

    exact_mass = q*(r**-3+r**-4)/2
    assert necessary_mean_window(r,(exact_mass,q,5*q),[lower]) is None
    aa, bb = parseval_cut(r,a,3)
    assert aa*exact_mass+bb*q == q*((a/r)**3+(a/r)**4)/2 > lower[1]
    aa, bb = degree_cut(r,a,4)
    assert aa*q+bb*5*q < lower[1]
    assert necessary_mean_window(r,(q/r**3,q,3*q),[(b,q*(b/r)**3,False)]) == (F(3),F(3),False,False)
    assert necessary_mean_window(r,(exact_mass,q,3*q),[]) is None
    assert necessary_mean_window(r,(F(0),F(0),F(0)),[]) == ()
    assert necessary_mean_window(r,(F(0),F(0),F(0)),[(a,F(0),True)]) is None

    head = (F(1,9),F(1,20))
    W1, W2 = head
    mismatch = (sum(head)+p)/2
    score_r = (r*W1+r*r*W2+q)/2
    slope_r = (r*W1+2*r*r*W2+5*q)/2
    score_a = (a*W1+a*a*W2+lower[1])/2
    assert residual_from_contact(r,mismatch,score_r,slope_r,head)==tail
    assert anchor_budget(a,score_a,head)==lower[1]

    # A finite spectrum with the prescribed data gives a strict upper-anchor
    # budget. Its genuine OU mean must lie in the computed necessary window.
    weights = {3:F(2,7),4:F(1,11),7:F(1,13)}
    energies = {m:r**m*w for m,w in weights.items()}
    exact = (sum(weights.values()),sum(energies.values()),sum(m*w for m,w in energies.items()))
    mu = exact[2]/exact[1]
    cap = sum(b**m*w for m,w in weights.items())+F(1,10000)
    window = necessary_mean_window(r,exact,[(b,cap,True)])
    assert window is not None
    assert window[0] < mu <= window[1]
    return {"lower_anchor":str(a), "illustrative_upper_anchor":str(b),
            "lower_anchor_requires_mean_above":"4",
            "upper_anchor_requires_mean_below":"7/2",
            "separate_anchors_feasible":True,"joint_anchors_feasible":False,
            "parseval_cut_strictly_improves_slope_cut":True}


def normal_cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2


def normal_pdf(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def bivariate_cdf(x, y, panels):
    """Normal cdf at correlation 1/2 by integration in correlation."""
    width = arb(1)/(2*panels)
    integral = arb(0)
    for j in range(panels):
        c = (j*width).union((j+1)*width)
        v = 1-c*c
        density = (-(x*x-2*c*x*y+y*y)/(2*v)).exp()/(2*arb.pi()*v.sqrt())
        integral += width*density
    return normal_cdf(x)*normal_cdf(y)+integral


def sector_score(a, b, panels):
    """Two-halfspace sector score and its dilation derivative."""
    c = (a+arb(3).sqrt()*b)/2
    root = arb(3).sqrt()/2
    slope = a*normal_pdf(a)*normal_cdf((c-a/2)/root)
    slope += c*normal_pdf(c)*normal_cdf((a-c/2)/root)
    return bivariate_cdf(a,c,panels), slope


def pair_score(a, b, panels):
    positive = sector_score(a,b,panels)
    negative = sector_score(-a,b,panels)
    return tuple(x-y for x,y in zip(positive,negative))


def score_ratios(normal, tangent, radius, correlation, anchor, panels):
    r,a = enclose(correlation),enclose(anchor)
    x = enclose(normal-radius).union(enclose(normal+radius))
    y = enclose(tangent-radius).union(enclose(tangent+radius))
    scale = (a/r)*((1-r*r)/(1-a*a)).sqrt()
    shifted, _ = pair_score(scale*x,scale*y,panels)
    score, slope = pair_score(x,y,panels)
    assert score>0
    return shifted/score, slope/(score*(1-r*r))


def first_integer_gap(ratio, mean, r, a):
    t = enclose(a/r)
    return ratio-(t+(t*t-t)*(mean-1))


def geometry_example():
    r,a = F(3,4),F(69,100)
    panels = 8192
    radius = F(1,1000000)
    normal,tangent = F(32,25),F(1)
    ratio, mean = score_ratios(normal,tangent,radius,r,a,panels)
    assert 1<mean<2
    t = enclose(a/r)
    jensen_gap = ratio-(mean*t.log()).exp()
    integer_gap = first_integer_gap(ratio,mean,r,a)
    # Independent ratio and mean boxes also enclose the weighted averages.
    assert jensen_gap > arb(1)/10000
    assert integer_gap < -arb(1)/10000
    return {"rho":str(r),"lower_anchor":str(a),"scaled_normal_center":str(normal),
            "scaled_tangential_center":str(tangent),"scaled_half_width":str(radius),
            "cdf_integration_panels":panels,"score_ratio":str(ratio),
            "elasticity":str(mean),"continuous_jensen_gap":str(jensen_gap),
            "integer_degree_one_gap":str(integer_gap)}


def multiple_geometry_example():
    r = F(3,4)
    large_anchor,inside_anchor = F(69,100),F(2,5)
    normal,tangent,radius = F(48,25),F(-49,200),F(1,1000000)
    panels = 8192
    large_ratio,mean = score_ratios(normal,tangent,radius,r,large_anchor,panels)
    inside_ratio,_ = score_ratios(normal,tangent,radius,r,inside_anchor,panels)
    assert 1<mean<2
    large_gap = first_integer_gap(large_ratio,mean,r,large_anchor)
    inside_gap = first_integer_gap(inside_ratio,mean,r,inside_anchor)
    x = enclose(normal-radius).union(enclose(normal+radius))
    y = enclose(tangent-radius).union(enclose(tangent+radius))
    score,_ = pair_score(x,y,panels)
    u = enclose(r)/(1-enclose(r)**2).sqrt()
    slope_at_zero = 3*normal_pdf(arb(0))*x/(2*u)
    zero_gap = slope_at_zero/score-(2-mean)/enclose(r)
    assert large_gap > arb(1)/10000
    assert inside_gap < -arb(1)/10000
    assert zero_gap > arb(1)/1000
    return {"rho":str(r),"scaled_normal_center":str(normal),
            "scaled_tangential_center":str(tangent),"scaled_half_width":str(radius),
            "cdf_integration_panels":panels,"elasticity":str(mean),
            "large_anchor":str(large_anchor),"large_anchor_gap":str(large_gap),
            "interior_anchor":str(inside_anchor),"interior_anchor_gap":str(inside_gap),
            "zero_anchor_limit_gap":str(zero_gap)}


def unit_anchor_example():
    r, eta, lam, minimum_mismatch = F(3,4), F(1,3), F(9,2000), F(1,20)
    u = enclose(r)/(1-enclose(r)**2).sqrt()
    scale = 2*u/(3*normal_pdf(arb(0)))
    lower = scale*normal_pdf(scale*enclose(minimum_mismatch))*enclose(minimum_mismatch)/8
    assert lower>enclose(lam)
    def weight(degree):
        return (1+lam+degree*eta)*r**degree-lam
    assert weight(26)>0 and weight(27)<0
    assert r*(1+lam+28*eta)/(1+lam+27*eta)<1
    return {"rho":str(r),"anchor":"1","eta":str(eta),"lambda":str(lam),
            "minimum_mismatch":str(minimum_mismatch),
            "lambda_admissible_lower_enclosure":str(lower),
            "last_positive_degree":26}


def main():
    ctx.prec = 128
    source = Path(__file__)
    files = (source,source.with_name("three_cell_contact_anchor_cuts.py"))
    print(json.dumps({"status":"pass","precision_bits":ctx.prec,
                      "exact_envelope_examples":envelope_examples(),
                      "directed_geometry_example":geometry_example(),
                      "directed_multiple_anchor_geometry":multiple_geometry_example(),
                      "unit_anchor_example":unit_anchor_example(),
                      "source_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in files}},
                      indent=2))


if __name__=="__main__":
    main()
