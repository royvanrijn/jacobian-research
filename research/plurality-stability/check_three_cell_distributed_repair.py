"""Directed scalar checks for distributed repairs and pose-relative rigidity."""

import json

from flint import arb, ctx

from check_three_cell_quantitative_junction import normal_pdf


def distributed_coefficients():
    one,pi = arb(1),arb.pi()
    phi0 = normal_pdf(arb(0))
    max_delta_l = one/300
    max_delta = one/100
    a = (arb(7)/8).sqrt()
    marginal = arb("1.02")
    assert (max_delta**2/(8*a*a)+3*max_delta_l).exp()<marginal
    assert 2*phi0/a*marginal**2<1
    assert arb("1.02")/arb(".98")<arb("1.05")
    assert one/16+arb("2.1")*pi/1200**2<one/8
    moment = (-arb(3)/2*arb(".99").log()).exp()
    factor = phi0*((4+one/4)*max_delta_l+50*max_delta**2).exp()*moment
    assert factor<arb(".42")
    assert 2*arb(".42")*(one+one/8)<1
    assert 16*arb(".42")*2*arb("1.05")**2<15
    assert 8*arb(".42")*arb(2).sqrt()*arb("2.1")<11
    assert 8*arb(".42")*arb(6).sqrt()*arb("2.1")<18
    assert 4*arb("2.1")<9 and 4*2*arb("1.05")**2<9
    assert 4*arb("1.05")**2*(6*max_delta_l).exp()/(2*pi)<1
    assert 15+arb(8)/1200+arb(288)/1200**2<16
    assert arb(16)*8000000/1200**3<one/10


def comparison_examples():
    r,l,e = arb(5),arb(6000),arb("1e-8")
    inv = arb(10)/9*8000000*r**3
    collar_tail = 2*(-l**2/162).exp()
    spectator_tail = (-l**2/4).exp()
    exact = inv*(4*arb("1e-13")+14*r**2*e**2+9*collar_tail)
    height,slope = arb("1e-8"),arb("1e-10")
    assert 4*height/l<slope
    graph = inv*(4*arb("5e-14")+14*r**2*e**2+11*slope/l+18*height/l**2
                 +3*e**2*(height+l*slope**2)+9*(collar_tail+spectator_tail*height))
    assert exact<arb(1)/2000 and graph<arb(1)/2000
    return {"exact_collars":exact.str(14),"graph_collars":graph.str(14)}


def pose_constants():
    one = arb(1)
    sigma = 1/arb(2).sqrt()
    assert normal_pdf(1/sigma)/sigma>one/5
    assert normal_pdf(one/2)*sigma*(-arb(4)).exp()/90>one/20000
    assert arb(8)*arb(20000).sqrt()<1132
    assert arb(8)*arb(600).sqrt()<196
    assert 360*arb(2).sqrt()<510 and 2*arb(11520).sqrt()<215
    assert 1132**2+(196+510+215)**2<1460**2
    assert 1460*5**2*2000==73000000


def main():
    ctx.prec = 130
    distributed_coefficients()
    pose_constants()
    output = {"pose_coefficient":1460,"repair_length_multiple":1200,
              "radius_five_mismatch_upper_bounds":comparison_examples()}
    print(json.dumps(output,sort_keys=True))


if __name__ == "__main__":
    main()
