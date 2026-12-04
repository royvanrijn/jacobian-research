"""Directed Hermite interpolation for fixed aligned width families."""
from fractions import Fraction as Q
from flint import arb
from check_three_cell_radial_angular_prices import enclose

def simplex(r):
    return arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*arb.pi()**2)

def slope(r):
    return 3/(2*arb.pi()**2)*(
        (-r).acos()/(1-r*r).sqrt()+(r/2).acos()/(2*(1-r*r/4).sqrt())
    )

def verify_rate_transport(delta,left,right,deficit):
    anchor=Q(19,20)
    assert 0<left<anchor<right<1 and deficit>=0
    a,l,u=map(enclose,(anchor,left,right))
    gap=enclose(delta)
    head=simplex(a)-gap-arb(1)/3
    mass=arb(2)/3
    normalized=head/mass
    assert 0<normalized<1
    assert slope(l)>head/a
    t=u.log()/a.log()
    left_margin=simplex(l)-arb(1)/3-head*l/a
    right_margin=simplex(u)-arb(1)/3-mass*normalized**t
    assert slope(u)<head*normalized.log()/(u*a.log())
    assert left_margin>enclose(deficit) and right_margin>enclose(deficit)
    print('frozen-moment rate band',left,right,'endpoint deficits',
          float(left_margin.lower()),float(right_margin.lower()),flush=True)
    return left_margin,right_margin


def verify_lower_join(delta, left=Q(22,25), anchor=Q(19,20)):
    """Use optimality at left and the tangent to log of simplex energy."""
    assert 0<left<anchor<1 and delta>0
    low, high = map(enclose,(left,anchor))
    low_energy = simplex(low)-arb(1)/3
    high_energy = simplex(high)-arb(1)/3
    derivative = low*slope(low)/low_energy
    ceiling = low_energy*(high/low)**derivative
    margin = ceiling-(high_energy-enclose(delta))
    assert margin>0
    print("anchor tangent join",left,anchor,
          "endpoint margin in energy",float(margin.lower()),flush=True)
    return margin


def verify_right_transport(delta, right, deficit):
    """Use the Parseval endpoint of the aligned arc indicators."""
    anchor = Q(19,20)
    assert anchor<right<1 and deficit>=0
    a, u = map(enclose,(anchor,right))
    head = simplex(a)-enclose(delta)-arb(1)/3
    mass = arb(2)/3
    normalized = head/mass
    assert 0<normalized<1
    assert slope(u)<head*normalized.log()/(u*a.log())
    margin = simplex(u)-arb(1)/3-mass*normalized**(u.log()/a.log())
    assert margin>enclose(deficit)
    print("Parseval right join",anchor,right,
          "uniform deficit",float(margin.lower()),flush=True)
    return margin


if __name__ == "__main__":
    verify_rate_transport(Q(117,100000),Q('.9488'),Q('.9508'),Q(1,20000))
    verify_lower_join(Q(14,1000))
    verify_right_transport(Q(14,1000),Q(959,1000),Q(1,1000))
