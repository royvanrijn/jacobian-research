'''Directed core and tail constants for the cyclic purification comparison.'''

import argparse

from flint import arb, ctx


def enclosure(n, d, panels, index):
    return (arb(n)*index/(d*panels)).union(arb(n)*(index+1)/(d*panels))


def radial_integrals(r, panels, n, d):
    noise = 1-r**2
    sigma = noise/(1+3*r/16)
    weight = (arb.pi()/2).sqrt()*sigma**(arb(3)/2)
    first = arb(0)
    second = arb(0)
    for index in range(panels):
        radius = enclosure(n,d,panels,index)
        square = radius**2
        diagonal = (r*square/(1+r)).expm1()
        rotated = (-(r**2+r/2)*square/noise).expm1()
        centered = (-r**2*square/(2*noise)).expm1()
        gradient_sq = max(arb(0), ((2*diagonal+rotated-6*centered)/(3*noise)).upper())
        first += (gradient_sq.sqrt()*radius*(-square/2).exp()).upper()
        second += (gradient_sq*weight*((1/(2*sigma)-1)*square).exp()).upper()
    return first*n/(d*panels), second*n/(d*panels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--radial-panels',type=int,default=512)
    parser.add_argument('--rate-panels',type=int,default=100)
    args = parser.parse_args()
    n, m = args.radial_panels, args.rate_panels
    assert n>0 and m>0
    ctx.prec = 100
    c = 3*arb(3).sqrt()/(2*arb.pi())
    a = 81*arb(3).sqrt()/(32*arb.pi())
    assert a>arb(139)/100 and 4*a/3<arb(9)/4
    compact_mass_bound, gain_ratio, tail_ratio = arb(0), arb(0), arb(0)
    for index in range(m):
        r = (arb(9)/10 + arb(index)/(100*m)).union(arb(9)/10 + arb(index+1)/(100*m))
        k = arb.pi()*r*(1-r**2)/(6*(1+3*r/16)**3)
        mass, moment = radial_integrals(r,n,457,1000)
        _, shorter = radial_integrals(r,n,3,10)
        b_cap = ((arb(2).sqrt()*arb(2)*mass/3)**2).upper()
        close_rate = (c**2-arb(7)/(500*k))
        assert close_rate>0
        test_beta = (2*moment/(a*k*(c+close_rate.sqrt()))).upper()
        no_similarity = (2*shorter/(a*k*c)).upper()
        compact_mass_bound=max(compact_mass_bound,b_cap)
        gain_ratio=max(gain_ratio,test_beta)
        tail_ratio=max(tail_ratio,no_similarity)
    assert compact_mass_bound<arb(7)/500,compact_mass_bound
    assert gain_ratio<(arb(99)/100)**2,gain_ratio
    assert tail_ratio<(1-arb(2).sqrt()/4)**2,tail_ratio
    print('compact candidate B cap',compact_mass_bound)
    print('squared core factor at radius .457 and B<=.014',gain_ratio)
    print('squared core factor at radius .30 without B bound',tail_ratio)


if __name__=='__main__':
    main()
