from flint import arb, ctx

ctx.prec=128

def cdf(t):
    return (1+(t/arb(2).sqrt()).erf())/2

def check():
    pi=arb.pi()
    lo=arb(9)/10
    hi=arb(91)/100
    dmin=1-hi*hi
    dmax=1-lo*lo
    rate_lip=hi*(2/pi).sqrt()/dmin.sqrt()
    D=arb(1)/2000
    m=D/2
    z0=arb(6)/5
    z1=arb(13)/5
    epsilon_bound=arb(57)/10000
    radial_mass=(cdf(z1)-cdf(z0))
    assert 2*radial_mass*(cdf(epsilon_bound)-arb(1)/2)>D
    outer_start=(2*arb(2).log()).sqrt()
    assert z0 > outer_start
    assert epsilon_bound < z0*(pi/6).tan()
    Lupper=(arb(19988)/10000)*rate_lip*epsilon_bound*D/2
    assert Lupper<arb(5)/10**6

    in_rad=arb(3)
    outer_tail=(-in_rad*in_rad/2).exp()-30*m
    assert outer_tail>0
    R=(-2*outer_tail.log()).sqrt()
    assert R<arb(34)/10
    between=(R/lo-in_rad)**2+R*R/lo*(pi/15)**2
    lower=(-hi*hi/(2*dmin)*between+in_rad*in_rad/2).exp()/dmax
    t_min=in_rad*(pi/10).sin()
    cross=(-2*lo*t_min*t_min/dmax).exp()
    Qlower=4*m*m*lower*(1-cross)
    assert Qlower>arb(8)/10**6

    cent=(arb(3).sqrt()/(2*(2*pi).sqrt()))
    head=arb(9)/(16*pi)
    assert 2*m*R*cent*arb(3).sqrt()<head
    print("Mismatch",D)
    print("Comparable weighted loss upper",Lupper)
    print("Comparable transfer interaction lower",Qlower)
    print("Independent-envelope adverse lower",Qlower-Lupper)
    print("Deep panel radius upper endpoint",R)

if __name__=="__main__":
    check()
