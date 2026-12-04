"""Directed cone propagation and score ordering for a global polar chart."""
from fractions import Fraction
from math import isqrt
import numpy as np
from flint import arb, ctx

S = 10**6
P = 10**8
GRID = 32
RGRID = 80
RSTEP = S // RGRID
RHO_SCALE = 1000
IND = np.arange(-4*GRID, 4*GRID, dtype=np.int64)
ctx.prec = 128

def ceildiv(x, d):
    return -((-x)//d)

def gaussian_cdf(x):
    return (1 + (x / arb(2).sqrt()).erf()) / 2

def normal_cdf(i):
    return gaussian_cdf(arb(i) / GRID)

def mass_table():
    cdf = [normal_cdf(int(i)) for i in range(-4*GRID, 4*GRID+1)]
    weights = np.array([int((P*(bb-aa)).floor().unique_fmpz()) for aa, bb in zip(cdf,cdf[1:])],dtype=np.int64)
    assert np.min(weights)>=0 and int(weights.sum())<=P
    return weights[:, None] * weights[None, :]

def abs_bounds(lo, hi):
    return np.maximum(0,np.maximum(lo,-hi)), np.maximum(np.abs(lo),np.abs(hi))

def source_noise(lo, hi):
    return np.minimum(lo*IND,hi*IND)//GRID, ceildiv(np.maximum(lo*(IND+1),hi*(IND+1)),GRID)

def phase_lower(r0, r1, radius_lower, cone_offset, abc, sslo, sshi, x0, x1, y0, y1, weights):
    a,c,den = abc
    u0 = sslo + x0*r0//RHO_SCALE
    u1 = sshi + ceildiv(x1*r1,RHO_SCALE)
    v0 = sslo + y0*r0//RHO_SCALE
    v1 = sshi + ceildiv(y1*r1,RHO_SCALE)
    au0,au1=abs_bounds(u0,u1)
    av0,av1=abs_bounds(v0,v1)
    n0=au0[:,None]**2+av0[None,:]**2
    n1=au1[:,None]**2+av1[None,:]**2
    d0=np.minimum(866025*u0,866026*u0)
    depth=d0[:,None]-500000*av1[None,:]
    core=(n0>=(S//4)**2) & (
        ((n1<=(3*S)**2) & (depth>=5000*S)) |
        ((n1<=(4*S)**2) & (depth>=170000*S))
    )
    outs=(n0>=(4*S)**2) & (n1<=radius_lower**2) & (
        a*u0[:,None]-c*av1[None,:]>=-cone_offset*den
    )
    return int(np.sum(weights[core|outs],dtype=np.int64))

def endpoints(RL, RH, bs, abc):
    a,c,den=abc
    k0=isqrt(RL*RL-bs*bs)
    k1=isqrt(RH*RH-bs*bs)+1
    x0=(c*k0-a*bs)//den
    x1=ceildiv(c*k1-a*bs,den)
    y0=(a*k0+c*bs)//den
    y1=ceildiv(a*k1+c*bs,den)
    assert x0>=0 and y0>=0
    return x0,x1,y0,y1

def check_scalar_guards():
    ctx.prec = 128
    assert 4*866025**2 < 3*S**2 < 4*866026**2
    a, c, d = (28, 45, 53)
    assert a*a+c*c==d*d and 2*a>d
    assert 4*a*S > 1450000*d
    assert 4*c*S > 1450000*d
    xlo, _, _, yhi = endpoints(4*S, 4*S, 1450000, (a, c, d))
    assert 866025*xlo-500000*yhi > 170000*S
    ratio = arb(217)/1000
    sig_up = arb(436)/1000
    assert ratio**2 < arb(9)/191 and sig_up**2 > arb(19)/100
    drop_outer = (-(12*ratio)**2/2).exp()
    drop_inner = (-((arb(9)/10)*12-4)**2/(2*sig_up**2)).exp()
    drop_far_side = 1 - gaussian_cdf((arb(9)/10)*(arb(a)/d)*12/sig_up)
    prob = gaussian_cdf(ratio*arb(29)/20) - drop_outer - drop_inner - drop_far_side
    assert prob > arb(".520")
    cutoff = Fraction(3, 200000)
    assert 2*Fraction(520,1000)-1 > 16*cutoff
    print("Pure cone tail mass", prob, flush=True)


def check_polar_order():
    pi = arb.pi()
    chi = pi/3-(arb(28)/53).asin()
    eta = pi/20
    D = arb(3)/200000
    delta = (60*D/4).asin()
    assert eta < chi and chi+eta < pi/3 and chi+delta < pi/6
    inner = arb(1)/125
    for depth, radius in ((arb(".0012"),inner), (arb(".005"),arb(1)),
                          (arb(".17"),arb(3))):
        assert depth/radius < eta.sin()

    a, b = arb(".90"), arb(".91")
    sa, sb = (1-a*a).sqrt(), (1-b*b).sqrt()
    reference_derivative = 3*a/(2*(2*pi).sqrt()*sa)
    reference_hessian = b*b/(sb*sb)
    # A scalar contrast has second directional derivative at most
    # (b/sigma_b)^2 E|Z^2-1| <= (b/sigma_b)^2.
    assert 4*(-arb(1)/2).exp()/(2*pi).sqrt() < 1

    def derivative_error(radius):
        return (2*D*(radius*radius/2).exp()/(sb*sb)
                *(radius+(-arb(1)/2).exp()/sb))

    central_margin = (reference_derivative*(pi/3+chi).cos()
                      -reference_hessian*inner-derivative_error(inner))
    assert central_margin > 0
    outer_central = arb(1)/100
    assert (reference_derivative*eta.cos()
            -reference_hessian*outer_central-derivative_error(outer_central) > 0)
    # The compact score-coordinate ball remains star-shaped at radius .008.
    distortion, shift = arb(".12"), arb(".00054")
    normalized_error = distortion+shift/inner
    assert normalized_error+distortion*(1+normalized_error)/(1-distortion) < 1
    print("Central tilted-order derivative margin", central_margin, flush=True)


def certify():
    check_scalar_guards()
    weights = mass_table()
    noises = [source_noise(
        isqrt((S//RHO_SCALE)**2*(RHO_SCALE**2-(r+1)**2)),
        isqrt((S//RHO_SCALE)**2*(RHO_SCALE**2-r**2))+1,
    ) for r in range(900,910)]
    pure_angle = (28,45,53)
    offset = 1450000
    least = (P**2,None)
    for R in range(4*S,12*S,RSTEP):
        obs = endpoints(R,R+RSTEP,offset,pure_angle)
        for r,(sl,sh) in zip(range(900,910),noises):
            m = phase_lower(r,r+1,R,offset,pure_angle,sl,sh,*obs,weights)
            if m < least[0]:
                least = (m,(R,r))
    print("Pure cone finite-box minimum numerator and witness", least, flush=True)
    assert 1000*least[0] > 520*P**2
    check_polar_order()


if __name__ == "__main__":
    certify()
