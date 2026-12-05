'''Directed larger compact noncyclic cores with type-resolved traces.'''
import sys
from flint import arb, ctx

def integrals(r, panels, radius_end):
    d = 1-r**2
    sigma = d/(1+3*r/16)
    weight = (arb.pi()/2).sqrt()*sigma**(arb(3)/2)
    first, second = arb(0), arb(0)
    width = radius_end/panels
    for j in range(panels):
        radius = (width*j).union(width*(j+1))
        q = radius**2
        diagonal = (r*q/(1+r)).expm1()
        rotated = (-(r**2+r/2)*q/d).expm1()
        centered = (-r**2*q/(2*d)).expm1()
        Vsquared = max(arb(0), ((2*diagonal+rotated-6*centered)/(3*d)).upper())
        first += (Vsquared.sqrt()*radius*(-q/2).exp()).upper()
        second += (Vsquared*weight*((1/(2*sigma)-1)*q).exp()).upper()
    return first*width, second*width

def check(alpha, cutoff, r_panels=100, t_panels=512):
    a = arb(alpha)/100
    R = arb(cutoff)/1000
    rt3 = arb(3).sqrt()
    c = 3*rt3/(2*arb.pi())
    a_coeff = rt3/(2*arb.pi())*(arb(9)/4-3*a/4)**2+9*a/8
    if alpha == 100:
        a_coeff = 9*c/4
    beta = arb(2).sqrt()*(1-(1-rt3/2)*a)
    bmax, ratio_max = arb(0), arb(0)
    for i in range(r_panels):
        lo = arb(9)/10 + arb(i)/(100*r_panels)
        hi = arb(9)/10 + arb(i+1)/(100*r_panels)
        r = lo.union(hi)
        k = arb.pi()*r*(1-r**2)/(6*(1+3*r/16)**3)
        mass, moment = integrals(r,t_panels,R)
        b_cap = ((beta*arb(2)*mass/3)**2).upper()
        close_rate = max(arb(0),(c**2-b_cap/k).lower())
        ratio = (beta**2*moment/(a_coeff*k*(c+close_rate.sqrt()))).upper()
        bmax=max(bmax,b_cap)
        ratio_max=max(ratio_max,ratio)
    return bmax, ratio_max

def verify_radial_gauge():
    # I_0(z)-1 <= exp(z^2/4)-1, by the nonnegative series coefficients.
    lo, hi = arb(90)/100, arb(91)/100
    c = 27/(4*arb.pi()**2)
    a = hi**2/(2*(1-hi**2))
    b = hi/(1-hi**2)
    for radius, limit in ((20,3000), (24,2000), (30,1246)):
        u = arb(radius)/100
        lower = c*lo*u**2/(2*(1-lo**2))/((a*u**2).expm1()**2+(b**2*u**4/4).expm1())
        assert lower>arb(limit)/1000,(radius,limit,lower)
        print('radial gauge support', radius, 'amplification lower',lower)

if __name__ == '__main__':
    ctx.prec = 100
    if len(sys.argv)>1:
        for i in range(1,len(sys.argv),2):
            a,R=map(int,sys.argv[i:i+2])
            print(a,R,*check(a,R),flush=True)
    else:
        verify_radial_gauge()
        for a,R,limit in ((25,471,987),(50,485,989),(75,500,988),(100,523,995)):
            bmax,rat=check(a,R)
            assert rat<arb(limit)/1000,(a,R,bmax,rat)
            print(a,R,bmax,rat,flush=True)
