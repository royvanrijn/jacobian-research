"""Replay relative exceptional-radius budgets for the shifted Gaussian width theorem."""
from fractions import Fraction as Q
from flint import arb,ctx
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_shifted_gaussian_width_band import angular_constants,span,velocity
from check_three_cell_shifted_gaussian_width_center import COVER,central_charge,central_factors,velocity_mixed

ctx.prec=220

def lower_badrow(t):
    # t = r sqrt(s/d). The y-change of variables z = (sqrt(u)-r sqrt(s))/sqrt(d)
    # transforms the lower one-body diagonal into the following integral:
    # (1/3)∫ (t+z)(1-exp(-2t(t+z))) exp(-z²) / sqrt(1+2t(t+z)) dz.
    b=t.lower()
    assert b>0
    answer=arb(0)
    z0=-b
    E0=z0.erf()
    # Discard z<-b and z>4. At fixed z≥-b the ratio is
    # increasing before its at-most-one maximum and has limit 1/sqrt(2).
    # At z=0 its denominator is sqrt(1+2b(b+z)).
    for j in range(1,33):
        z=-b+(4+b)*j/32
        a=b+z0
        ratio=min((a/(1+2*b*a).sqrt()).lower(),(1/arb(2).sqrt()).lower())
        integ=(z.erf()-E0)*arb.pi().sqrt()/2
        answer+=ratio*(1-(-2*b*a).exp())*integ/3
        z0=z
        E0=z.erf()
    return answer.lower()


def scalar(low,high,m,x0,slo,shi,reserve,penalty,panels=24):
    ctx.prec=220
    lo,hi=map(enclose,(low,high))
    r=span(lo.lower(),hi.upper())
    c,g,beta,pm=angular_constants(m)
    d=1-r*r
    k=r*r/d
    b=(1-c*c)/d
    h=1-b
    q=2*r/d
    A=(r*r+c*c)/d
    t0=enclose(x0)
    z= (enclose(reserve)*(arb.pi()/d).sqrt()*(1-(r/c)**2)/c).lower()
    price=penalty*(h/d).sqrt()
    assert z>0 and A>0 and k>b>=0
    cut=(arb.pi()*enclose(m)).cos()
    origin=slo==0
    a2,ell,trace,mean=map(arb,[0,0,0,0])
    for j in range(panels):
        lo1=enclose(slo+(shi-slo)*j/panels)
        hi1=enclose(slo+(shi-slo)*(j+1)/panels)
        s=span(lo1.lower(),hi1.upper())
        if origin:
            # On the first annulus use dnu/sqrt(s) as the exceptional measure.
            bad=(r*(arb.pi()/d).sqrt()/6*(-k*s).exp()).lower()
        else:
            bad=lower_badrow(r*(s/d).sqrt())
        assert bad>0
        # The mixed upper kernel uses exp(a) and exp(cos(pi*m)*a).
        def variance(x):
            return (2*r*r/(r*r+c*c)*(1+b-2*(1-x*x)/d)*s).exp()
        I=(variance(arb(1))+2*variance((1+cut)/2)+variance(cut))/4
        cross=(2*arb.pi().sqrt()/(d*d*A.sqrt()))*I
        # On the originally arbitrary central disk use the full mixed kernel.
        sqrt_s=hi1.upper().sqrt() if origin else s.sqrt()
        cross+=2*t0/(d*d)*(-2*k*s+2*q*t0*sqrt_s).exp()
        a2=max(a2,(cross/bad).upper())
        scale=s if origin else sqrt_s
        ell=max(ell,(2*g*q*scale/d*(-k*s).exp()).upper())
        trace=max(trace,((2*r*s/(1+r)).exp()/(d*bad)).upper())
        mean=max(mean,(price/bad).upper())
    return z,a2,ell,trace+mean



def balance_penalty(low,high,m,x0,mesh):
    ctx.prec=220
    lo,hi=map(enclose,(low,high))
    r=span(lo.lower(),hi.upper())
    c,g,beta,pm=angular_constants(m)
    cm,pmix=central_factors(m)
    patch,limit=central_charge(r,c,x0)
    d=1-r*r
    b=(1-c*c)/d
    h=1-b
    xi=(1-c*c)/h
    ell=(1-c*c)/(r*r)
    # At infinity V is bounded by 5 exp(xi*y²).
    assert patch<enclose(Q(1,10))
    assert 0<beta<=enclose(Q(3,5))
    assert 1-beta*beta-ell>enclose(Q(1,2))
    assert all(1-q*q-ell>0 for _,q in pm)
    assert c>enclose(Q(9,10)) and 2*xi<1
    # The only square root varying on the compact core is y via w.
    norm2=arb(0)
    left=arb(0)
    left_erf=arb(0)
    for k in range(1,6*mesh+1):
        right=enclose(Q(k,mesh))
        y=span(left.lower(),right.upper())
        if right<limit:
            v=velocity_mixed(r,c,cm,pmix,y)
        elif left>limit:
            v=velocity(r,c,g,beta,pm,y)
        else:
            v=velocity(r,c,g,beta,pm,y).union(velocity_mixed(r,c,cm,pmix,y))
        right_erf=right.erf()
        norm2+=abs(v+patch).upper()**2*(right_erf-left_erf)
        left=right
        left_erf=right_erf
    # Compare to the variable exact potential before interval upper bounds.
    # The finite arithmetic replay encloses its absolute square on every cell.
    q=1-2*xi
    norm2+=25*(6*q.sqrt()).erfc()/q.sqrt()
    lam=(1-(r/c)**2)/c
    alpha=enclose(Q(1,200))
    eps=enclose(Q(4,5))
    price=norm2.sqrt()+norm2/((1-eps)*alpha*lam)+eps*alpha*lam
    return price.upper()



ANNULI = (Q(0),Q(1,16),Q(1,4),Q(1),Q(2),Q(4),Q(6))
QUOTAS = (
    ("3e-6","8e-6","2e-5","1e-5","1e-6","1.4e-7"),
    ("2.5e-6","6e-6","1.5e-5","6e-6","7e-7","8e-8"),
    ("2e-6","4e-6","9e-6","3e-6","4e-7","5e-8"),
    ("1.5e-6","3e-6","4.5e-6","1.7e-6","2e-7","3e-8"),
)

def main():
    current=Q(22,25)
    largest=arb(0)
    count=0
    for (m,x0,_,mesh,encoded),quotas in zip(COVER,QUOTAS,strict=True):
        cuts=tuple(map(Q,encoded.split()))
        assert cuts[0]==current
        stage_maximum=arb(0)
        for low,high in zip(cuts,cuts[1:]):
            assert low<high
            price=balance_penalty(low,high,Q(m),Q(x0),mesh//4)
            for s,t,mass in zip(ANNULI[:-1],ANNULI[1:],quotas,strict=True):
                z,A,E,C=scalar(low,high,Q(m),Q(x0),s,t,Q(1,250),price)
                ratio=(enclose(Q(mass))*(A+E+z*C)/z).upper()
                assert ratio<enclose(Q(936,1000)),(low,high,s,t,ratio)
                stage_maximum=max(stage_maximum,ratio)
            count+=1
        current=cuts[-1]
        largest=max(largest,stage_maximum)
        print('band',str(cuts[0]),str(current),'maximum quota cost',
              float(stage_maximum),flush=True)
    assert current==Q(97,100) and count==45
    print('full exception cover',count,'maximum quota cost',float(largest),flush=True)


if __name__=='__main__':
    main()
