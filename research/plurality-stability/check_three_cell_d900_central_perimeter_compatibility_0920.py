'''Directed perimeter and physical/phase heads of one balanced ordinary profile.'''
from pathlib import Path
from fractions import Fraction as Q
from math import comb, factorial
import json
from flint import arb, ctx

from check_three_cell_d900_joint_moment_0920 import R, directions
from check_three_cell_radial_angular_prices import enclose

S=Path(__file__).resolve().parent


def integrals(y, count, k):
    s=[None if a==0 else -(k+1)*enclose(a).log() for a in y]
    powers=[]
    for j in range(count+1):
        alpha=arb(j+1)
        vals=[arb(0) if a is None else a.gamma_upper(alpha) for a in s]
        powers.append([(b-a)/(factorial(j)*(k+1)**(j+1))
                       for a,b in zip(vals,vals[1:])])
    return [[sum((-1)**j*comb(i,j)*powers[j][u] for j in range(i+1))
             for u in range(len(y)-1)] for i in range(1,count+1)]


def radius(a):
    assert a>0
    return (-2*enclose(a).log()).sqrt()


def angular_row(a,kappa):
    if a==0:
        return arb(1)
    if a==1:
        return arb(0)
    x=-kappa*enclose(a).log()
    return (arb(3)/2).gamma()*x.sqrt()*(-x).hypgeom_1f1(arb(1)/2,arb(2))


def replay():
    ctx.prec=250
    data=json.loads((S/"three_cell_d900_central_perimeter_compatibility_profile_0920.json").read_text())
    y=tuple(map(Q,data["survival_knots"]))
    p=tuple(tuple(map(Q,u))for u in data["width_knots"])
    assert y[0]==0 and y[-1]==1 and all(a<b for a,b in zip(y,y[1:]))
    assert len(p)==len(y) and all(len(u)==3 and min(u)>0 and sum(u)==1 for u in p)
    assert all(sum((b-a)*(u[j]+v[j])/2 for a,b,u,v in zip(y,y[1:],p,p[1:]))==Q(1,3)for j in range(3))
    slopes=[tuple((v-u)/(b-a)for u,v in zip(pi,pj))for a,b,pi,pj in zip(y,y[1:],p,p[1:])]
    ints=[integrals(y,64,k)for k in (0,1)]
    heads=[]
    for d in directions():
        B=[]
        for i in (0,2):
            c=sum(enclose(a)*sum(enclose(v[i]-u*s[i])*ints[0][j][k]+enclose(s[i])*ints[1][j][k]
                  for k,(u,s,v)in enumerate(zip(y,slopes,p)))
                  for j,a in enumerate(d))
            B.append(c)
        heads.append((B[0],-B[1]))
    for head,lo,hi in zip(heads,((".188",".183"),(".135",".177")),
                          ((".190",".185"),(".137",".180"))):
        assert all(enclose(Q(a))<z<enclose(Q(b))for z,a,b in zip(head,lo,hi))
    print("verified physical heads",heads,flush=True)
    pi=arb.pi()
    kappa=enclose(R**2/(1-R**2))
    E=arb(0)
    num=arb(0)
    den=arb(0)
    den_lower=arb(0)
    resolution=384
    for a,b,pa,s in zip(y,y[1:],p,slopes):
        charge=enclose(sum(v*v for v in s))
        for j in range(resolution):
            lo=a+(b-a)*j/resolution
            hi=a+(b-a)*(j+1)/resolution
            width=enclose(hi-lo)
            if lo==0:
                E+=(pi/3)*charge*arb(2)**(arb(3)/2)/arb(3)**(arb(5)/2)*(
                       -3*enclose(hi).log()).gamma_upper(arb(5)/2)
            else:
                r0,r1=radius(lo),radius(hi)
                E+=width * 2*pi*r0**3*enclose(hi**2)*charge/(
                     3+(9+(2*pi*r1**2*enclose(lo))**2*charge).sqrt())
            lower=angular_row(hi,kappa)
            upper=angular_row(lo,kappa)
            w0=enclose(pa[0]+(lo-a)*s[0])
            w1=enclose(pa[0]+(hi-a)*s[0])
            sine=w0.union(w1).sin_pi().lower()
            num+=(width*lower*sine).lower()
            den+=(width*upper).upper()
            den_lower+=(width*lower).lower()
    P_upper=E+arb(3)/(2*(2*pi).sqrt())
    zeta_lower=num/den-(arb(1)/3).sin_pi()
    print("constructed ordinary partition perimeter <=",P_upper.upper(),flush=True)
    print("first sine coordinate lower >=",zeta_lower.lower(),flush=True)
    assert P_upper<enclose(Q(".998441"))
    omitted=enclose((1+R)*R**187)
    assert num>omitted and den_lower>0
    finite_zeta_lower=zeta_lower-omitted/den_lower
    assert finite_zeta_lower>enclose(Q("-.318"))
    print("first finite-polar sine coordinate lower >=",finite_zeta_lower.lower(),flush=True)
    # E implies P below the right-contact ceiling since sqrt(S'_r(T)) > 1.07.
    rr=enclose(R)
    ref=(3/(2*pi*pi)) * (
       (-rr).acos()/(1-rr*rr).sqrt()+(rr/2).acos()/(2*(1-rr*rr/4).sqrt()))
    assert ref.sqrt()>enclose(Q("1.07"))

if __name__=="__main__":
    replay()
