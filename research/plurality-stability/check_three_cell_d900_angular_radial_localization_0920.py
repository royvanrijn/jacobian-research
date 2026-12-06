"""Directed localization cut and full-CF1 relaxation obstruction on the .920 low ray."""


import json
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial

from flint import acb, arb, ctx
from check_three_cell_d900_transport_winner_tube_0920 import real
from check_three_cell_d900_central_perimeter_compatibility_0920 import integrals,radius
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_purity_extension import simplex
from check_three_cell_d900_cyclic_frequency_obstruction_0920 import (
    moment, weighted_exp, evaluate_sin_square,
)

PACKET = Path(__file__).with_name("three_cell_d900_angular_radial_localization_0920.json")
HARMONICS = 64
SPILL = 117

def reference():
    data = json.loads(PACKET.read_text())
    knots = list(map(Q, data["survival_knots"]))
    widths = [list(map(Q, row)) for row in data["width_knots"]]
    twist = list(map(Q, data["twist_turn_knots"]))
    assert knots == [Q(j, 12) for j in range(13)]
    assert len(widths) == len(twist) == len(knots)
    assert all(len(row) == 3 and min(row) > 0 and sum(row) == 1 for row in widths)
    assert all(
        sum((u[i]+v[i])/24 for u, v in zip(widths, widths[1:])) == Q(1, 3)
        for i in range(3)
    )
    return knots, widths, twist


def derivative(r):
    return 3/(4*arb.pi()**2)*(2*(-r).acos()/(1-r*r).sqrt()+(r/2).acos()/(1-r*r/4).sqrt())

def pieces(y, p):
    for lo,hi,u,v in zip(y,y[1:],p,p[1:]):
        slope=[(b-a)/(hi-lo) for a,b in zip(u,v)]
        intercept=[a-lo*b for a,b in zip(u,slope)]
        yield lo,hi,u,v,intercept,slope

def angular(pieces, twist):
    pi=arb.pi()
    H={key:[acb(0) for i in range(3)] for key in [(1,Q(1,2)),(1,Q(3,2)),(2,Q(1))]}
    U=[arb(0) for i in range(HARMONICS)]
    for i,(a,b,u,v,intercept,slope) in enumerate(pieces):
        twist_slope=(twist[i+1]-twist[i])/(b-a)
        left=-Q(1,3)*(intercept[0]-intercept[2])+twist[i]-a*twist_slope
        step=-Q(1,3)*(slope[0]-slope[2])+twist_slope
        K=[left];J=[step]
        for x,w in zip(intercept,slope):
            K.append(K[-1]+x);J.append(J[-1]+w)
        for l in range(1,HARMONICS+1):
            for x,w in zip(intercept,slope):
                m=evaluate_sin_square(a,b,real(x)*pi*l,real(w)*pi*l)
                U[l-1]+=2*m/(pi*l)**2
        for j in range(8):
            lo=a+(b-a)*j/8;hi=a+(b-a)*(j+1)/8
            mid=(lo+hi)/2
            table={}
            for power in (Q(1,2),Q(1),Q(3,2)):
                raw=[moment(lo,hi,power,k)for k in range(9)]
                table[power]=[sum(comb(n,k)*real(-mid)**(n-k)*raw[k]for k in range(n+1))for n in range(9)]
            for (l,power), coeffs in H.items():
                values=[weighted_exp(lo,hi,mid,table[power],2*pi*l*real(x),2*pi*l*real(w)) for x,w in zip(K,J)]
                for i in range(3):
                    coeffs[i]+=(values[i+1]-values[i])/acb(0,2*pi*l)
    return H,U


def actual_perimeter(parts,twist):
    pi=arb.pi()
    total=arb(0)
    for i,(a,b,_,_,_,slopes) in enumerate(parts):
        d0=(slopes[2]-slopes[0])/3+(twist[i+1]-twist[i])/(b-a)
        ds=(d0,d0+slopes[0],d0+slopes[0]+slopes[1])
        lengths=[real(q*q)*4*pi*pi for q in ds]
        for j in range(1024):
            lo=a+(b-a)*j/1024;hi=a+(b-a)*(j+1)/1024
            mass=real(hi-lo)
            if lo==0:
                value=arb(2)**(arb(3)/2)/arb(3)**(arb(5)/2)*(
                            -3*real(hi).log()).gamma_upper(arb(5)/2)
                total+=arb(0).union((value*sum(lengths)/(4*pi)).upper())
                continue
            r0,r1=radius(lo),radius(hi)
            for q in lengths:
                low=mass*q*r1**3*real(lo**2)/(2*pi*(1+(1+r0**4*real(hi**2)*q).sqrt()))
                high=mass*q*r0**3*real(hi**2)/(2*pi*(1+(1+r1**4*real(lo**2)*q).sqrt()))
                total+=low.union(high)
    return 3/(2*(2*pi).sqrt())+total

def active_count(parts):
    ans=Q(0)
    low,high=Q(7,100),Q(93,100)
    for a,b,u,v,_,_ in parts:
        for x,y in zip(u,v):
            if x==y:
                if low<=x<=high: ans+=b-a
            else:
                ans+=(b-a)*max(0,min(max(x,y),high)-max(min(x,y),low))/abs(x-y)
    return ans

def clipped_moment(frequency, upper_mass, cutoff):
    """Enclose the projection of the clipped radial factor."""
    cap = 3/(arb(2).sqrt()*arb.pi())
    norm = arb(factorial(frequency)).sqrt()
    power = arb(frequency)/2
    moment = cutoff.gamma_lower(frequency+1)
    mass = cap**2*(moment/cutoff**frequency+(-cutoff).exp())
    assert mass > upper_mass, (frequency, mass, upper_mass)
    projection = cap/norm*(moment/cutoff**power+cutoff.gamma_upper(1+power))
    multiplier = cutoff**power/(2*cap*norm)
    return projection, multiplier, cap


def verify_shared_clips(observed, radial_head, target_slope):
    cap1,cap2,cap31,cap_u2,cap_u3,cap_u4 = map(
        real, map(Q, (".28177", ".01169", ".03955", ".05980", ".03465", ".01845"))
    )
    limits = cap1,cap2,cap31,cap_u2,cap_u3,cap_u4
    assert all(value < cap for value, cap in zip(observed, limits, strict=True))
    t3,t4 = map(real, map(Q, ("3.888", "4.42")))
    j3,lambda3,cap = clipped_moment(3,cap_u3,t3)
    j4,lambda4,_ = clipped_moment(4,cap_u4,t4)
    gap = arb(2).sqrt()*cap-(arb(2)/3).sqrt()
    assert gap > 0 and t4>t3
    debit = gap**2*(-t4).exp()*min(lambda3.lower(),lambda4.lower())
    assert debit>real(Q(".00053"))
    lower = arb(1)
    for k in range(5640):
        a,b = (Q(".892")+Q(j,200000) for j in (k,k+1))
        r = real(a).union(real(b))
        radial = real(Q("-.1073"))-(real(Q(".9201"))-r)/3
        assert radial_head(r)>radial, (a,b,radial_head(r))
        w3,w4 = 2*r**3,r**4
        angular = w3*j3**2+w4*j4**2-min((w3*j3).lower(),(w4*j4).lower())*debit
        bound = (target_slope(r)+radial-4*r*cap1-(3*r**2-r**4)*cap2
                 - w3*cap31-w4*cap_u2-angular)
        assert bound>real(Q(".0009")), (a,b,bound)
        lower = min(lower,bound.lower())
    print("Clipped radial caps", float((j3**2).upper()), float((j4**2).upper()), flush=True)
    print("Shared tail debit",float(debit.lower()),"expanded region slope lower",float(lower),flush=True)


def main():
    ctx.prec = 896
    y, p, twist = reference()
    pp=list(pieces(y,p))
    r0=real(Q(".92"))
    actual=actual_perimeter(pp,twist)
    assert real(Q(".892"))<actual<real(Q(".898")) and actual<derivative(r0).sqrt()
    c=(2*arb.pi()*actual/3)**2
    assert real(Q("3.48"))<c<4
    print("actual perimeter interval",float(actual.lower()),float(actual.upper()),"c",float(c.lower()),float(c.upper()),flush=True)
    assert active_count(pp)>Q(259,100)
    cutoff=real(Q(1,2500))
    c0=real(Q(17,5))
    low=real(Q(259,100))/arb.pi()**2*((arb.pi()*c0).sqrt()-c0*cutoff.sqrt()*(5+1/(arb.pi()*real(Q(7,100))).sin()))
    high=3/(arb.pi()*(2-cutoff).sqrt())+3*cutoff.sqrt()/(4*arb.pi()*arb(3).sqrt())
    print("analytic upper bands coefficients",float(low.lower()),float(high.upper()),flush=True)
    assert low>real(Q(".686")) and high<real(Q(".679"))
    M=128
    A,B=[integrals(y,M,k)for k in (0,1)]
    R=[real(Q(1,3))]
    Rcoeff=[]
    for j in range(M):
        rr=[sum(a*real(intercept[i])+b*real(slope[i])for a,b,(_,_,_,_,intercept,slope)in zip(A[j],B[j],pp))for i in range(3)]
        Rcoeff.append(rr)
        R.append(sum(v*v for v in rr))
    n_exact=sum((b-a)*sum(u[i]**2+u[i]*v[i]+v[i]**2 for i in range(3))/3 for a,b,u,v,_,_ in pp)
    trace=real(n_exact)
    tail=trace-sum(R)
    assert tail>0
    hv=[]
    for d in directions():
        hv.extend((sum(real(x)*v[0]for x,v in zip(d,Rcoeff)),
                -sum(real(x)*v[2]for x,v in zip(d,Rcoeff))))
    for z,a,b in zip(hv,[".2179",".1099",".1009",".0519"],[".2181",".1101",".1011",".0521"]):
        assert real(Q(a))<z<real(Q(b)),hv
    print("heads",*map(lambda a:float(a.mid()),hv),"trace",float(trace.mid()),"radial tail",float(tail.mid()),flush=True)
    E_rad=sum(2*moment(a,b,Q(1),2)*real(sum(z*z for z in slope)) for a,b,_,_,_,slope in pp)
    print("radial Dirichlet",float(E_rad.mid()),flush=True)
    H,U=angular(pp,twist)
    A1=H[1,Q(1,2)]
    B1=[2*a-b for a,b in zip(A1,H[1,Q(3,2)],strict=True)]
    W1=2*sum(abs(v)**2 for v in A1)
    W2=sum(abs(v)**2 for v in H[2,Q(1)])
    W31=sum(abs(v)**2 for v in B1)
    assert W1>real(Q(".28162"))
    generic_tail=1-trace-sum(U)
    RX,RY=U[0]-W1-W31,U[1]-W2
    assert min(RX,RY,generic_tail)>0
    weights=[W1,W2,W31,RX,RY,*U[2:4],generic_tail]
    print("angular weights",*map(lambda a:float(a.mid()),weights),flush=True)

    def degrees(l, coeff):
        raw = (coeff*l*l-l)/2
        return (
            l + 2*int(raw.lower().floor().unique_fmpz()),
            l + 2*int(raw.upper().floor().unique_fmpz())
        )

    degree_intervals=[degrees(l,c) for l in range(5,HARMONICS+2)]
    def form(r,theta,der=False):
        if der:
            smallest=min(258,degree_intervals[0][0])
            assert r*real(Q(smallest+1,smallest))<1
        n=lambda j:r**j*(j if der else 1)
        radial=sum(n(j*2)*x for j,x in enumerate(R))+arb(0).union((n(258)*tail).upper())
        far=arb(0).union((n(degree_intervals[-1][0])*generic_tail).upper())
        far+=sum(n(b).union(n(a))*u for (a,b),u in zip(degree_intervals[:-1],U[4:],strict=True))
        return radial+n(1)*W1+n(2)*W2+n(3)*(W31+U[2])+n(4)*(U[3]+RY)+n(5)*theta*RX+n(SPILL)*(1-theta)*RX+far

    first=form(r0,0)
    second=form(r0,1)
    S=simplex(r0)
    assert first<S<second
    z=(S-first)/(RX*(r0**5-r0**SPILL))
    assert real(Q(".55689714905"))<z<real(Q(".55689714907"))
    print("exact angular split",float(z.lower()),float(z.upper()),flush=True)
    assert form(r0,z,True)<r0*derivative(r0)-real(Q(".0008")), r0*derivative(r0)-form(r0,z,True)
    print("slope slack",float((r0*derivative(r0)-form(r0,z,True)).lower()),flush=True)
    for x in (Q(".8"),Q(".892"),Q(".925"),Q(".94"),Q(".96"),Q(".98"),Q(".995")):
        r=real(x)
        delta=simplex(r)-form(r,z)
        assert delta>0,(x,delta)
        print("anchor",x,float(delta.lower()),flush=True)

    def cover(l, u, verified):
        work=[(l,u)]
        n=0
        while work:
            a,b=work.pop()
            s=real(a).union(real(b))
            if verified(s):
                n+=1
                continue
            assert b-a > Q(1, 2**25), (a,b)
            c=(a+b)/2
            work.extend([(a,c),(c,b)])
        return n
    assert W1 + real(Q(".18"))*(real(Q(2,3))-W1) < 9/(8*arb.pi())
    nlow=cover(Q(".18"),Q(".892"),lambda r: simplex(r)>form(r,z))
    nu1=cover(Q(".92"),Q(".925"),lambda r: r*derivative(r)>form(r,z,True))
    nu2=cover(Q(".925"),Q(".9996"),lambda r: simplex(r)>form(r,z))
    print("full anchor bands",nlow,nu1,nu2,flush=True)


    ledoux=lambda r:(2/arb.pi()).sqrt()*actual*r.acos()
    assert ledoux(real(Q(1,2)))>real(Q(2,3))
    nled=cover(Q(".5"),Q(".9996"),lambda r:ledoux(r)>1-form(r,z))
    save=(
        (c-1)*W1+(c-3)*W31
       +(4*c-2)*W2+(4*c-4)*RY
       +(9*c-3)*U[2]+(16*c-4)*U[3]
    )
    cost=(SPILL-c)*(1-z)*RX+(5-c)*z*RX
    net=(-16*c/2000).exp()*save-E_rad-cost
    assert net>real(Q(".1966"))
    print("Ledoux compact subdivisions",nled,"linear near-one net saving",float(net.lower()),flush=True)

    def harmonic_cap(m,u,T):
        frac=(-T).exp()*sum(T**j/factorial(j)for j in range(m+1))
        v=9*(-T).exp()/(2*arb.pi()**2)
        assert v<frac*u
        return (((u-v)*(1-frac)).sqrt()+(v*frac).sqrt())**2

    def radial_head(rate):
        return sum((2*j-5)*rate**(2*j)*w for j,w in enumerate(R[1:17],1))

    def target_slope(rate):
        return 5*(simplex(rate)-real(Q(1,3)))-rate*derivative(rate)

    def cutoff_margin(rate):
        f3=harmonic_cap(3,U[2],real(Q(11,2)))
        f4=harmonic_cap(4,U[3],real(6))
        return (target_slope(rate)+radial_head(rate)-4*rate*W1-(3*rate**2-rate**4)*W2
                -2*rate**3*(W31+f3)-rate**4*(U[1]+f4))

    assert U[2]-harmonic_cap(3,U[2],real(Q(11,2)))>real(Q(".00179"))
    assert U[3]-harmonic_cap(4,U[3],real(6))>real(Q(".00169"))
    caps=[Q(x) for x in (".28172",".01164",".03950",".05960",".03442",".01822")]
    obs=[W1,W2,W31,U[1],U[2],U[3]]
    assert all(x<real(y) for x,y in zip(obs,caps,strict=True))
    X1,X2,X31,U2,U3,U4=list(map(real,caps))
    C3=harmonic_cap(3,U3,real(Q(11,2)))
    C4=harmonic_cap(4,U4,real(6))
    output=[]
    radius_output=[]
    for j in range(5620):
        a,b=[Q(".892")+Q(k,200000) for k in (j,j+1)]
        tested=real(a).union(real(b))
        margin=cutoff_margin(tested)
        assert margin>real(Q(".0018")), (a,b,margin)
        output.append(float(margin.lower()))
        radial=radial_head(tested)
        radial_lower=real(Q("-.1073"))-(real(Q(".9201"))-tested)/3
        assert radial>radial_lower,(a,b,radial)
        target=target_slope(tested)
        robust=(target+radial_lower-4*tested*X1-(3*tested**2-tested**4)*X2
                -2*tested**3*(X31+C3)-tested**4*(U2+C4))
        assert robust>real(Q(".0007")),(a,b,robust)
        radius_output.append(float(robust.lower()))
    print("angular localization strict slope margin",min(output),flush=True)
    print("uniform robust margin",min(radius_output),flush=True)
    verify_shared_clips(obs,radial_head,target_slope)

if __name__=="__main__":
    main()
