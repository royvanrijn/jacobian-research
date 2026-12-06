"""Directed angular-frequency relaxation obstruction at correlation .920."""


import json
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial

from flint import acb, arb, ctx
from check_three_cell_d900_transport_winner_tube_0920 import real
from check_three_cell_d900_central_perimeter_compatibility_0920 import integrals,radius
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_purity_extension import simplex
PACKET = Path(__file__).with_name("three_cell_d900_cyclic_frequency_obstruction_0920.json")
HARMONICS = 64
SPILL = 64


def reference():
    data = json.loads(PACKET.read_text())
    knots = list(map(Q, data["survival_knots"]))
    widths = [list(map(Q, p)) for p in data["width_knots"]]
    assert knots[0] == 0 and knots[-1] == 1
    assert all(a < b for a, b in zip(knots, knots[1:]))
    assert len(widths) == len(knots)
    assert all(len(p) == 3 and min(p) > 0 and sum(p) == 1 for p in widths)
    for i in range(3):
        mass = sum(
            (b-a)*(u[i]+v[i])/2
            for a, b, u, v in zip(knots, knots[1:], widths, widths[1:])
        )
        assert mass == Q(1, 3)
    return knots, widths


def derivative(r):
    return 3/(4*arb.pi()**2)*(2*(-r).acos()/(1-r*r).sqrt()+(r/2).acos()/(1-r*r/4).sqrt())

def pieces(y, p):
    for lo,hi,u,v in zip(y,y[1:],p,p[1:]):
        slope=[(b-a)/(hi-lo) for a,b in zip(u,v)]
        intercept=[a-lo*b for a,b in zip(u,slope)]
        yield lo,hi,u,v,intercept,slope

def moment(a,b,power,j):
    k=real(power+1)
    f=lambda y:arb(0) if y==0 else(-real(y).log()*(j+1)).gamma_upper(k)
    return (f(b)-f(a))/real(j+1)**k

def weighted_exp(lo,hi,mid,moments,phase,frequency):
    start=acb(0,phase+frequency*real(mid)).exp()
    sums=acb(0)
    n=len(moments)-1
    for j,g in enumerate(moments):
        sums+=g*acb(0,frequency)**j/factorial(j)
    error=(abs(frequency)*real((hi-lo)/2))**(n+1)*moments[0]/factorial(n+1)
    return start*sums+acb(arb(0,error.upper()),arb(0,error.upper()))

def angular(pieces):
    pi=arb.pi()
    H={key:[acb(0) for i in range(3)] for key in [(1,Q(1,2)),(2,Q(1))]}
    C={k:[arb(0) for i in range(3)] for k in (Q(1,2),Q(3,2),Q(5,2))}
    U=[arb(0) for i in range(HARMONICS)]
    for a,b,u,v,intercept,slope in pieces:
        left=-Q(1,3)*(intercept[0]-intercept[2])
        step=-Q(1,3)*(slope[0]-slope[2])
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
            for power in (Q(1,2),Q(1),Q(3,2),Q(5,2)):
                raw=[moment(lo,hi,power,k)for k in range(9)]
                table[power]=[sum(comb(n,k)*real(-mid)**(n-k)*raw[k]for k in range(n+1))for n in range(9)]
            for (l,power), coeffs in H.items():
                values=[weighted_exp(lo,hi,mid,table[power],2*pi*l*real(x),2*pi*l*real(w)) for x,w in zip(K,J)]
                for i in range(3):
                    coeffs[i]+=(values[i+1]-values[i])/acb(0,2*pi*l)
            for power, coeffs in C.items():
                for i,(x,w) in enumerate(zip(intercept,slope)):
                    coeffs[i]+=weighted_exp(lo,hi,mid,table[power],pi*real(x),pi*real(w)).imag/pi
    return H,U,C

def evaluate_sin_square(a,b,phase,slope):
    if slope.is_zero():
        return real(b-a)*phase.sin()**2
    return real(b-a)/2 - ((2*(phase+slope*real(b))).sin()-(2*(phase+slope*real(a))).sin())/(4*slope)

def perimeter(parts):
    pi=arb.pi()
    E=arb(0)
    for a,b,_,_,_,s in parts:
        charge=real(sum(v*v for v in s))
        for j in range(128):
            lo=a+(b-a)*j/128;hi=a+(b-a)*(j+1)/128
            mass=real(hi-lo)
            if lo==0:
                E+=(pi/3)*charge*arb(2)**(arb(3)/2)/arb(3)**(arb(5)/2)*(
                       -3*real(hi).log()).gamma_upper(arb(5)/2)
            else:
                r0,r1=radius(lo),radius(hi)
                E+=mass*2*pi*r0**3*real(hi**2)*charge/(3+(9+(2*pi*r1**2*real(lo))**2*charge).sqrt())
    return E+arb(3)/(2*(2*pi).sqrt())


def actual_perimeter(parts):
    pi=arb.pi()
    total=arb(0)
    for a,b,_,_,_,slopes in parts:
        d0=(slopes[2]-slopes[0])/3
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
    low,high=Q(9,100),Q(91,100)
    for a,b,u,v,_,_ in parts:
        for x,y in zip(u,v):
            if x==y:
                if low<=x<=high: ans+=b-a
            else:
                ans+=(b-a)*max(0,min(max(x,y),high)-max(min(x,y),low))/abs(x-y)
    return ans

def main():
    ctx.prec = 896
    y, p = reference()
    pp=list(pieces(y,p))
    r0=real(Q(".92"))
    P=perimeter(pp)
    assert P<real(Q(".964")) and P<derivative(r0).sqrt(),P
    print("perimeter verified",float(P.upper()),flush=True)
    actual=actual_perimeter(pp)
    assert real(Q(".925"))<actual<real(Q(".931"))
    c=(2*arb.pi()*actual/3)**2
    assert real(Q("3.75"))<c<4
    print("actual perimeter interval",float(actual.lower()),float(actual.upper()),"c",float(c.lower()),float(c.upper()),flush=True)
    assert active_count(pp)>Q(123,50)
    cutoff=real(Q(1,2500))
    c0=real(Q(11,3))
    low=real(Q(123,50))/arb.pi()**2*((arb.pi()*c0).sqrt()-c0*cutoff.sqrt()*(5+1/(arb.pi()*real(Q(9,100))).sin()))
    high=3/(arb.pi()*(2-cutoff).sqrt())+3*cutoff.sqrt()/(4*arb.pi()*arb(3).sqrt())
    print("analytic upper bands coefficients",float(low.lower()),float(high.upper()),flush=True)
    assert low>real(Q(".689")) and high<real(Q(".679"))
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
    for z,a,b in zip(hv,[".2219",".1109",".1139",".0629"],[".2221",".1111",".1141",".0631"]):
        assert real(Q(a))<z<real(Q(b)),hv
    print("heads",*map(lambda a:float(a.mid()),hv),"trace",float(trace.mid()),"radial tail",float(tail.mid()),flush=True)
    E_rad=sum(2*moment(a,b,Q(1),2)*real(sum(z*z for z in slope)) for a,b,_,_,_,slope in pp)
    print("radial Dirichlet",float(E_rad.mid()),flush=True)
    H,U,C=angular(pp)
    A1=H[1,Q(1,2)]
    W1=2*sum(abs(v)**2 for v in A1)
    W2=sum(abs(v)**2 for v in H[2,Q(1)])
    generic_tail=1-trace-sum(U)
    RX,RY=U[0]-W1,U[1]-W2
    assert W1 > real(Q(".26399")) and W2 > real(Q(".00742"))
    assert RX > real(Q(".09382311")) and RY > real(Q(".05118"))

    assert generic_tail > 0
    weights=[W1,W2,RX,RY,*U[2:4],generic_tail]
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
        return radial+n(1)*W1+n(2)*W2+n(3)*(RX+U[2])+n(4)*(U[3]+theta*RY)+n(SPILL)*(1-theta)*RY+far

    first=form(r0,0)
    second=form(r0,1)
    S=simplex(r0)
    assert first<S<second
    z=(S-first)/(RY*(r0**4-r0**SPILL))
    assert real(Q(".482865403385"))<z<real(Q(".482865409390"))
    print("exact angular split",float(z.lower()),float(z.upper()),flush=True)
    assert form(r0,z,True)<r0*derivative(r0)-real(Q(".035186"))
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
    assert W1 + real(Q(".23"))*(real(Q(2,3))-W1) < 9/(8*arb.pi())
    nlow=cover(Q(".23"),Q(".892"),lambda r: simplex(r)>form(r,z))
    nu1=cover(Q(".92"),Q(".925"),lambda r: r*derivative(r)>form(r,z,True))
    nu2=cover(Q(".925"),Q(".9996"),lambda r: simplex(r)>form(r,z))
    print("full anchor bands",nlow,nu1,nu2,flush=True)

    ledoux=lambda r:(2/arb.pi()).sqrt()*actual*r.acos()
    assert ledoux(real(Q(1,2)))>real(Q(2,3))
    nled=cover(Q(".5"),Q(".9996"),lambda r:ledoux(r)>1-form(r,z))
    save=(
        (c-1)*W1+(c-3)*RX
       +(4*c-2)*W2+(4*c-4)*z*RY
       +(9*c-3)*U[2]+(16*c-4)*U[3]
    )
    cost=(SPILL-4*c)*(1-z)*RY
    net=(-16*c/2000).exp()*save-E_rad-cost
    assert net>real(Q("1.10568"))
    print("Ledoux compact subdivisions",nled,"linear near-one net saving",float(net.lower()),flush=True)
    A=C[Q(1,2)]
    B=[2*x-y for x,y in zip(A,C[Q(3,2)])]
    G=[4*x-4*y+z for x,y,z in zip(A,C[Q(3,2)],C[Q(5,2)])]
    cap=0
    for a,b,g,v in zip(A,B,G,A1):
        m=b/a
        var=g/a-m*m
        cap+=(abs(m)*abs(v)+((a**2-abs(v)**2)*var).sqrt())**2
    assert cap < real(Q(".07468701")), cap
    print("conditional frequency-one degree-three cap",float(cap.upper()),flush=True)


if __name__ == "__main__":
    main()
