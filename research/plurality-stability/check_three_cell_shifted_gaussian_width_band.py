"""Directed shifted ground-state width floor comparison."""
from fractions import Fraction as Q
from math import factorial
from flint import arb, arb_mat, ctx
from check_three_cell_radial_angular_prices import enclose, positive_pivots


def span(a,b):
    # All endpoints are exact outward Arb endpoints.
    assert a<=b
    return a.union(b)


def angular_constants(m0):
    m=enclose(m0)
    pi=arb.pi()
    v=1-3*m
    c=2*(1-(pi*v).cos())/(pi*v)**2
    gamma=4*(pi*m).sin()**4/(9*pi*pi)*(1-(pi*v).cos())/v**2
    cm=(pi*(1-2*m)).cos()
    cp=(pi*m).cos()
    beta=cp/cm*(1-cm*cm)/4
    pm=[(arb(7)/9,-arb(1)/2),(arb(2)/9,(2*pi*m).cos())]
    assert 0<beta<1
    assert all(-c<p<0 for _,p in pm)
    assert c>beta
    return c,gamma,beta,pm


def velocity(r,c,gamma,beta,pm,y):
    # t=x^2 and y=sqrt(h)x under g(x)=exp(b x^2)/x.
    d=c*c-r*r
    hh=d/(1-r*r)
    w=r*y/d.sqrt()
    w2=w*w
    ell=(1-c*c)/(r*r)
    # This paired difference uses the same base normalizer for all t.
    fM=(-w).erfc()/c-r*c*((1-c*c)*y*y/hh).exp()*(-c*w).erfc()
    v=fM/2
    def F(t,extra):
        return ((t*t-1+extra)*w2).exp()*(-t*w).erfc()
    for wt,p in pm:
        v+=wt*(F(p/c,0)/c+r*p*F(p,ell))/2
    norm=2*w/arb.pi().sqrt()
    p=-beta
    q=p/c
    d1=2*q*w2*F(q,0)+norm*(-w2).exp()
    d2=(1+2*p*p*w2)*F(p,ell)+p*norm*((ell-1)*w2).exp()
    v+=2*gamma*(d1/(c*c)-r*d2)
    return v


def velocity_tail(r,c,gamma,beta,pm,lo):
    d=c*c-r*r
    hh=d/(1-r*r)
    # Only the positive terms need upper bounds at infinity. The
    # positive phase derivative term w*exp(-w^2) is decreasing here.
    w=(r*lo/d.sqrt()).lower()
    assert w>1
    v=1/c-r*c/2*((1-c*c)*lo*lo/hh).exp()*(-c*w).erfc()
    for wt,p in pm:
        v+=wt*(((p/c)**2-1)*w*w).exp()/(2*c)
    v+=4*gamma/(c*c*arb.pi().sqrt())*w*(-w*w).exp()
    return v


def endpoint_powers(x,n):
    if x is None:
        return [arb(0)]*(2*n+2)
    out=[(-x*x).exp()]
    for j in range(2*n+1):
        out.append(out[-1]*x)
    return out


def moments(a,b,n,pa,pb):
    ea=(a).erfc()
    eb=arb(0) if b is None else b.erfc()
    out=[ea-eb]
    h=1/arb.pi().sqrt()
    for i in range(1,n+1):
        out.append(arb(2*i-1)/2*out[-1]+h*(pa[2*i-1]-pb[2*i-1]))
    return out


def hermites(N):
    return arb_mat([
        [arb((-1)**(j-k)*factorial(2*j)*2**(2*k))/
         (factorial(j-k)*factorial(2*k)*(arb(2)**(2*j)*factorial(2*j)).sqrt())
         if k<=j else arb(0)
         for k in range(N+1)]
        for j in range(1,N+1)
    ])


def verify(low,high,m,N,mesh,tail,reserve):
    ctx.prec=250
    lo,hi=map(enclose,(low,high))
    r=span(lo.lower(),hi.upper())
    c,g,beta,pm=angular_constants(m)
    assert c>hi
    lambda_tail=((1-(hi/c)**(2*N+2))/c).lower()
    rs=(1-(hi/c)**2)/c
    assert enclose(reserve)<min(arb(1),(N+1)*lo.lower()**(2*N))
    # Reserve a fixed fraction relative to the first nonconstant
    # spectral gap before taking the high-mode square completion.
    lambda_tail=(lambda_tail-enclose(reserve)*rs).lower()
    lower=[((1-(hi/c)**(2*j))/c-enclose(reserve)*rs).lower() for j in range(1,N+1)]
    powers=[arb(0)]*(2*N+1)
    hmat=hermites(N)
    left=arb(0)
    pa=endpoint_powers(left,2*N)
    maxV=arb(-100)
    for k in range(1,mesh*tail+2):
        right=None if k>mesh*tail else enclose(Q(k,mesh))
        if right is None:
            v=velocity_tail(r,c,g,beta,pm,left)
        else:
            y=span(left.lower(),right.upper())
            v=velocity(r,c,g,beta,pm,y)
        top=v.upper()
        assert top<lambda_tail,(low,high,k,float(top),float(lambda_tail))
        maxV=max(maxV,top)
        f=(lambda_tail*top/(lambda_tail-top)).upper()
        pb=endpoint_powers(right,2*N)
        ms=moments(left,right,2*N,pa,pb)
        for j in range(2*N+1):
            powers[j]+=f*ms[j]
        left=right
        pa=pb
    K=hmat*arb_mat([[powers[i+j] for j in range(N+1)] for i in range(N+1)])*hmat.transpose()
    a=arb_mat([[lower[i] if i==j else 0 for j in range(N)] for i in range(N)])-K
    gmin=positive_pivots(a)
    print('band',str(low),str(high),'width',str(m),'reserve',str(reserve),'pivot',float(gmin),'max potential',float(maxV),flush=True)
    return gmin


COVER = (
    ("29/100", 18, 1000,
     "22/25 3553/4000 7139/8000 1793/2000 1441/1600 3619/4000 7271/8000 583/640 913/1000"),
    ("3/10", 18, 1000,
     "913/1000 919/1000 461/500 37/40 116/125 931/1000 467/500 1871/2000 937/1000"),
    ("31/100", 20, 1200,
     "937/1000 1883/2000 151/160 473/500 3793/4000 1901/2000 7613/8000 3811/4000 7631/8000 191/200"),
    ("8/25", 24, 1600,
     "191/200 1531/1600 767/800 1537/1600 77/80 3083/3200 1543/1600 3089/3200 773/800 619/640 6193/6400 1549/1600 6199/6400 3101/3200 1241/1280 97/100"),
)


def main():
    current=Q(22,25)
    min_pivot=arb(1)
    count=0
    for m,degree,mesh,encoded in COVER:
        cuts=tuple(map(Q,encoded.split()))
        assert cuts[0]==current
        for low,high in zip(cuts,cuts[1:]):
            assert low<high
            pivot=verify(low,high,Q(m),degree,mesh,6,Q(1,200))
            min_pivot=min(min_pivot,pivot)
            count+=1
        current=cuts[-1]
    assert current==Q(97,100) and count==40
    print('full cover',count,'least pivot',float(min_pivot),flush=True)


if __name__=='__main__':
    main()
