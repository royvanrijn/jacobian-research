"""Directed shifted Gaussian width comparison with an unrestricted central disk."""
from fractions import Fraction as Q
from flint import arb, arb_mat, ctx
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_shifted_gaussian_width_band import (
    angular_constants, endpoint_powers, hermites, moments, span, velocity, velocity_tail,
)


def central_factors(m0):
    m=enclose(m0)
    pi=arb.pi()
    u=1-m
    c=2*(1-(pi*u).cos())/(pi*u)**2
    P=[(arb(1)/3,(2*pi*m).cos())]
    for j in range(1,17):
        wt=Q((17-j)**2-(16-j)**2,16**2)
        cp=(pi*(arb(2)/3-(arb(2)/3-m)*j/16)).cos()
        P.append((enclose(wt*Q(2,3)),cp))
    assert all((-c<p and p<c) for _,p in P)
    assert sum(w*v for w,v in P)>P[0][1]
    aa=enclose(Q(6,25))
    # The AP positive first coefficient is 5/(4*pi^2).
    # All higher coefficients of both pairings are nonnegative.
    slope=min((arb(5)/(4*pi*pi)).lower(),((c+sum(w*v for w,v in P))/2).lower())
    assert 1+slope*aa>(aa.exp()+(-aa).exp())/2
    return c,P


def central_charge(r,c,x0):
    # Uniform mixed-pair perturbation of the ground potential.
    x=enclose(x0)
    d=1-r*r
    k=r*r/d
    b=(1-c*c)/d
    q=2*r/d
    pref=arb.pi().sqrt()*d.sqrt()
    assert k>b
    K=6*x*x/(d*(arb.pi()*arb(1).exp()).sqrt())*(2*x*x/d).exp()
    D=2*q*x**3/pref*(q*q*x*x/(4*(k-b))).exp()
    # Only ideal Dirichlet pairs with one endpoint below x and angle
    # argument above .24 are omitted. The conditional kernel is folded.
    Y=enclose(Q(6,25))/(q*x)
    assert Y>x
    A=(c*(Y-r/c*x)/d.sqrt()).erfc()
    B=(c*(r/c*Y-x)/d.sqrt()).erfc()
    lost=2/c*max(A.upper(),B.upper())
    return (K+D+lost).upper(),((1-b).sqrt()*x)


def velocity_mixed(r,c,cm,pm,y):
    d=c*c-r*r
    w=r*y/d.sqrt()
    w2=w*w
    ell=(1-c*c)/(r*r)
    def F(t,extra):
        return ((t*t-1+extra)*w2).exp()*(-t*w).erfc()
    v=(F(cm/c,0)/c-r*cm*F(cm,ell))/2
    for wt,p in pm:
        v+=wt*(F(p/c,0)/c+r*p*F(p,ell))/2
    return v


def verify(low,high,m,N,mesh,tail,reserve,x0):
    ctx.prec=250
    lo,hi=map(enclose,(low,high))
    r=span(lo.lower(),hi.upper())
    c,g,beta,pm=angular_constants(m)
    assert c>hi
    patch,limit=central_charge(r,c,x0)
    cm,pmix=central_factors(m)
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
            if right<limit:
                v=velocity_mixed(r,c,cm,pmix,y)
            elif left>limit:
                v=velocity(r,c,g,beta,pm,y)
            else:
                v=velocity(r,c,g,beta,pm,y).union(velocity_mixed(r,c,cm,pmix,y))
        top=(v+patch).upper()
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
    ("29/100", "3/1000", 32, 2000,
     "22/25 7073/8000 3553/4000 7139/8000 1793/2000 1441/1600 3619/4000 14509/16000 7271/8000 583/640 913/1000"),
    ("3/10", "3/1000", 32, 2000,
     "913/1000 919/1000 461/500 37/40 116/125 931/1000 373/400 467/500 1871/2000 937/1000"),
    ("31/100", "1/500", 32, 2000,
     "937/1000 1883/2000 151/160 473/500 3793/4000 1901/2000 7613/8000 3811/4000 7631/8000 191/200"),
    ("8/25", "1/1000", 32, 2000,
     "191/200 1531/1600 767/800 1537/1600 77/80 3083/3200 1543/1600 3089/3200 773/800 619/640 6193/6400 1549/1600 6199/6400 3101/3200 12407/12800 1241/1280 12413/12800 97/100"),
)


def main():
    current=Q(22,25)
    min_pivot=arb(1)
    count=0
    for m,x0,degree,mesh,encoded in COVER:
        cuts=tuple(map(Q,encoded.split()))
        assert cuts[0]==current
        for low,high in zip(cuts,cuts[1:]):
            assert low<high
            pivot=verify(low,high,Q(m),degree,mesh,6,Q(1,200),Q(x0))
            min_pivot=min(min_pivot,pivot)
            count+=1
        current=cuts[-1]
    assert current==Q(97,100) and count==45
    print('full center cover',count,'least pivot',float(min_pivot),flush=True)


if __name__=='__main__':
    main()
