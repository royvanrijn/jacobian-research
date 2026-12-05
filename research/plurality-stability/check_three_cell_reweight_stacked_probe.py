"""Validate a Hermite witness for finite coupled DC6 tests at r=181/200."""

from fractions import Fraction
from functools import lru_cache
from math import comb, factorial

from flint import arb, arb_mat, ctx

ctx.prec = 130
pi=arb.pi()
r=arb(181)/200
eps=arb(4)/10000
modes=((1,1),(2,1),(3,1),(4,2),(4,3),(7,1),(8,1),(9,1),(10,1),
       (11,1),(12,1),(13,1),(14,1),(15,1))
center=tuple(map(arb,("0.0014520472090259388","0.0025018121356064392",
 "0.0021575158829669166","0.00082830242826899508","0.00018304259724714298",
 "0.0077153048256622054","0.011317435800288525","0.0074839413471731514",
 "0.0042294749657506691","0.0023100291523674302","0.00060446597521371349",
 "0.00031586780160585082","0.000031834377648776028","0.000016707756962455341")))
N=18

def exact(x):
    y=Fraction(x)
    return arb(y.numerator)/y.denominator

def rising(x,j):
    z=x*0+1
    for i in range(j):
        z*=x+i
    return z

@lru_cache(maxsize=None)
def exact_weight(n):
    q=Fraction()
    for ell in range(1 if n%2 else 2,n+1,2):
        if ell%3==0:
            continue
        k=(n-ell)//2
        if n%2:
            l=(ell+1)//2
            gamma2=Fraction(factorial(2*l),4**l*factorial(l))**2
        else:
            gamma2=Fraction(factorial(ell//2)**2)
        q+=Fraction(1,ell**2*factorial(k+ell)*factorial(k))*gamma2*rising(Fraction(ell,2),k)**2
    return 9*exact(q)/(2*pi**(1 if n%2 else 2))

@lru_cache(maxsize=None)
def sector_mode(degree,frequency):
    ell=abs(frequency)
    if ell==0 or ell>degree or (degree-ell)%2 or ell%3==0:
        return ()
    k=(degree-ell)//2
    sign=1 if ell%6 in (1,2) else -1
    gamma=Fraction(factorial(ell+1),4**((ell+1)//2)*factorial((ell+1)//2)) if ell%2 else factorial(ell//2)
    prefactor=sign*rising(Fraction(ell,2),k)*gamma/(ell*factorial(k+ell))
    return tuple((-1)**j*Fraction(comb(k+ell,k-j),factorial(j))*prefactor for j in range(k+1))

@lru_cache(maxsize=None)
def skew_pair(n,m):
    out=Fraction(0)
    for k in range(-m,m+1,2):
        for sign in (-1,1):
            ell=k+3*sign
            for j,a in enumerate(sector_mode(n,ell)):
                for l,b in enumerate(sector_mode(m,k)):
                    p=Fraction(abs(ell),2)+j+Fraction(3,2)+Fraction(abs(k),2)+l
                    assert p.denominator==1
                    p=p.numerator
                    u=Fraction(abs(k),2)+l
                    out+=a*b*(Fraction(sign*k*factorial(p),2)+
                      (3*u-Fraction(3*sign*k,2))*factorial(p-1)/2)
    return exact(out)*9/(4*pi*pi.sqrt())

w=[exact_weight(n) for n in range(N+5)]
def coefficient(n,m,k):
    total=arb(0)
    for i,c in enumerate((-r*r,2*r,arb(-1))):
        j=n-m-i
        if 0<=j<=k:
            total+=c*(-1)**j*comb(k,j)
    return total

basis=[[coefficient(n,m,k) for m,k in modes] for n in range(N+5)]
skew=[(n,m,skew_pair(n,m)*(r**m-r**n)) for m in range(2,N+4)
      for n in range(max(1,m-3),m,2)]
jgrid=list(range(1,N+1))

def fields(parameters):
    g=[eps*sum(z*b for z,b in zip(row,parameters)) for row in basis]
    root=[arb(1) if n==0 else (1+g[n]/w[n]).sqrt() for n in range(N+5)]
    d=[arb(0) if n==0 else g[n]/(w[n]*(1+root[n])) for n in range(N+5)]
    return g,root,d

def pair_change(d,n,m):
    return d[n]+d[m]+d[n]*d[m]


@lru_cache(maxsize=None)
def weighted_coefficients(degree):
    size=N+5
    linear=[arb(0) for _ in range(size)]
    quadratic=arb_mat(size,size)
    for m in range(1,N+1):
        if m%3==0:
            continue
        if m%2:
            g=arb(factorial(m+1))/(4**((m+1)//2)*factorial((m+1)//2))*pi.sqrt()
        else:
            g=arb(factorial(m//2))
        norm=arb(3).sqrt()*g/(2*pi*m)
        limit=(N+2*degree-m)//2+1
        ns=[m+2*j for j in range(limit)]
        v=[(-1)**j*norm*(arb(factorial(j))/factorial(j+m)).sqrt()
                   *rising(arb(m)/2,j)/factorial(j) for j in range(limit)]
        I=arb_mat(limit,limit,[arb(int(a==b)) for a in range(limit) for b in range(limit)])
        M=arb_mat(limit,limit)
        for j in range(limit):
            M[j,j]=arb(2*j+m+1)
            if j:
                a=arb(j*(j+m)).sqrt()
                M[j,j-1]=M[j-1,j]=a
        L=I
        power=I
        for k in range(1,degree+1):
            power=M*power
            L=L+power*exact(Fraction((-1)**k*comb(degree,k),factorial(k)))
        q=L*arb_mat(limit,1,v)
        for a,n in enumerate(ns):
            if n>N:
                continue
            linear[n]+=12*v[a]*q[a,0]
            for b,d in enumerate(ns):
                if d<=N:
                    quadratic[n,d]+=6*v[a]*v[b]*L[a,b]
    return linear,quadratic

def residual(d,degree):
    linear,M=weighted_coefficients(degree)
    middle=M*arb_mat(N+5,1,d)
    return sum(d[n]*(linear[n]+middle[n,0]) for n in jgrid)

def equations(parameters):
    _,al,d=fields(parameters)
    station=sum(x*pair_change(d,n,m) for n,m,x in skew)
    scaled=sum(n*r**n*w[n]*al[n]*(d[n]-d[n+2]) for n in jgrid)
    return [v/eps for v in (station,scaled,*(residual(d,k) for k in range(1,6)))]

def jacobian(parameters):
    _,al,d=fields(parameters)
    rows=[]
    for degree in range(1,6):
        linear,M=weighted_coefficients(degree)
        q=M*arb_mat(N+5,1,d)
        rows.append([linear[n]+2*q[n,0] for n in range(N+5)])
    cols=[]
    for j in range(len(modes)):
        dg=[eps*vv[j] for vv in basis]
        dd=[arb(0) if n==0 else dg[n]/(2*w[n]*al[n]) for n in range(N+5)]
        dp=lambda n,m:dd[n]*al[m]+al[n]*dd[m]
        stream=sum(x*dp(n,m) for n,m,x in skew)
        sc=sum(n*r**n*w[n]*(dd[n]*(d[n]-d[n+2])+al[n]*(dd[n]-dd[n+2])) for n in jgrid)
        lag=[sum(q[n]*dd[n] for n in jgrid) for q in rows]
        cols.append([v/eps for v in (stream,sc,*lag)])
    return cols

def mat(cols,indices):
    return arb_mat(7,7,[cols[j][i] for i in range(7) for j in indices])

def verify_root():
    jac=jacobian(center)
    varied_modes = ((1, 1), (2, 1), (3, 1), (4, 3), (7, 1), (10, 1), (13, 1))
    ix = tuple(modes.index(mode) for mode in varied_modes)
    ap=mat(jac,ix).inv()
    R=arb_mat(7,7,[exact(str(float(ap[i,j].mid()))) for i in range(7) for j in range(7)])
    rad=arb(1)/10**14
    box=[(x-rad).union(x+rad) if j in ix else x for j,x in enumerate(center)]
    assert min(box)>0
    f=R*arb_mat(7,1,equations(center))
    movement=max(abs(f[i,0]).upper() for i in range(7))
    print("Root motion",movement,flush=True)
    assert movement<rad/2
    der=R*mat(jacobian(box),ix)
    contraction=max(sum(abs(der[i,j]-(i==j)).upper() for j in range(7)) for i in range(7))
    assert contraction < arb("1.8e-10")
    print("Exact root contraction; varied modes",tuple(modes[j] for j in ix),"contraction",contraction,flush=True)
    return box

def shapes(data):
    g,al,d=fields(data)
    ds=[d[n]-d[n+2] for n in jgrid]
    A=sum(r**n*n*n*w[n]*v*(al[n]-r*r*al[n+2]) for n,v in zip(jgrid,ds))
    B=sum(r**n*n*n*w[n]*v*v for n,v in zip(jgrid,ds))
    assert A > arb("1.1072e-7") and A - B > arb("8.964e-9")
    assert sum(n*n*r**n*w[n]*d[n]**2 for n in jgrid).sqrt()<arb(7)/10000
    assert abs(al[2]/al[1]-1)<arb(7)/100000
    ab=sum(n*(n-1)*r**(n-2)*g[n] for n in jgrid)
    bc=sum(w[n]*n*n*r**(n-1)*al[n]*v for n,v in zip(jgrid,ds))
    cd=sum(2*w[n]*r**n*((n*v/2)**2+al[n]*(
        n*(n-2)*d[n]/4-n*n*d[n+2]/2+n*(n+2)*d[n+4]/4))
           for n,v in zip(jgrid,ds))
    assert ab<0 and ab*cd-bc*bc>0
    print("Dilation energy",A,"ordinary margin",A-B,"Hessian determinant",ab*cd-bc*bc,flush=True)
    return d

def finite_tilts(d):
    def tilt(q,c):
        gain=arb(0)
        for n in jgrid:
            a=c**(arb(n)/2)*sum(d[n+2*j]*rising(arb(n)/2,j)*(1-c)**j/factorial(j)
                                for j in range((N-n)//2+1))
            gain+=w[n]*q**n*a*(2+a)
        return gain
    qs=[exact(x) for x in (".7",".8",".85",".8825",".915",".92",".93",".94",".95",".97")]
    sites=[(q,(1-r)/(1-q)) for q in qs]
    sites +=[(q,exact(c)) for q in [r,exact(".8825"),r+exact(".001"),r+exact(".005"),r+exact(".01"),
                                     exact(".94"),exact(".95"),exact(".97")]
          for c in (".8",".9",".95","1.05","1.1","1.2")]
    sites +=[(q,1+sl*(q-r)) for q in (r-exact(".0001"),r+exact(".0001"))
             for sl in (-30,-15,-5,-1,1,5,15,30)]
    gains=[tilt(q,c) for q,c in sites]
    assert len(gains) == 74 and max(g.upper() for g in gains) < arb("-6e-15")
    print(len(gains),"centered finite tilts; upper gain",max(g.upper() for g in gains),flush=True)
    for anchor, margin in ((".985", "387"), (".99", "3372463")):
        q = exact(anchor)
        rejected = tilt(q, (1-r)/(1-q))
        assert rejected > exact(margin)
        print("Additional anchor",anchor,"rejection",rejected)
    degree12=residual(d,6)
    assert degree12 < arb("-1.7989e-6")
    print("Degree-12 radial norm residue",degree12,flush=True)

def phi(x): return (-x/arb(2).sqrt()).erfc()/2

def cdf(a,b):
    h=arb(1)/128
    shift=h*(arb(3)/5).sqrt()/2
    total=arb(0)
    for j in range(64):
        mid=(arb(j)+arb(1)/2)*h
        for z,weight in ((mid-shift,arb(5)/9),(mid,arb(8)/9),(mid+shift,arb(5)/9)):
            expo=-(a+b)*(a+b)/(4*(1+z))-(a-b)*(a-b)/(4*(1-z))
            total+=weight*expo.exp()/(1-z*z).sqrt()
    ratio=5*h/2
    e=ratio**6/(4*(1-ratio))
    return phi(a)*phi(b)+total*h/(4*pi)+(-e).union(e)

def score(loc,angle,q,d):
    t=loc*loc/2
    factor=q*loc/(1-q*q).sqrt()
    ans=cdf(factor*(angle-pi/6).cos(),factor*(angle+pi/6).cos())
    if not t.is_zero():
        if loc<0:
            angle+=pi
        for n in jgrid:
            head=arb(0)
            for m in range(1 if n%2 else 2,n+1,2):
                coeff=sector_mode(n,m)
                if coeff:
                    pol=sum(exact(c)*t**j for j,c in enumerate(coeff))
                    head+=t**(arb(m)/2)*pol*(m*angle).cos()
            ans+=q**n*d[n]*head*arb(3).sqrt()/(pi.sqrt() if n%2 else pi)
    return ans

def score_grams(d):
    a=arb(9)/10
    scale=(a/r)*((1-r*r)/(1-a*a)).sqrt()
    low=None
    for angle,b,h in (("3/4","-.95",".49"),("1","-1.225",".545")):
        x=[scale*(exact(b)+j*exact(h)) for j in range(6)]
        for t in (0,1,2):
            th=pi*(exact(angle)+arb(2*t)/3)
            M=arb_mat(6,6)
            for i in range(6):
                for j in range(i+1):
                    dif=x[i]-x[j]
                    pref=(-r*r*dif*dif/(8*(1-r*r))).exp()
                    xij=(x[i]+x[j])/2
                    val=pref*score(xij,th,r,d)
                    M[i,j]=M[j,i]=val
            for k in range(1,7):
                minor=arb_mat(k,k,[M[i,j] for i in range(k) for j in range(k)]).det()
                assert minor>0,(angle,t,k,minor)
                low=minor.lower() if low is None else min(low,minor.lower())
    samples=[score((arb(13)/2).sqrt(),arb(0),r,d),
                   score(arb(8).sqrt(),5*pi/6,r,d)]
    assert all(0<v<1 for v in samples)
    print("Six full Gram matrices, min leading minor",low,"scalar scores",samples,flush=True)

if __name__=="__main__":
    parameters=verify_root()
    d=shapes(parameters)
    finite_tilts(d)
    score_grams(d)
