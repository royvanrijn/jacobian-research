"""Directed local priced stationarity for all small degree-11 scalar heads."""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import json
from flint import acb, arb, arb_mat, ctx

ctx.prec=100
pi=arb.pi()
root2=arb(2).sqrt()
root3=arb(3).sqrt()
R0=arb(181)/200
LO,HI=arb(9)/10,arb(91)/100
N=11

def rat(x):
    a=Fraction(x)
    return arb(a.numerator)/a.denominator

def phi(x):
    return (-x*x/2).exp()/(2*pi).sqrt()
def Phi(x):
    return (-x/arb(2).sqrt()).erfc()/2


def biv_cdf(a,b):
    # Three-node Gauss on 64 panels, paired with a uniform analytic remainder.
    h=arb(1)/128
    theta=(arb(3)/5).sqrt()
    shift=h*theta/2
    total=arb(0)
    for j in range(64):
        mid=(arb(j)+arb(1)/2)*h
        for z,w in ((mid-shift,arb(5)/9),(mid,arb(8)/9),(mid+shift,arb(5)/9)):
            expo=-(a+b)*(a+b)/(4*(1+z))-(a-b)*(a-b)/(4*(1-z))
            total+=w*expo.exp()/(1-z*z).sqrt()
    # Complex disks of radius 1/5 around panel centers give
    # |exp(expo)/(2*pi*sqrt(1-z*z))|<1/4. The first six Taylor
    # terms are integrated exactly by Gauss. The unsigned difference
    # is bounded by the mass of both integrals times the remaining
    # geometric coefficient bound.
    ratio=5*h/2
    residual=ratio**6/(4*(1-ratio))
    assert residual<arb(15)/10**12
    enclosure=(-residual.upper()).union(residual.upper())
    return Phi(a)*Phi(b)+total*h/(4*pi)+enclosure



def label_modes(point, label):
    x,y=map(rat,point)
    z=acb(x,y)/root2
    turn=acb(1) if label==0 else acb(-arb(1)/2,(-1)**label*root3/2)
    t=(x*x+y*y)/2
    out=[]
    for n in range(1,N+1):
        p,px,py=arb(0),arb(0),arb(0)
        for m in range(1 if n%2 else 2,n+1,2):
            if m%3==0:
                continue
            j=(n-m)//2
            poch=arb(1)
            for k in range(j):
                poch*=arb(m)/2+k
            L=sum((-t)**k*comb(j+m,j-k)/factorial(k) for k in range(j+1))
            Lp=sum(arb(k)*(-1)**k*t**(k-1)*comb(j+m,j-k)/factorial(k) for k in range(1,j+1))
            sin=root3/2*(1 if m%6 in (1,2) else -1)
            c=2*sin/(pi*m)*(1+arb(m)/2).gamma()*poch/factorial(j+m)
            f=(z**m*turn**m).real
            D=m/root2*z**(m-1)*turn**m
            p+=c*f*L
            px+=c*(D.real*L+x*f*Lp)
            py+=c*(-D.imag*L+y*f*Lp)
        out.append((p,px,py))
    # Reference conditional threshold locations in the label's rotated frame.
    w=acb(x,y)*turn
    return tuple(out),(root3/2*w.real+w.imag/2,root3/2*w.real-w.imag/2)

def score(threshold,r):
    scale=r/(1-r*r).sqrt()
    a,b=(scale*u for u in threshold)
    return biv_cdf(a,b)

def score_deriv(threshold,r):
    d=1-r*r
    a,b=(r*u/d.sqrt() for u in threshold)
    u,v=threshold
    return (u*phi(a)*Phi((2*b-a)/root3)+v*phi(b)*Phi((2*a-b)/root3))/(d*d.sqrt())

def fqnorm(arr):
    return sum(abs(a).upper()**2 for a in arr).sqrt().upper()

def run():
    data=json.loads(Path(__file__).with_name("three_cell_winner_gram_palette_probes.json").read_text())
    points=data["points"]
    L=[[arb(v)/2**24 for v in row] for row in data["pre"]]
    modes=[]
    limits=[]
    for x in points:
        for i in range(3):
            m,t=label_modes(x,i)
            modes.append(m)
            limits.append(t)
    weighted=arb_mat([
       [L[k][2*(j//3)]*m[n][1]+L[k][2*(j//3)+1]*m[n][2] for j,m in enumerate(modes)]
       for k in range(N) for n in range(N)
    ])
    baseline=weighted*arb_mat([[score(t,R0)] for t in limits])
    base_error=fqnorm([baseline[k*N+n,0]-(k==n) for k in range(N) for n in range(N)])
    print("baseline left-inverse residual",base_error,flush=True)
    assert base_error<arb(1)/10**6
    max_deriv=arb(0)
    for j in range(512):
        r=(LO+(HI-LO)*j/512).union(LO+(HI-LO)*(j+1)/512)
        slope=weighted*arb_mat([[score_deriv(t,r)] for t in limits])
        max_deriv=max(max_deriv,fqnorm([slope[k,0] for k in range(N*N)]).upper())
    error=base_error+max_deriv/200
    print("bound on preconditioned linear deviation",error,flush=True)
    assert error<arb(233)/1000
    p2=[
        [[sum(weighted[k*N+m,j]*mode[n][0] for j,mode in enumerate(modes))
           for m in range(N)] for n in range(N)]
        for k in range(N)
    ]
    max_quad=arb(0)
    for j in range(64):
        r=(LO+(HI-LO)*j/64).union(LO+(HI-LO)*(j+1)/64)
        quads=[(p2[k][n][m]*r**(n+1)+p2[k][m][n]*r**(m+1))/2
               for k in range(N) for n in range(N) for m in range(N)]
        max_quad=max(max_quad,fqnorm(quads).upper())
    print("bound on preconditioned quadratic norm",max_quad,flush=True)
    assert max_quad<arb(3516)/100
    print("No nonzero stationary polynomial reweight with Euclidean coefficient norm <= 1/50")

if __name__=="__main__":
    run()
