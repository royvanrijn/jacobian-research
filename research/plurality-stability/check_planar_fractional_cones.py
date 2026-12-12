import math as m
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta,betainc
import numpy as np
pi=m.pi
def k(t,s):
    t=min(t,2*pi-t)
    if abs(t-pi)<2e-6: return 1/(s*(1+s)) + (pi-t)**2/(s+3)/(s+1)
    z=(s+1)/2
    pr=beta(z,.5)
    I=pr*.5*betainc(z,.5,m.sin(t)**2)
    if t<pi/2: I=pr-I
    return 1/s+m.cos(t)*I/m.sin(t)**(1+s)
def integ(a,b,s):
    return quad(lambda t:k(t,s),a,b,epsabs=1e-10)[0]
def brute(t,s):return quad(lambda r:r/((r-m.cos(t))**2+m.sin(t)**2)**(1+s/2),0,np.inf,epsrel=1e-10)[0]
def controls():
    err=0; loops=0
    for s in [.01,.1,.25,.5,.75,.9,.99]:
        for ang in [.07,.4,.7,1.,1.4,1.8,2.1,2.94,3.141,pi,5.1]:
            err=max(err,abs(k(ang,s)/brute(ang,s)-1))
        for a in [.05,.25,.65,pi/4,1.,1.25,1.52]:
            for phi in np.linspace(a+.03,pi,21):
                prev=np.zeros(6)
                for th in np.linspace(0,a,16):
                    U=k(phi-th,s); V=k(phi+th,s)
                    curr=np.array([U-V,U+V,2*U+V,U,2*(U+V),U+V])
                    assert np.all(curr>=prev-1e-7) and min(curr)>-1e-7,(curr,prev)
                    prev=curr;loops+=len(prev)
    print("relative error",err,"checks",loops)
    assert err<1e-8
    for s in [.1,.25,.5,.75,.9]:
        # b,a,c,a repeated-label stationary four-ray cone, b & c opposite
        a=brentq(lambda a:2*integ(2*a,pi,s)-integ(pi-2*a,pi,s),.43,1.48)
        H=2*integ(2*a,pi,s)
        def ep(t,r):
            ang=m.atan2(r*m.sin(a),t+r*m.cos(a)); R=m.hypot(t+r*m.cos(a),r*m.sin(a))
            return H/r**s-integ(pi-a-ang,pi+a-ang,s)/R**s
        assert abs(ep(0,1))<1e-9 and ep(.5,1)>0
        # six-ray cone a,b,c,a,b,c. measure signed external discrepancies without table
        b=pi/6
        def penalty(th):
            P=0
            for j,label in enumerate([1,2,0,1,2],1):
                for sign,c in [(1,1),(-1,2)]:
                    def integr(phi):
                        ideal=1 if phi<=pi else 2
                        return ((int(ideal==c)-int(label==c)+int(label==0))*k(phi-sign*th,s))
                    lo=(2*j-1)*b;hi=(2*j+1)*b
                    if j==3:P+=quad(integr,lo,hi,points=[pi])[0]
                    elif j not in [1,5]:P+=quad(integr,lo,hi)[0]
            return P
        H0=2*integ(2*b,pi-b,s)
        phi=m.atan2(m.sin(b),.5+m.cos(b));rho=m.hypot(.5+m.cos(b),m.sin(b))
        assert abs(H0-penalty(b))<1e-7
        E=H0-penalty(phi)/rho**s
        assert E>0
        print(f'{s} four sectors b opening {a*360/pi:.6f}, one-side gain {ep(.5,1):.8f}, six sectors paired gain {E:.8f}')
controls()
