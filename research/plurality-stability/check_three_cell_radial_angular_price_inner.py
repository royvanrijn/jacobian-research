"""Directed relative local angular-price comparison for three planar cells."""
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import json
import numpy as np
from flint import arb, arb_mat, ctx
from check_three_cell_radial_angular_prices import FIRST
from check_three_cell_radial_support_pressure import RATIO_ROWS
from check_three_cell_weighted_dv6_local_basin import enclose, moments

ctx.prec=100
N=16
ND=32
M=240
WIDTH=arb(1)/20
C=arb(153)/200
TAU=arb(6781)/10000
GAMMA=arb(8)/5
XI=arb(17)/50
ETA=arb(1)/3
CORE=23
PI=arb.pi()
ZERO=arb(0)
ONE=arb(1)
D_FREQ=[arb([1,.5,-.5,-1,-.5,.5][j%6]) for j in range(1,N+1)]
SHP=[ONE+arb(j)/2 for j in range(1,max(N,ND)+1)]
PAT=[[(m-1,arb(comb(n,(n-m)//2))*arb(2)**(1-n)) for m in range(1+(n%2==0),n+1,2)] for n in range(1,max(N,ND)+1)]
PHI_POLY=[sum(arb(FIRST[j-1])/2**24*(arb(4)/5)**j*(-1)**k*comb(j,k)/factorial(k) for j in range(max(1,k),17)) for k in range(17)]
WITNESS=json.loads(Path(__file__).with_name("three_cell_radial_angular_price_inner.json").read_text())
CUTS=WITNESS["cuts_numerator"]
assert CUTS[0]==0 and CUTS[-1]==400 and 100 in CUTS and CORE in CUTS
assert all(type(x) is int for x in CUTS)
assert all(a<b for a,b in zip(CUTS,CUTS[1:]))
assert type(WITNESS["steps_denominator"]) is int and WITNESS["steps_denominator"]>0
assert len(WITNESS["steps_numerator"])==len(CUTS)-1
assert all(type(x) is int for x in WITNESS["steps_numerator"])
STEPS=[arb(j)/WITNESS["steps_denominator"] for j in WITNESS["steps_numerator"]]
GRID_Z=[arb(j)/M-ONE/3 for j in range(M+1)]
GRID_ARC=[[((m+1)*PI*j/M).sin()/((m+1)*PI) for j in range(M+1)] for m in range(ND)]
GRID_DELTA=[[val-row[M//3] for val in row] for row in GRID_ARC]
GRID_DIAG=[[row[M//3]*row[M//3]-val*val+2*row[M//3]*arb([1,.5,-.5,-1,-.5,.5][m%6])*z
            for val,z in zip(row,GRID_Z)] for m,row in enumerate(GRID_ARC,1)]
GRID_SQUARE=[z*z for z in GRID_Z]
GRID_VAR=[value*value for value in GRID_DELTA[0]]
GRID_COST_MAT=arb_mat(2+ND,M+1,[*GRID_SQUARE,*GRID_VAR,*[f for row in GRID_DIAG for f in row]])
GRID_PRICE_MAT=arb_mat(N+1,M+1,[*GRID_Z,*[f for row in GRID_DELTA[:N] for f in row]])
MIN_WIDTH_NODE=(WIDTH-(arb(3).sqrt()/M)).lower()
NODES=np.asarray([(i,j,M-i-j) for i in range(M//3+1) for j in range(i,(M-i)//2+1)
                  if not arb(sum((k-M//3)**2 for k in (i,j,M-i-j)))/M**2 < MIN_WIDTH_NODE*MIN_WIDTH_NODE],dtype=int)
I,J,K=NODES.T

def up(x):
    return np.nextafter(x,np.inf)
def down(x):
    return np.nextafter(x,-np.inf)

def arb_up(x):
    upper = float(up(float(x.upper())))
    assert arb(upper) >= x.upper()
    return upper


def arb_down(x):
    lower = float(down(float(x.lower())))
    assert arb(lower) <= x.lower()
    return lower


def sqrt_upper(z):
    upper = up(np.sqrt(np.maximum(z, np.finfo(float).tiny)) * np.where(z<=np.finfo(float).tiny, 2, 1))
    while np.any(down(upper * upper) < z):
        upper = up(upper)
    return upper


def univ_phi(lo,hi):
    mid=(lo+hi)/2
    r=(hi-lo)/2
    shifted=[sum(c*comb(j,k)*mid**(j-k) for j,c in enumerate(PHI_POLY) if j>=k) for k in range(len(PHI_POLY))]
    error=sum(abs(v)*r**k for k,v in enumerate(shifted) if k)
    return shifted[0]+arb(0,error.upper())

def incomplete_shp(n,x):
    return x.gamma_upper(SHP[n],1)

def gram_data(rlo,rhi):
    r=rlo.union(rhi)
    d=1-r*r
    dmin=(1-rhi*rhi).lower()
    dmax=(1-rlo*rlo).upper()
    kmin=(rlo*rlo/(1-rlo*rlo)).lower()
    kmax=(rhi*rhi/(1-rhi*rhi)).upper()
    bb=[d*(2*r)**(n+1)*SHP[n].gamma()**2/factorial(n+1) for n in range(N)]
    means=[]; second=[]; core=[]; squares=[]; factors=[]
    for n in range(N):
        # Survival values increase with the Gamma scale.
        def surv(x):
            return incomplete_shp(n,x/dmin).union(incomplete_shp(n,x/dmax))
        survs=[surv((arb(u)/100)**2) for u in CUTS]
        weights=[s-t for s,t in zip(survs[:-1],survs[1:])]
        moments_1=sum(a*z for a,z in zip(weights,STEPS))
        moment_2=sum(a*z*z for a,z in zip(weights,STEPS))
        c=1-survs[CUTS.index(CORE)]
        means.append(moments_1); second.append(moment_2); core.append(c)
        squares.append(sum(a*z*z for a,z,ul in zip(weights,STEPS,CUTS) if ul<CORE))
        factors.append(sum(q*D_FREQ[m]**2 for m,q in PAT[n]))
    base=TAU-GAMMA+sum(b*f*(s-u*u) for b,f,s,u in zip(bb,factors,second,means))
    weight_in=(1-ETA)*(1-core[0]); weight_out=-(1/ETA-1)*core[0]
    base-=bb[0]*D_FREQ[0]**2*(weight_in*squares[0]+weight_out*(second[0]-squares[0]))
    return kmin,kmax,means,base,weight_in,weight_out

D_SCALE=[arb(2)**n*SHP[n-1].gamma()/factorial(n) for n in range(1,ND+1)]

def point_quantities(r_data, ulo,uhi,Z,core,need_diagonal=True,upper_phase=False):
    kmin,kmax,means,_,WI,WO=r_data
    xlo=(kmin*ulo*ulo).lower()
    xhi=(kmax*uhi*uhi).upper()
    x=xlo.union(xhi)
    v=ONE if ulo>=1 else ulo.union(uhi)
    is_origin=uhi<=1
    assert is_origin or ulo>=1
    # Positive coefficient when divided by v = min(√t,1).
    if is_origin:
        c0=(kmin*ulo*(-xhi).exp()).lower()
        if uhi>0:
            c0=max(c0,((1-(-xlo).exp())/uhi).lower())
        zero_harm=c0.union(kmax*uhi if ulo==0 else (1-(-xhi).exp())/ulo)
    else:
        zero_harm=1-(-x).exp()
    dstar=arb(6)/25 if is_origin else arb(6)/25*v
    for t,_,c in RATIO_ROWS:
        if not uhi**2 < enclose(t):
            dstar=max(dstar.upper(), (enclose(c)/(ulo if is_origin else ONE)).upper())
    radial_zero=zero_harm-C*dstar
    coeffs=[ZERO]*ND
    phase_g=[ZERO]*N
    weights=[ZERO]*(N+1)
    for n in range(1,ND+1 if need_diagonal else N+1):
        pow2=n-int(is_origin)
        # a_n/v has its sole interior critical point at x = pow2/2.
        f=lambda x: (-x).exp()*(x.sqrt()**pow2 if pow2 else ONE)
        lo,hi=f(xlo),f(xhi)
        upper=max(lo.upper(),hi.upper())
        if xlo<=arb(pow2)/2<=xhi:
            upper=max(upper,f(arb(pow2)/2).upper())
        a_n=D_SCALE[n-1]*min(lo.lower(),hi.lower()).union(upper)
        if is_origin:
            a_n*=kmin.union(kmax).sqrt()
        for m,q in PAT[n-1]:
            coeffs[m]+=q*a_n
            if n<=N:
                increment=Z-means[n-1]
                phase_g[m]+=q*a_n*(abs(increment) if upper_phase else increment)
        if n==1:
            W=a_n*(WI if core else WO)
    phase_g[0]-=W*Z
    phase_linear=GAMMA*univ_phi(ulo**2,uhi**2)-XI
    # The unnormalized response and its exact tangent.
    base_coeff=[-2*d*g*v for d,g in zip(D_FREQ,phase_g)]
    tangent=phase_linear+sum(d*g for d,g in zip(D_FREQ,base_coeff))
    D0=radial_zero+(PI*kmin).sqrt()*(ONE if is_origin else ulo)/2*(-3*xhi/4).exp()*(xhi.sqrt()/2).erfc()
    D0-=(2*PI/3)*(PI*kmax).sqrt()*(ONE if is_origin else uhi)*(-xlo).exp()*WIDTH*(arb(2)/3).sqrt()
    dlo=(arb(1)/2-PI/2*WIDTH*(arb(2)/3).sqrt()).lower()
    dhi=(arb(1)/2+PI/2*WIDTH*(arb(2)/3).sqrt()).upper()
    W_lo=W.lower()
    D0+=(W_lo*dlo*dlo if W_lo>=0 else W_lo*dhi*dhi)
    assert D0.lower()>0,(ulo,uhi,D0)
    err=sum(abs(c)*(PI*m/2*WIDTH/arb(2).sqrt() if m%3 else (PI*m)**2*WIDTH**2/(6*arb(3).sqrt()))
            for m,c in enumerate(base_coeff,1))
    bound_small=((abs(tangent)+err)**2/(4*D0.lower())).upper()
    return bound_small,phase_linear,base_coeff,-C*dstar,W,coeffs

def panel_bound(r_data,ulo,uhi,Z,core,R):
    small,l,phase_coeff,radial_zero,W,coeffs=point_quantities(r_data,ulo,uhi,Z,core)
    cost=arb_mat(1,ND+2,[radial_zero,W,*coeffs])*GRID_COST_MAT
    response=arb_mat(1,N+1,[l,*phase_coeff])*GRID_PRICE_MAT
    cerr=(3*(2*abs(radial_zero)+6*abs(W)+2*sum(coeffs))/(8*M**2)).upper()
    perr=((sum(abs(g)*m*PI for m,g in enumerate(phase_coeff,1)))/(8*M**2)).upper()*arb(3).sqrt()
    c_lo=np.array([arb_down(cost[0,j]) for j in range(M+1)])
    p_lo=np.array([arb_down(response[0,j]) for j in range(M+1)])
    p_hi=np.array([arb_up(response[0,j]) for j in range(M+1)])
    Cbig=down(down(down(c_lo[I]+c_lo[J])+c_lo[K])-arb_up(cerr))
    if np.min(Cbig)<=0:
        fallback_cost=(1-C)*(arb(6)/25)+min(arb(0),W.lower())
        assert fallback_cost>0,(ulo,uhi,np.min(Cbig),fallback_cost)
        return ((abs(l)+sum(abs(a) for a in phase_coeff))**2/(4*fallback_cost)).upper()
    sqdiff=[]
    for i,j in [(I,J),(I,K),(J,K)]:
        u=np.maximum(up(p_hi[i]-p_lo[j]),up(p_hi[j]-p_lo[i]))
        sqdiff.append(up(u*u))
    norm_squared=up(up(up(sqdiff[0]+sqdiff[1])+sqdiff[2])/3)
    Pbig=up(sqrt_upper(norm_squared)+arb_up(perr))
    y0=arb_down(min(ulo.lower(),ONE)/R)
    vertex=up(Pbig/down(2*Cbig))
    peak=up(up(Pbig*Pbig)/down(4*Cbig))
    clipped=up(up(Pbig*y0)-down(Cbig*down(y0*y0))) if y0>0 else peak
    maximum=np.max(np.where(vertex<y0,clipped,peak))
    return max(small,arb(float(maximum)))

def tail_bound(r_data):
    kmin,kmax,_,_,_,_=r_data
    # The bounded step profile vanishes for u>=4.
    ulo=uhi=arb(4)
    _,_,phase,_,W,_=point_quantities(r_data,ulo,uhi,arb(0),False,False,True)
    Cmin=(1-C)*enclose(Fraction(39,50))-abs(W)
    assert Cmin>arb(9)/50,Cmin
    and_phase=sum(abs(a) for a in phase)
    poly=[GAMMA*c-(XI if k==0 else 0) for k,c in enumerate(PHI_POLY)]
    gaussian_mom=moments(ONE, arb(4), None,65)
    exact=sum(a*b*gaussian_mom[2*(i+j)+1] for i,a in enumerate(poly) for j,b in enumerate(poly))
    return (exact.sqrt()+and_phase*arb(-8).exp())**2/(4*Cmin)

def main():
    for i in range(1576,1600):
        run_test(arb(i)/2000,arb(i+1)/2000,arb(1)/50,200)


def run_test(lo,hi,radius,density):
    R=arb(radius)
    data=gram_data(arb(lo),arb(hi))
    integ=tail_bound(data)
    for ul,uh,Z in zip(CUTS[:-1],CUTS[1:],STEPS):
        count=max(1,(density*(uh-ul)+99)//100)
        for i in range(count):
            ulo=(arb(ul)+arb(uh-ul)*i/count)/100
            uhi=(arb(ul)+arb(uh-ul)*(i+1)/count)/100
            bound=panel_bound(data,ulo,uhi,Z,uh<=CORE,R)
            weight=((uhi.erf()-ulo.erf())*PI.sqrt() if uh<=100 else (-ulo**2).exp()-(-uhi**2).exp())
            integ+=bound*weight
    upper=(data[3]+integ).upper()
    print(lo,hi,radius,"upper",upper,flush=True)
    assert upper < -arb(69)/1000, (lo,hi,radius,upper)

if __name__=="__main__":
    main()
