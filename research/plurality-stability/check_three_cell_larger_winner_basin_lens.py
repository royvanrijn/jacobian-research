"""Enclose four phase-purity cone comparisons for the larger winner basin."""
from functools import lru_cache
from math import isqrt

from flint import arb, ctx
import numpy as np

ctx.prec=120
S=10**6
P=10**8
GRID=192
EXT=4
RGRID=125
RHO=5000
Z=np.arange(-EXT*GRID,EXT*GRID+1,dtype=np.int64)
U=Z[:-1]
R0=arb(91)/100
S0=1-R0*R0
D=arb(4)/10000
LAUNCH=3400000
ALPHA=(arb(9)/10)/(arb(19)/100).sqrt()
PRICE=16*D

def cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2

def disk_probability(ray2,offset2, use_tail):
    """Standard Gaussian disk, with squared radius and squared offset."""
    L=ray2/2
    m=offset2/2
    pref=(-m).exp()
    total=arb(0)
    for j in range(60):
        total += pref*L.gamma_lower(j+1,regularized=1)
        pref *=m/(j+1)
    if use_tail:
        assert m<20
        total=total.union(total+pref/(1-m/61))
    return total

@lru_cache(maxsize=None)
def posterior(radius_scaled):
    """Upper bound for worst positive incoming mass D/2 at .91."""
    physical=arb(radius_scaled)/S
    offset2=(physical/R0)**2
    l=0
    h=2*S
    assert disk_probability((arb(h)/S)**2,offset2,False)>D/2
    while h>l+1:
        v=(l+h)//2
        if disk_probability((arb(v)/S)**2,offset2,False)>D/2:
            h=v
        else:
            l=v
    return disk_probability((arb(h)/S)**2/S0,offset2*S0,True).upper()

def seed_table():
    radii=np.arange(1025000,LAUNCH+1,25000,dtype=np.int64)
    assert radii[-1]==LAUNCH
    cap=[]
    maxdepth=0
    for r in radii:
        r=int(r)
        hi=2*S
        lo=0
        eta=posterior(r)
        far=cdf(-ALPHA*arb(3).sqrt()*(arb(r-25000)/S)/2)
        assert 2*cdf(ALPHA*hi/S)-1-far>2*eta+PRICE
        while hi>lo+1:
            v=(lo+hi)//2
            if 2*cdf(ALPHA*v/S)-1-far>2*eta+PRICE:
                hi=v
            else:
                lo=v
        maxdepth=max(maxdepth,hi)
        cap.append(maxdepth)
    print("posterior .020 / 3.4",posterior(20000),posterior(LAUNCH),flush=True)
    return radii,np.array(cap,dtype=np.int64)

def ceildiv(x,d):
    return -((-x)//d)

def floor_root(x):
    z=np.maximum(x,0).astype(np.int64)
    out=np.sqrt(z).astype(np.int64)
    assert np.all(out*out<=z) and np.all(z<(out+1)**2)
    return out

def gaussian_weights():
    F=[cdf(arb(int(z))/GRID) for z in Z]
    w=np.array([int((P*(y-x)).floor().unique_fmpz()) for x,y in zip(F,F[1:])],dtype=np.int64)
    assert np.min(w)>=0 and w.sum()<=P
    return w,np.r_[0,np.cumsum(w,dtype=np.int64)]

def observed(RL,RH,b,abc):
    a,c,den=abc
    k0=isqrt(RL*RL-b*b)
    k1=isqrt(RH*RH-b*b)+1
    xlo=(c*k0-a*b)//den
    xhi=ceildiv(c*k1-a*b,den)
    ylo=(a*k0+c*b)//den
    yhi=ceildiv(a*k1+c*b,den)
    assert min(xlo,ylo)>=0
    return xlo,xhi,ylo,yhi

def noise_limits(ri):
    sl=isqrt((S//RHO)**2*(RHO**2-(ri+1)**2))
    sh=isqrt((S//RHO)**2*(RHO**2-ri**2))+1
    xl=np.minimum(sl*U,sh*U)//GRID
    xh=ceildiv(np.maximum(sl*(U+1),sh*(U+1)),GRID)
    return sl,sh,xl,xh

def core_depth(box_lo,box_hi,radii,depths):
    # At any fixed source abscissa bin, the radial height bound increases
    # with the seed row index and the signed-depth height bound decreases.
    lows=np.zeros(box_lo.shape,dtype=np.int64)
    highs=lows+len(radii)
    for _ in range((len(radii)+1).bit_length()):
        j=(lows+highs)//2
        j=np.minimum(j,len(radii)-1)
        # Compare squared cap using safe nonnegative square factor.
        hc=(866025*box_lo-depths[j]*S)//500000
        rad=radii[j]**2-box_hi**2
        ge=(rad>=0)&((hc<=0)|(rad>=hc*hc))
        upd=lows<highs
        highs=np.where(upd&ge,j,highs)
        lows=np.where(upd&(~ge),j+1,lows)
    j0=np.maximum(0,np.minimum(lows-1,len(radii)-1))
    j1=np.maximum(0,np.minimum(lows,len(radii)-1))
    def cap(j):
        depth=(866025*box_lo-depths[j]*S)//500000
        radius=floor_root(radii[j]**2-box_hi**2)
        return np.where(box_hi<=radii[j],np.minimum(depth,radius),-1)
    return np.where(box_lo>=S,np.maximum(cap(j0),cap(j1)),-1)

def box_probability(ri,xy,proxy,radius_lower,shift,abc,radii,depths,w,qmass,with_prior):
    sl,sh,xl,xh=proxy
    xlo,xhi,ylo,yhi=xy
    sxlo=xl+ri*xlo//RHO
    sxhi=xh+ceildiv((ri+1)*xhi,RHO)
    ymeanlo=ri*ylo//RHO
    ymeanhi=ceildiv((ri+1)*yhi,RHO)
    core=core_depth(sxlo,sxhi,radii,depths)
    aa,cc,den=abc
    upper=np.minimum((aa*sxlo+den*shift)//cc,floor_root(radius_lower**2-sxhi**2))
    upper=np.where(sxhi<=radius_lower,upper,-1)
    for p_abc,p_offset in with_prior:
        p_a,p_c,p_den=p_abc
        prior=(p_a*sxlo+p_den*p_offset)//p_c
        upper=np.maximum(upper,prior)
    lower=np.where(sxlo>=LAUNCH,0,floor_root(LAUNCH**2-sxlo**2)+1)
    upper=np.where(sxlo>=0,upper,-1)

    def range_mass(lo,hi):
        l=lo-ymeanlo;h=hi-ymeanhi
        jl=ceildiv(GRID*l,np.where(l>=0,sl,sh))
        jr=GRID*h//np.where(h>=0,sh,sl)
        jl=np.clip(jl,-EXT*GRID,EXT*GRID)+EXT*GRID
        jr=np.clip(jr,-EXT*GRID,EXT*GRID)+EXT*GRID
        return np.maximum(qmass[jr]-qmass[jl],0)
    inside=np.where(core>=0,range_mass(-core,core),0)
    outside=np.where(upper>=lower,range_mass(lower,upper)+range_mass(-upper,-lower),0)
    assert np.all(inside+outside<=P)
    return int(np.sum(w*(inside+outside),dtype=np.int64))

def tails(abc,shift,required):
    a,c,den=abc
    ratio=arb(217)/1000
    sig=arb(436)/1000
    assert ratio**2<arb(9)/191 and sig**2>arb(19)/100
    assert LAUNCH*min(a,c)>den*shift
    assert a*a+c*c==den*den
    lower=cdf(ratio*shift/S)-(1-cdf((arb(9)/10)*(arb(min(a,c))/den)*12/sig))
    lower-=(-(12*ratio)**2/2).exp()
    lower-=(-((arb(9)/10)*12-arb(LAUNCH)/S)**2/(2*sig**2)).exp()
    assert lower>required
    return lower

def lens():
    w,pc=gaussian_weights()
    radii,depths=seed_table()
    assert np.all(depths[1:]>=depths[:-1])
    proxies=[noise_limits(ri) for ri in range(4500,4550)]
    stages=[((28,45,53),1150000), ((1040,1431,1769),1000000),
            ((88,105,137),900000), ((4060,4059,5741),600000)]
    for i,(abc,shift) in enumerate(stages):
        prior=stages[:i]
        threshold=504
        required=arb(threshold)/1000
        assert 2*required-1>PRICE
        print("cone tail",i,tails(abc,shift,required),flush=True)

        least=(P**2,None)
        subdivisions=0
        def cover(R,H,ri,aux,level=0):
            nonlocal subdivisions
            xy=observed(R,H,shift,abc)
            m=box_probability(ri,xy,aux,R,shift,abc,radii,depths,w,pc,prior)
            if 1000*m>threshold*P**2:
                return m,(R,H,ri)
            assert level<3,(i,R,H,ri,m)
            subdivisions+=1
            mid=(R+H)//2
            return min(cover(R,mid,ri,aux,level+1),cover(mid,H,ri,aux,level+1))
        for R in range(LAUNCH,12*S,S//RGRID):
            for ri,aux in zip(range(4500,4550),proxies):
                result=cover(R,R+S//RGRID,ri,aux)
                if result[0]<least[0]:
                    least=result
        print("cone finite",i,least,"subdivisions",subdivisions,flush=True)
        assert 1000*least[0]>threshold*P**2


if __name__ == "__main__":
    lens()
