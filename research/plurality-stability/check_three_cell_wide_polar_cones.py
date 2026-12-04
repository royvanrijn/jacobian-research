"""Directed propagation of pure cones with half-angle above 45 degrees."""
from math import isqrt
import numpy as np
from flint import arb, ctx
from check_three_cell_global_polar_chart import endpoints, gaussian_cdf, check_scalar_guards

S=10**6
P=10**8
GRID=192    # Gaussian panel width
EXT=4
RGRID=125   # physical parameter interval, exact since RGRID divides S
RHO=5000
ID=np.arange(-EXT*GRID,EXT*GRID,dtype=np.int64)
Z=np.arange(-EXT*GRID,EXT*GRID+1,dtype=np.int64)

def ceildiv(x,d):
    return -((-x)//d)

def floor_root(x):
    """Integer square root. The floating initializer is checked exactly."""
    y=np.maximum(x,0).astype(np.int64)
    q=np.sqrt(y).astype(np.int64)
    assert np.all(q*q<=y) and np.all(y<(q+1)**2)
    return q

def validate(r0, r1, sig, obs, radius_lower, shift, unit, weights, prefix):
    a,c,den=unit
    sig_lo,sig_hi=sig
    xlo,xhi,ylo,yhi=obs
    sxlo=np.minimum(sig_lo*ID,sig_hi*ID)//GRID + r0*xlo//RHO
    sxhi=ceildiv(np.maximum(sig_lo*(ID+1),sig_hi*(ID+1)),GRID)+ceildiv(r1*xhi,RHO)
    ymeanlo=r0*ylo//RHO
    ymeanhi=ceildiv(r1*yhi,RHO)

    def cut(rad,depth):
        bound = np.minimum(floor_root((rad*S)**2-sxhi**2), (866025*sxlo-depth*S)//500000)
        return np.where((sxlo>=S//4)&(sxhi<=rad*S),bound,-1)

    core=np.maximum(cut(3,5000),cut(4,170000))
    # Both exterior options have the same |t| lower cutoff.  Base purity
    # established in GP1 is available past the selected observation radius.
    prior_upper=(28*sxlo+53*1450000)//45
    new_upper=np.minimum((a*sxlo+den*shift)//c, floor_root(radius_lower**2-sxhi**2))
    new_upper=np.where(sxhi<=radius_lower,new_upper,-1)
    ext=np.maximum(prior_upper,new_upper)
    ext_lo=np.where(sxlo>=4*S,0,floor_root((4*S)**2-sxlo**2)+1)
    ext=np.where(sxlo>=0,ext,-1)

    def mass_in_y(lo,hi):
        # Intersection over the possible affine laws t = mean + sigma*V.
        left=lo-ymeanlo
        right=hi-ymeanhi
        jl=ceildiv(GRID*left,np.where(left>=0,sig_lo,sig_hi))
        jr=GRID*right//np.where(right>=0,sig_hi,sig_lo)
        jl=np.clip(jl,-EXT*GRID,EXT*GRID)+EXT*GRID
        jr=np.clip(jr,-EXT*GRID,EXT*GRID)+EXT*GRID
        return np.maximum(prefix[jr]-prefix[jl],0)

    coremass=np.where(core>=0,mass_in_y(-core,core),0)
    # When ext_lo=0 the two intervals overlap only at the origin.
    extmass=np.where(ext>=ext_lo,mass_in_y(ext_lo,ext)+mass_in_y(-ext,-ext_lo),0)
    assert np.all(coremass+extmass<=P)
    return int(np.sum(weights*(coremass+extmass),dtype=np.int64))

def main():
    check_scalar_guards()
    ctx.prec=128
    cdf=[gaussian_cdf(arb(int(j))/GRID) for j in Z]
    w=np.array([int((P*(bb-aa)).floor().unique_fmpz()) for aa,bb in zip(cdf,cdf[1:])],dtype=np.int64)
    prefix=np.r_[0,np.cumsum(w,dtype=np.int64)]
    assert np.min(w)>=0 and prefix[-1]<=P
    angles=(4060,4059,5741)
    assert angles[0]>angles[1] and angles[0]**2+angles[1]**2==angles[2]**2
    shift=740000
    a,c,den=angles
    ratio=arb(217)/1000
    sig_up=arb(436)/1000
    assert 4*min(a,c)*S>shift*den
    xlo, _, _, yhi = endpoints(4*S,4*S,shift,angles)
    assert 866025*xlo-500000*yhi > 170000*S
    tail=(gaussian_cdf(ratio*shift/S)
        -(1-gaussian_cdf((arb(9)/10)*(arb(min(a,c))/den)*12/sig_up))
        - (-(12*ratio)**2/2).exp()
        - (-((arb(9)/10)*12-4)**2/(2*sig_up**2)).exp())
    assert tail>arb('.53009')
    assert 2*arb('.501')-1 > 16*arb(3)/200000
    least=(P**2,None)
    rstep=S//RGRID
    for R in range(4*S,12*S,rstep):
        obs=endpoints(R,R+rstep,shift,angles)
        for ri in range(4500,4550):
            siglo=isqrt((S//RHO)**2*(RHO**2-(ri+1)**2))
            sighi=isqrt((S//RHO)**2*(RHO**2-ri**2))+1
            q=validate(ri,ri+1,(siglo,sighi),obs,R,shift,angles,w,prefix)
            if q<least[0]:
                least=(q,(R,ri))
    print("wide purity", least,"tail", tail,flush=True)
    assert 1000*least[0] > 501*P**2

if __name__=="__main__":
    main()
