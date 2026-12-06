"""Directed signed radial comparison controlled by the Gaussian center scores."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from math import comb,factorial
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_aligned_pair import gram,energy,tail,lower_rows
from check_three_cell_radial_angular_prices import enclose,moments,positive_pivots

LEFT=Q(".892")
RIGHT=Q(".928")
STEP=Q(".004")
CAP=Q(".983")
PENALTY=Q("4")
N,M=56,62


def probe(r):
    r=enclose(r)
    d=1-r*r
    return d,r*r/d


def integral(rows,expo,k):
    total=arb(0)
    for left,right,val,near_origin in rows:
        exponent_degree=arb(k+1)-(arb(1)/2 if near_origin else 0)
        lower=enclose(left)*expo
        upper=enclose(right)*expo if right is not None else None
        value=lower.gamma_upper(exponent_degree)
        if upper is not None:
            value-=upper.gamma_upper(exponent_degree)
        total+=value/(val*expo**exponent_degree)
    return total


def weighted_cross_gram(low,upper,anchor):
    rows=list(lower_rows(low,4))
    d,k=probe(anchor)
    pow0=[arb(0) for _ in range(2*N+1)]
    pow1=[arb(0) for _ in range(2*N+1)]
    for left,right,c,near_origin in rows:
        shift=int(not near_origin)
        a=enclose(left).sqrt()
        b=enclose(right).sqrt() if right is not None else None
        m0=moments(arb(1),a,b,2*N+shift)
        m1=moments(1+k,a,b,2*N+shift)
        for j in range(len(pow0)):
            pow0[j]+=m0[j+shift]/c
            pow1[j]+=m1[j+shift]/c
    factor=(enclose(PENALTY)/d).sqrt()
    centered_tilt=[(v-pow1[0]*w/pow0[0])*factor for v,w in zip(pow1,pow0,strict=True)]
    H=integral(rows,1+2*k,0)*factor**2-pow1[0]**2*factor**2/pow0[0]
    assert H>0
    r=enclose(upper)
    K=[
        sum(r**j*arb((-1)**m*comb(j,m))/factorial(m)*centered_tilt[2*m]
            for m in range(j+1))
        for j in range(1,N+1)
    ]
    K.extend(
        sum(r**j*r.sqrt()*arb((-1)**m*comb(j+1,m+1))/factorial(m)*centered_tilt[2*m+1]
            for m in range(j+1)) for j in range(N)
    )
    return rows,arb_mat([[v] for v in K]),H


def tilt_drift(rows,lo,hi):
    dL,kL=probe(lo)
    dH,_=probe(hi)
    p=[integral(rows,1+2*kL,k) for k in range(3)]
    uncentered=(p[0]-4*p[1]/dL+4*p[2]/dL**2).sqrt()
    derivative=(uncentered+2*(1/dH-1/dL)*p[2].sqrt())*enclose(hi)/(dH*dH.sqrt())
    return (enclose((hi-lo)/2)*derivative).upper()


def positive_factor(P):
    factor=arb_mat(2*N,2*N)
    for off in (0,N):
        for i in range(off,off+N):
            for j in range(off,i+1):
                value=P[i,j]-sum(factor[i,a]*factor[j,a] for a in range(off,j))
                if i==j:
                    assert value>0,(i,value)
                    factor[i,j]=value.sqrt()
                else:
                    factor[i,j]=value/factor[j,j]
    return factor


def verify(pair):
    ctx.prec=950
    low,high=pair
    anchor=(low+high)/2
    G,tail_factor=gram(low,high,N,4,"reciprocal")
    P=energy(low,high,N,M)
    rows,cross,H=weighted_cross_gram(low,high,anchor)
    charge=tail(high,N,M,tail_factor)
    k=enclose(CAP)-charge.upper()
    assert k>0 and k+H>0
    L=positive_factor(P)
    Gram=L.transpose()*G*L
    V=L.transpose()*cross
    Id=arb_mat([[int(i==j) for j in range(2*N)] for i in range(2*N)])
    try:
        pivot=positive_pivots(k*Id-Gram+V*V.transpose()/(k+H))
    except AssertionError as failed:
        raise AssertionError(str((pair,failed))) from None
    diff=tilt_drift(rows,low,high)
    allowed=((1-enclose(CAP))/enclose(PENALTY)).sqrt()-diff
    certified=Q(".045") if high<=Q(".920") else Q(".043")
    assert allowed>enclose(certified),(low,high,allowed)
    return float(pivot),float(diff),float(allowed.lower()),float(charge.upper())


def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--step",type=Q,default=STEP)
    parser.add_argument("--right",type=Q,default=RIGHT)
    args=parser.parse_args()
    count=(args.right-LEFT)/args.step
    assert count.denominator==1 and count>0
    slabs=[(LEFT+j*args.step,LEFT+(j+1)*args.step) for j in range(count.numerator)]
    if args.workers==1:
        series=list(map(verify,slabs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            series=list(pool.map(verify,slabs))
    print("full unrestricted-width AP4 pressure path",LEFT,args.right,
          "slabs",len(series),"operator cap",CAP,"frozen tilt penalty",PENALTY,"min pivot",min(v[0] for v in series),
          "max tilt variation",max(v[1] for v in series),"min pressure coefficient",min(v[2] for v in series),
          "max tail",max(v[3] for v in series),flush=True)

if __name__=="__main__":
    main()
