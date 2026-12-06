"""Directed exclusion for an affine family of balanced equal-pair width laws."""
from pathlib import Path
from fractions import Fraction as Q
import json
from itertools import combinations
from functools import cache
from flint import arb, ctx
from check_three_cell_equal_pair_aligned import REFINED_INPUT, INPUT, boundary_safe_k
from check_three_cell_radial_angular_prices import enclose as enc

ctx.prec=120
PI=arb.pi()
HALF=arb(1)/2


def family():
    def read(path):
        record=json.loads(path.read_text())
        e=tuple(map(Q,record["survival"]))
        x=tuple(map(Q,record["single_label_mass"]))
        return e,x
    e0,x0=read(REFINED_INPUT)
    e1,x1=read(INPUT)
    grid=tuple(sorted(set(e0+e1),reverse=True))
    def refine(e,x):
        j=0
        spans=[]
        for a,b in zip(grid[:-1],grid[1:],strict=True):
            while a<=e[j+1]:
                j+=1
            assert e[j]>=a>b>=e[j+1]
            spans.append(x[j])
        assert sum((a-b)*z for a,b,z in zip(grid[:-1],grid[1:],spans,strict=True))==Q(1,3)
        return tuple(spans)
    return grid,refine(e0,x0),refine(e1,x1)


def interpolate(x0,x1,u):
    return tuple((1-u)*a+u*b for a,b in zip(x0,x1,strict=True))


@cache
def radial_geometry(survival):
    return tuple((-enc(a).log()).nonnegative_part().sqrt() if a else None for a in survival)


def masses(roots,scale):
    h=[(s**2/scale).gamma_upper(arb(3)/2,regularized=1) for s in roots[:-1]]+[arb(0)]
    return [s-t for s,t in zip(h[:-1],h[1:],strict=True)]


def floor_for_segment(survival,xa,xb,left,right):
    assert all(0<=p<=Q(1,2) for p in xa+xb)
    rho=enc(right)
    delta=1-rho**2
    roots=radial_geometry(survival)
    sbar=delta/(1+2*rho/3)
    mu=masses(roots,sbar)
    total=PI*rho*sbar**3/(2*delta**2)
    lo=[min(a,b) for a,b in zip(xa,xb,strict=True)]
    hi=[max(a,b) for a,b in zip(xa,xb,strict=True)]
    xr=[enc(a).union(enc(b)) for a,b in zip(xa,xb,strict=True)]
    sing=[(z*HALF).sin_pi() for z in xr]
    cosg=[(z*HALF).cos_pi() for z in xr]
    width_cos=[(z.cos_pi(),sg,sg) for z,sg in zip(xr,sing,strict=True)]
    # EP5 on the allocated kernel, for the entire parameter slab.
    U=sum(m*enc(l).sin_pi()/(2*PI) for m,l in zip(mu,lo,strict=True))
    V=sum(m*(enc(l)/2).cos_pi()**2/PI for m,l in zip(mu,lo,strict=True))
    if not 3*U/V > (PI*enc(max(hi))/2).tan():
        return arb(0)
    shared=arb(0)
    pair=arb(0)
    for i,j in combinations(range(len(xr)),2):
        da,db=xa[i]-xa[j],xb[i]-xb[j]
        if da*db<=0:
            continue
        drift=min(abs(da),abs(db))
        f=2*(enc(drift)/4).sin_pi()**2
        multiplier=2*cosg[i]*cosg[j]/PI**2
        gamma=max(arb(0),(multiplier*f).lower())
        allocation=mu[i]*mu[j]*total
        shared+=2*gamma*allocation
        a,b=(j,i) if da>0 else (i,j)
        criterion=3*sing[a]*cosg[b]-sing[b]*cosg[a]
        if criterion < 0:
            piece=1+2*sing[a]*sing[b]-(1+8*sing[a]**2).sqrt()
        elif criterion >= 0:
            piece=f
        else:
            piece=min(f.lower(),(1+2*sing[a]*sing[b]-(1+8*sing[a]**2).sqrt()).lower())
        gp=(piece*multiplier).lower()
        if gp<=0:
            continue
        mask=(hi[i]>0 and hi[j]>0,True,True)
        kk=min(boundary_safe_k(width_cos[i],width_cos[j],mask),(arb(8)/3).upper())
        divisor=1+kk*rho/4
        scale=delta/divisor
        def block(k):
            l=(roots[k]**2/scale).gamma_upper(arb(3)/2,regularized=1)
            if roots[k+1] is not None:
                l-=(roots[k+1]**2/scale).gamma_upper(arb(3)/2,regularized=1)
            return l
        sep=(roots[j]-roots[i+1]).nonnegative_part()
        boost=(kk*rho/(4*delta)*sep**2).exp()
        radial=PI*rho*delta/(2*divisor**3)*block(i)*block(j)*boost-allocation
        pair+=2*gp*max(arb(0),radial.lower())
    transport=enc(left/right*((1-right**2)/(1-left**2))**2)
    return ((shared+pair)*transport).lower()


def second_width_bound(survival,direction,left,right,*,aligned_lower=False):
    """Guard the width chord using the signed arc Hessian."""
    rho=enc(right)
    roots=radial_geometry(survival)
    k=enc(left/(1-left*left))
    measure=[(-(s**2)/(1+rho)).exp() for s in roots[:-1]]+[arb(0)]
    z=[(v-u)*(1+rho) for v,u in zip(measure[:-1],measure[1:],strict=True)]
    bound=arb(0)
    if aligned_lower:
        bound+=sum(m*m*enc(4*h*h) for m,h in zip(z,direction,strict=True))
    for i,j in combinations(range(len(z)),2):
        velocity=direction[i]+direction[j] if aligned_lower else direction[i]-direction[j]
        if not velocity:
            continue
        sep=(roots[j]-roots[i+1]).nonnegative_part()
        bound+=2*z[i]*z[j]*(-k*sep**2).exp()*enc(velocity**2)
    return (3*bound/(4*(1-rho**2))).upper()


def noise(rate):
    r=enc(rate)
    return (1-r**2).sqrt()/r


def rate_curvature(left,right,survival,x0,x1):
    """Upper curvature of u(S_r(T)-S_r(aligned)), for a whole width segment."""
    lo,hi=noise(right),noise(left)
    horizon=3*right**2/(1-right**2)
    max_degree=horizon.numerator//horizon.denominator+1
    assert max_degree*lo**2>3
    adverse=arb(0)
    subdivisions=32
    for i in range(subdivisions):
        u=(lo+(hi-lo)*i/subdivisions).union(lo+(hi-lo)*(i+1)/subdivisions)
        for n in range(1,max_degree+1):
            value=n*u*(1+u**2)**(-arb(n)/2-2)*(3-(n-1)*u**2)
            adverse=max(adverse,value.upper())
    nu=tuple(a-b for a,b in zip(survival[:-1],survival[1:],strict=True))
    l1=max(sum(2*abs(p-Q(1,3))*m for p,m in zip(vals,nu,strict=True))
           for vals in (x0,x1))
    l2=max(sum(Q(3,2)*(p-Q(1,3))**2*m for p,m in zip(vals,nu,strict=True))
           for vals in (x0,x1))
    phi0=1/(2*PI).sqrt()
    def monomial_cap(n,exponent):
        return (n/(2*arb(1).exp()*exponent))**(arb(n)/2)
    spectator=(PI*arb(3).sqrt()/lo*(
        phi0*(monomial_cap(5,arb(3)/8)+3*monomial_cap(3,arb(3)/8))
        +2*phi0**2*(monomial_cap(2,arb(1)/2)+monomial_cap(4,arb(1)/2))
    )).upper()
    return (adverse*enc(l1)+spectator*enc(l2)).upper()


POOL_INPUT={}


def polar_task(pair):
    from check_three_cell_aligned_gain_upper_995 import aligned_head
    ctx.prec=120
    i,rate=pair
    survival,widths=POOL_INPUT["survival"],POOL_INPUT["widths"]
    head,tail=aligned_head(enc(rate),1050,112,survival,widths[i])
    return (i,rate),tuple(map(int,(head+tail).upper().man_exp())),tuple(map(int,head.lower().man_exp()))


def angular_task(args):
    ctx.prec=120
    j,lo,hi=args
    survival,widths=POOL_INPUT["survival"],POOL_INPUT["widths"]
    ans=floor_for_segment(survival,widths[j],widths[j+1],lo,hi)
    return (j,lo,hi),tuple(map(int,ans.man_exp()))


def edge_angular_task(args):
    ctx.prec=120
    i,j,lo,hi=args
    survival,widths=POOL_INPUT["survival"],POOL_INPUT["widths"]
    ans=floor_for_segment(survival,widths[i],widths[j],lo,hi)
    return args,tuple(map(int,ans.man_exp()))


def edge_diagnosis(survival,x0,x1,jobs):
    """Report the finite endpoint comparisons at .9825."""
    from multiprocessing import Pool
    near=Q(".9825")
    cases=((Q(".980"),8),(Q(".98125"),8),(Q(".98125"),16),(near,16))
    widths=tuple(interpolate(x0,x1,Q(j,16)) for j in range(17))
    direction=tuple(y-x for x,y in zip(x0,x1,strict=True))
    tasks=[(j*16//n,(j+1)*16//n,left,near) for left,n in cases for j in range(n)]
    POOL_INPUT.update(survival=survival,widths=widths)
    with Pool(jobs) as pool:
        polar={j:arb(upper) for (j,_),upper,_ in pool.imap_unordered(
            polar_task,((j,near) for j in range(17)))}
        angular={key:arb(val) for key,val in pool.imap_unordered(edge_angular_task,tasks)}
    print("aligned upper endpoints",min(polar.values()),max(polar.values()),flush=True)
    for left,n in cases:
        debit=second_width_bound(survival,direction,left,near)/(8*n*n)
        arr=[]
        for j in range(n):
            a,b=j*16//n,(j+1)*16//n
            arr.append((angular[a,b,left,near]-max(polar[a],polar[b])-debit).lower())
        print(left,near,n,"minimum endpoint reserve",min(arr),flush=True)
        if left==near:
            assert min(arr)>enc(Q("9.30e-7"))



def main():
    import argparse
    from multiprocessing import Pool
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jobs",type=int,default=6)
    cli.add_argument("--edge-9825",action="store_true",help="verify the .9825 endpoint diagnosis")
    args=cli.parse_args()
    survival,x0,x1=family()
    assert len(x0)==140 and all(0<=p<=Q(1,2) for p in x0+x1)
    assert args.jobs>0
    variation=2*sum(
        (a-b)*abs(v-u) for a,b,u,v in zip(survival[:-1],survival[1:],x0,x1,strict=True)
    )
    assert Q(".00329")<variation<Q(".00330")
    if args.edge_9825:
        edge_diagnosis(survival,x0,x1,args.jobs)
        return
    slabs=8
    widths=tuple(interpolate(x0,x1,Q(j,slabs)) for j in range(slabs+1))
    cut=tuple(map(Q,(".95",".96",".97",".975",".9775",".98")))
    segments=list(zip(cut,cut[1:],strict=False))
    schedule=(16,16,8,8,16)
    rates={band:tuple(lo+(hi-lo)*i/schedule[k] for i in range(schedule[k]+1))
           for k,band in enumerate(segments) for lo,hi in (band,)}
    all_rates=sorted({r for rr in rates.values() for r in rr})
    tasks=[(j,r) for j in range(slabs+1) for r in all_rates]
    phasetasks=[(j,l,u) for j in range(slabs) for l,u in segments]
    POOL_INPUT.update(survival=survival,widths=widths)
    with Pool(args.jobs) as pool:
        polar,polar_lower={},{}
        for pair,value,lower in pool.imap_unordered(polar_task,tasks,chunksize=1):
            polar[pair]=arb(value)
            polar_lower[pair]=arb(lower)
            if len(polar)%80==0:
                print("polar endpoints",len(polar),"of",len(tasks),flush=True)
        angular={key:arb(val) for key,val in pool.imap_unordered(angular_task,phasetasks)}
    direction=tuple(y-x for x,y in zip(x0,x1,strict=True))
    smallest=arb(1)
    for l,u in segments:
        rs=rates[(l,u)]
        width_debit=second_width_bound(survival,direction,l,u)/(8*slabs**2)
        boxmin=arb(1)
        for j in range(slabs):
            gamma=angular[j,l,u]
            B=rate_curvature(l,u,survival,widths[j],widths[j+1])
            node={r:(noise(r)*(gamma-max(polar[j,r],polar[j+1,r])-width_debit)).lower()
                 for r in rs}
            smallest_u=min((min(node[a],node[b])-B*(noise(a)-noise(b))**2/8).lower()
                           for a,b in zip(rs,rs[1:]))
            deficit=(smallest_u/noise(l)).lower()
            boxmin=min(boxmin,deficit)
            print(l,u,"width segment",j,"angular floor",gamma,"width debit",width_debit.upper(),
                  "rate curvature",B,"ordinary deficit lower",deficit,flush=True)
        smallest=min(smallest,boxmin)
    print("full family deficit lower",smallest,"radial L1 diameter",enc(variation),flush=True)
    assert smallest>enc(Q("1.45e-7"))
    top=cut[-1]
    width_lower_debit=second_width_bound(survival,direction,top,top,aligned_lower=True)/(8*slabs**2)
    family_excess=min(polar_lower[j,top] for j in range(slabs+1))-width_lower_debit
    print("minimum aligned excess at",top,family_excess.lower(),flush=True)
    assert family_excess>enc(Q("3.94e-6"))


if __name__=="__main__":
    main()
