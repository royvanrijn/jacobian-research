"""Directed full-kernel exclusion on a two-dimensional equal-pair family."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path
import argparse
import json

from flint import arb,ctx
from check_three_cell_aligned_gain_upper_995 import aligned_head
from check_three_cell_equal_pair_aligned import REFINED_INPUT,INPUT,boundary_safe_k
from check_three_cell_radial_angular_prices import enclose as enc
from check_three_cell_angular_profile_family import noise,rate_curvature,radial_geometry

ctx.prec=120
PI=arb.pi()
THIRD=Path(__file__).with_name("three_cell_signed_two_mode_no_go_995.json")
GX=(Q(0),Q(1,2),Q(1))
GY=(Q(0),Q(1,24),Q(1,12),Q(1,8),Q(1,6),Q(1,4),Q(1,3),Q(1,2),Q(2,3),Q(5,6),Q(1))
RATES=tuple(map(Q,(".97875",".980",".98125",".9825")))
DATA={}


def law(path):
    d=json.loads(path.read_text())
    e=tuple(map(Q,d["survival"]))
    x=tuple(map(Q,d["single_label_mass"]))
    assert len(e)==len(x)+1 and e[0]==1 and e[-1]==0
    assert all(a>b for a,b in zip(e[:-1],e[1:],strict=True))
    assert all(0<=w<=Q(9,25) for w in x)
    return e,x


def triangle():
    laws=tuple(map(law,(REFINED_INPUT,INPUT,THIRD)))
    grid=tuple(sorted({t for e,x in laws for t in e},reverse=True))
    assert grid[0]==1 and grid[-1]==0
    profiles=[]
    for e,x in laws:
        j=0;q=[]
        for a,b in zip(grid[:-1],grid[1:],strict=True):
            while a<=e[j+1]:
                j+=1
            assert e[j]>=a>b>=e[j+1]
            q.append(x[j])
        assert sum((a-b)*z for a,b,z in zip(grid[:-1],grid[1:],q,strict=True))==Q(1,3)
        profiles.append(tuple(q))
    assert len(grid)==288
    x,y,z=profiles
    h=[(q-p,r-p) for p,q,r in zip(x,y,z,strict=True)]
    v=next(t for t in h if t!=(0,0))
    assert any(v[0]*t[1]-v[1]*t[0] for t in h)
    width_distance=2*sum((a-b)*abs(p-r) for a,b,p,r in zip(grid[:-1],grid[1:],x,z,strict=True))
    assert Q(".03307")<width_distance<Q(".03308")
    return grid,tuple(profiles)


def params(u,v):
    return u*(1-v),v


def width(params_,profiles):
    a,b=params_
    x,y,z=profiles
    return tuple((1-a-b)*p+a*q+b*r for p,q,r in zip(x,y,z,strict=True))


@cache
def cosp(q):
    if q==Q(1,2):
        return arb(0)
    return enc(q).cos_pi()


@cache
def sinp(q):
    if q==0:
        return arb(0)
    return enc(q).sin_pi()


@dataclass
class Geometry:
    roots: tuple
    low: arb
    high: arb

    def __post_init__(self):
        self.ts=[r*r if r is not None else None for r in self.roots]
        self.d0=1-self.low**2
        self.d1=1-self.high**2

    def mass(self,i,k):
        lo=(-k*self.ts[i]).exp()
        if self.ts[i+1] is not None:
            lo-=(-k*self.ts[i+1]).exp()
        return lo/k

    def sep(self,i,j):
        if i==j:
            return arb(0)
        return (self.roots[j]-self.roots[i+1]).nonnegative_part()

    def kweight(self,i,j,z,upper):
        """One-sided radial kernel integral, valid on the complete rate band."""
        # The integral increases with z, so use an exact one-sided endpoint.
        z=min(arb(1),z.upper()) if upper else max(arb(-1),z.lower())
        l,u=self.low,self.high
        s=self.sep(i,j)
        q0=(1-l*z)/self.d0
        q1=(1-u*z)/self.d1
        if upper:
            if 2*l-z*(1+l*l)>=0:
                q=q0.lower()
            elif 2*u-z*(1+u*u)<=0:
                q=q1.lower()
            else:
                q=((1+(1-z*z).sqrt())/2).lower()
            if z>=0:
                return (self.mass(i,q)*self.mass(j,q)*(-l*z*s*s/self.d0).exp()/self.d1).upper()
            # This branch is unnecessary for the width differences in the checker.
            return (self.mass(i,1/self.d0)*self.mass(j,1/self.d0)/self.d1).upper()
        q=max(q0.upper(),q1.upper())
        if z>0:
            end=self.roots[j+1]
            if end is None:
                return arb(0)
            h=end-self.roots[i]
            return (self.mass(i,q)*self.mass(j,q)*(-u*z*h*h/self.d1).exp()/self.d0).lower()
        return (self.mass(i,q)*self.mass(j,q)*(-l*z*s*s/self.d0).exp()/self.d0).lower()


def matrix_add(M,coefficient,h):
    M[0]+=coefficient*h[0]*h[0]
    M[1]+=coefficient*h[0]*h[1]
    M[2]+=coefficient*h[1]*h[1]


def matrix_entry(M,w,z):
    return M[0]*enc(w[0]*z[0])+M[1]*enc(w[0]*z[1]+w[1]*z[0])+M[2]*enc(w[1]*z[1])


def product_width_debit(M,zs):
    e,f,g,h=zs
    diff=lambda a,b:tuple(u-v for u,v in zip(a,b,strict=True))
    H0=diff(f,e);H1=diff(h,g);V0=diff(g,e);V1=diff(h,f)
    horizontal=max(arb(0),matrix_entry(M,H0,H0).upper(),matrix_entry(M,H1,H1).upper())
    vertical=max(arb(0),matrix_entry(M,V0,V0).upper(),matrix_entry(M,V1,V1).upper(),
                         matrix_entry(M,V0,V1).upper())
    return ((horizontal+vertical)/8).upper()


def cell_guard(box):
    ctx.prec=120
    i,j,left,right=box
    roots=DATA["roots"]
    directions=DATA["directions"]
    needed=((i,j),(i+1,j),(i,j+1),(i+1,j+1))
    V=[DATA["widths"][z] for z in needed]
    U=[DATA["params"][z] for z in needed]
    n=len(roots)-1
    lower=[min(row[k] for row in V) for k in range(n)]
    upper=[max(row[k] for row in V) for k in range(n)]
    width_box=[enc(x).union(enc(y)) for x,y in zip(lower,upper,strict=True)]
    phase1=lambda k:(PI*width_box[k]).cos()
    phase2=lambda k:(PI*width_box[k]/2).sin()
    trig=[(phase1(k),phase2(k),phase2(k)) for k in range(n)]
    radius=Geometry(roots,enc(left),enc(right))
    d=radius.d1
    geometry=PI*radius.high*d/2
    transfer=enc(left/right*((1-right**2)/(1-left**2))**2)
    nn=sum(q is not None and q*q<=10*d for q in roots[1:])
    tails=[(q*q/d).gamma_upper(arb(3)/2,regularized=1) for q in roots[:nn+1]]
    mass=[a-b for a,b in zip(tails[:-1],tails[1:],strict=True)]
    betas=[[cosp(x/2)/PI for x in z] for z in V]
    mU=[sinp(x)/(2*PI) for x in lower]
    mV=[cosp(x/2)**2/PI for x in lower]
    L=[arb(0) for _ in V]
    gate1=[arb(0) for _ in mass]
    gate2=[arb(0) for _ in mass]
    M=[arb(0),arb(0),arb(0)]
    for k in range(n):
        hk=directions[k]
        cap1=radius.kweight(k,k,cosp(2*upper[k]),False)
        cap2=radius.kweight(k,k,cosp(1-lower[k]),False)
        matrix_add(M,-2*cap1-cap2,hk)
        for l in range(k+1,n):
            hl=directions[l]
            diff=tuple(v-u for u,v in zip(hk,hl,strict=True))
            sig=tuple(v+u for u,v in zip(hk,hl,strict=True))
            drift=[z[k]-z[l] for z in V]
            dw=min(abs(v) for v in drift) if min(drift)>0 or max(drift)<0 else Q(0)
            sums=[z[k]+z[l] for z in V]
            neg1=radius.kweight(k,l,cosp(dw),True)
            neg2=radius.kweight(k,l,cosp(dw/2),True)
            pos1=radius.kweight(k,l,cosp(max(sums)),False)
            pos2=radius.kweight(k,l,cosp(1-min(sums)/2),False)
            matrix_add(M,neg1+neg2/2,diff)
            matrix_add(M,-pos1-pos2/2,sig)
            if l>=nn:
                continue
            active=(upper[k]>0 and upper[l]>0,True,True)
            kk=min(boundary_safe_k(trig[k],trig[l],active),(arb(8)/3).upper())
            w=(-radius.high*kk*roots[k+1]*roots[l+1]/(2*d)).exp().lower()
            gate1[k]+=w*mass[l]*mU[l];gate1[l]+=w*mass[k]*mU[k]
            gate2[k]+=w*mass[l]*mV[l];gate2[l]+=w*mass[k]*mV[k]
            kw=transfer*geometry*mass[k]*mass[l]*w
            matrix_add(M,3*kw,diff)
            for a,x in enumerate(V):
                L[a]+=8*kw*betas[a][k]*betas[a][l]*sinp((x[k]-x[l])/4)**2
    gate=min((3*gate1[k]/gate2[k]-angle(upper[k]).tan()).lower()
             for k in range(nn) if upper[k]>0)
    assert gate>0,(box,gate)
    debit=product_width_debit(M,U)
    def serial(a):
        return tuple(map(int,a.man_exp()))
    return box,tuple(serial(a.lower()) for a in L),serial(debit),serial(gate)


def angle(x):
    return PI*enc(x)/2


def polar_task(job):
    ctx.prec=120
    ij,rate=job
    x=DATA["widths"][ij]
    head,tail=aligned_head(enc(rate),1120,112,DATA["survival"],x)
    return job,tuple(map(int,(head+tail).upper().man_exp())),tuple(map(int,head.lower().man_exp()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=6)
    args=parser.parse_args()
    assert args.jobs>0
    survival,profiles=triangle()
    cap_cos=cosp(Q(9,25))
    assert (1+1/cap_cos-cap_cos)/2<arb(3)/2
    params_table={(i,j):params(x,y) for i,x in enumerate(GX) for j,y in enumerate(GY)}
    laws={ij:width(x,profiles) for ij,x in params_table.items()}
    roots=radial_geometry(survival)
    directions=[tuple(enc(b-a) for b in (p,q)) for a,p,q in zip(*profiles,strict=True)]
    DATA.update(widths=laws,params=params_table,roots=roots,directions=directions,survival=survival)
    bands=tuple(zip(RATES[:-1],RATES[1:],strict=True))
    cells=[(i,j) for i in range(len(GX)-1) for j in range(len(GY)-1)]
    rates={band:tuple(l+(u-l)*k/8 for k in range(9)) for band in bands for l,u in (band,)}
    required={(i+a,j+b) for i,j in cells for a in (0,1) for b in (0,1)}
    # The upper v edge is one vertex in the physical profile space.
    unique={(i,j):(0,j) if j==len(GY)-1 else (i,j) for i,j in required}
    rate_nodes={r for vv in rates.values() for r in vv}
    pjobs=[(ij,r) for ij in sorted(set(unique.values())) for r in sorted(rate_nodes)]
    ajobs=[(i,j,l,u) for i,j in cells for l,u in bands]
    with Pool(args.jobs) as pool:
        polar,polar_lower={},{}
        for key,val,val_lower in pool.imap_unordered(polar_task,pjobs):
            polar[key]=arb(val)
            polar_lower[key]=arb(val_lower)
            if len(polar)%90==0:
                print("polar endpoint heads",len(polar),"of",len(pjobs),flush=True)
        low_bound=arb(1)
        for (i,j,l,u),raw_L,raw_def,raw_g in pool.imap_unordered(cell_guard,ajobs):
            L=tuple(map(arb,raw_L))
            debit=arb(raw_def);gate=arb(raw_g)
            needed=((i,j),(i+1,j),(i,j+1),(i+1,j+1))
            C=max(rate_curvature(l,u,survival,laws[ij],laws[ij]) for ij in needed)
            nodes=rates[l,u]
            V={}
            for r in nodes:
                vertex_deficit=min((L[k]-polar[unique[ij],r]).lower() for k,ij in enumerate(needed))
                V[r]=(noise(r)*(vertex_deficit-debit)).lower()
            edge=min((min(V[r],V[s])-C*(noise(r)-noise(s))**2/8).lower()
                     for r,s in zip(nodes[:-1],nodes[1:],strict=True))
            delta0=(edge/noise(l)).lower()
            low_bound=min(low_bound,delta0)
            print(i,j,l,u,"signed-width debit",debit,"EP5 reserve",gate,"deficit",delta0,flush=True)
    print("minimum ordinary deficit",low_bound,flush=True)
    assert low_bound>enc(Q("3.69e-7"))
    vertices=((0,0),(len(GX)-1,0),(0,len(GY)-1))
    aligned_min=min(polar_lower[ij,RATES[-1]] for ij in vertices)
    print("minimum aligned excess at the three vertices",aligned_min,flush=True)
    assert aligned_min>enc(Q("5.01e-6"))


if __name__=="__main__":
    main()
