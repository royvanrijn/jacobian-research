"""Cheap .920 continuation scout of the complete .892 exterior price bank."""
import argparse,json,lzma
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh,null_space
from scipy.special import comb,eval_laguerre,gammaln,gammaincc,roots_legendre
from flint import ctx
from check_three_cell_d900_full_0888 import edges, E, reconstruct
from check_three_cell_radial_angular_price_band import energy,subdivide
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows

REC = Path(__file__).with_name("three_cell_d900_exterior_0892.json.xz")
RATE=Q(".920")
PHI=np.asarray(E["direction"],dtype=float)/2**24
CE=1/3


def grid(count,local):
    global_nodes=np.arange(count+1)/count
    center=np.arange(-local,local+1)*.12/local+CE
    I=np.array([(i,j,count-i-j)for i in range(count+1)for j in range(count-i+1)]).T
    J=np.array([(i,j,3*local-i-j)for i in range(2*local+1)
                for j in range(max(0,local-i),min(2*local,3*local-i)+1)]).T
    return np.r_[global_nodes,center],np.column_stack([I,J+count+1])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree",type=int,default=48)
    parser.add_argument("--levels",type=int,default=5)
    parser.add_argument("--width",type=int,default=38)
    parser.add_argument("--quad",type=int,default=4)
    parser.add_argument("--retune",action="store_true")
    parser.add_argument("--output", type=Path)
    args=parser.parse_args()
    N=args.degree
    assert N>=48
    with lzma.open(REC,"rt")as f: old=json.load(f)
    r=float(RATE)
    d=1-r*r
    ctx.prec=300 if N==48 else 560
    rows=sharp_rows(RATE,True)
    _,rad_tail=sharp_gram(rows,RATE,N)
    tail=Q(int((rad_tail.upper()*10**10).ceil().unique_fmpz())+1,10**10)
    lift=float(tail)
    raw=old["raw"]
    cuts=np.asarray(list(map(float, sorted({Q(a)for j in raw for a,_ in j["schedule"]}))))
    tt_edges=-np.log(np.asarray(list(map(float,edges[:-1]))))
    assert np.min(tt_edges)==0
    zcuts=np.unique(np.r_[cuts,list(map(lambda row:float(row[0]),rows)),
         tt_edges,np.arange(0.,14.1,.5)**2,250.])
    u=np.sqrt(zcuts)
    du=np.diff(u)*.5
    gl,gw=roots_legendre(args.quad)
    v=((u[:-1]+u[1:])[:,None]*.5+du[:,None]*gl).ravel()
    t=v*v
    W=(2*du[:,None]*gw).ravel()*v*np.exp(-t)
    row=np.zeros(len(t))
    for lo,hi,c,org in rows:
        mask=(t>=float(lo))&(t<(float(hi) if hi else np.inf))
        row[mask]=float(c)*(v[mask] if org else 1.)
    assert np.min(row)>0
    ii=np.searchsorted(cuts,t,side="right")-1
    ei=np.searchsorted(tt_edges,t,side="right")-1
    Lags=np.stack([eval_laguerre(n,t) for n in range(1,N+1)],axis=1)
    Lags*=r**np.arange(1,N+1)
    # Rounding and Gauss integrals are diagnostic. Candidate raw inputs retain
    # their exact rational fields for a later directed replay.
    phico=np.r_[PHI*(.90/r)**np.arange(1,49),np.zeros(N-48)]
    phi=Lags@phico
    wrow=W/row
    moments0=np.bincount(ii,wrow,minlength=len(cuts))
    moments1=np.stack([wrow[ii==j]@Lags[ii==j]for j in range(len(cuts))])
    moments2=np.stack([Lags[ii==j].T@(wrow[ii==j,None]*Lags[ii==j])
                       for j in range(len(cuts))])
    assert abs(W.sum()-1)<2e-8
    widths,idx=grid(args.width,18)
    Z=widths-CE
    pol=max(x["resolution"][2]for x in raw)
    diag=max(x["resolution"][3]for x in raw)
    ang=max(x["resolution"][4]for x in raw)
    n=np.arange(1,pol+1)
    xi=r*r/d*t
    dens=np.exp(-xi[:,None]+n[None,:]*np.log(2*np.sqrt(xi)[:,None])
              +gammaln(1+n[None,:]/2)-gammaln(1+n[None,:]))*W[:,None]
    cum=gammaincc(1+n[:,None]/2,np.r_[tt_edges,np.inf][None,:]/d)
    gm=-np.diff(cum,axis=1)
    bn=d*(2*r)**n*np.exp(2*gammaln(1+n/2)-gammaln(1+n))
    sm=np.sin(np.arange(1,diag+1)[:,None]*np.pi*widths)
    bs=np.sin(np.arange(1,diag+1)*np.pi*CE)
    seq=[]
    for m in range(1,diag+1):
        ids=np.arange(m-1,pol,2)
        coef=comb(n[ids],(n[ids]-m)//2)/2.**(n[ids]-1)/(m*np.pi)**2
        seq.append((ids,coef))
    def diag_of(U):
        di=np.zeros((len(t),U))
        for m,(ids,coef)in enumerate(seq[:U]):
            subset=ids<U
            di[:,m]=dens[:,ids[subset]]@coef[subset]
        return di@(sm[:U]**2-bs[:U,None]**2)
    DS={a:diag_of(a) for a in {x["resolution"][3]for x in raw}}
    def shell_cost(raw):
        b=np.asarray([float(Q(a))for a,_ in raw["schedule"]])
        c=np.asarray([float(Q(c))for _,c in raw["schedule"]])
        return c[np.searchsorted(b,cuts,side="right")-1]
    I=np.eye(N)
    p2=phico@phico
    axis=phico/np.sqrt(p2)
    null=null_space(phico[None,:])
    def base(c):
        recip=1/(c-lift)
        mean=recip@moments1
        gram=np.einsum("i,ijk->jk",recip,moments2)-np.outer(mean,mean)/(recip@moments0)
        return np.linalg.inv(gram)-I
    def pivot(c,tau):
        gap=base(c)+tau*np.outer(phico,phico)
        return float(eigvalsh(gap,subset_by_index=(0,0))[0])
    def repair_tau(c,tau):
        B=base(c)-.001*I
        H=null.T@B@null
        if eigvalsh(H,subset_by_index=(0,0))[0]<=.00001:
            return None
        a=null.T@B@axis
        lam=max(0,(a@np.linalg.solve(H,a)-axis@B@axis)/p2)
        proposed=max(tau,lam)
        return proposed if proposed<=5 else None
    def mix_schedule(cost,tau):
        vals=(0,.002,.006,.012,.02,.031,.045,.065,.09,.13,.20,.30,.45,.65,.82,.95,.999)
        for u in vals:
            res=cost+(1-cost)*u
            new=repair_tau(res,tau) if args.retune else tau
            if new is None:
                continue
            p=pivot(res,new)
            if p>.0002:
                return res,u,p,new
        return None,None,pivot(cost+(1-cost)*.999,tau),tau
    schedules=[]
    for x in raw:
        schedules.append(mix_schedule(shell_cost(x),float(Q(x["tau"]))))
    print("prepared",len(t),"nodes","radial head",N,"tail",str(tail),"grid",idx.shape[1],
          "direct radial Gram",Counter("original"if o==0 else "repaired"if o is not None else "fails"
                                     for _,o,_,_ in schedules),flush=True)
    passing=[(s[3],s[1]) for s in schedules if s[0] is not None]
    if passing:
        print("tau range",min(x[0] for x in passing),max(x[0] for x in passing),
              "row shift range",min(x[1] for x in passing),max(x[1] for x in passing),flush=True)

    def desc(index,perm=None):
        eta=raw[index]["price"]["eta"]
        order=tuple(sorted(range(3),key=eta.__getitem__))
        if perm:
            a,b=perm
            order=list(order)
            order[a],order[b]=order[b],order[a]
            order=tuple(order)
        return index,order

    def sheet(recipe):
        k,index,*extra=recipe
        if k=="raw":
            return [(1.,desc(index))]
        if k=="swap":
            trans,j=extra
            g=float(Q(j))
            if not g:return [(1.,desc(index))]
            return [(1-g,desc(index)),(g,desc(index,trans))]
        second,weight,*perm=extra
        lam=float(Q(weight))
        pp=perm if perm else (None,None)
        return [(lam,desc(index,pp[0])),(1-lam,desc(second,pp[1]))]

    @cache
    def fields(j,order):
        a=raw[j]
        eta=np.asarray(a["price"]["eta"],dtype=float)[list(order)]/2**24
        bal=np.asarray(a["price"]["balance"],dtype=float)[list(order)]/2**24
        A=np.asarray(
            [[float(Q(v))for v in row]for row in a.get("radial_test",[[0]*3]*(len(edges)-1))])[:,list(order)]
        AC=A[ei]
        B=Lags.T@(W[:,None]*AC)
        bp=(W*phi)@AC
        hp=np.asarray(a["price"]["probes"],dtype=float)[:,:,list(order)]/2**24
        tau=schedules[j][3]
        eta-=2*(tau-float(Q(a["tau"])))*bp
        return tau,eta,bal,AC,B,bp,hp,a["resolution"][2],a["resolution"][3]

    @cache
    def angmain(items):
        cost=0.; lin=np.zeros((len(t),3,len(widths)))
        hp=[fields(j,q)[6]for l,(j,q) in items]
        pn=[fields(j,q)[7]for l,(j,q) in items]
        for m,(ids,coef)in enumerate(seq[:ang]):
            psi=np.zeros((len(ids),len(edges)-1,3))
            for ((l,_),h,ncap)in zip(items,hp,pn,strict=True):
                if m<len(h):
                    psi[ids<ncap]+=l*h[m][None,:,:]
            mass=gm[ids]
            avg=np.einsum("ni,nij->nj",mass,psi)
            minus=np.einsum("ni,nij->nj",mass,psi*psi).sum(axis=1)-np.sum(avg**2,axis=1)
            cost+=(coef*bn[ids])@minus
            # At node t the phase test is constant on its reference panel.
            var=np.einsum("tn,ntj->tj",dens[:,ids]*coef[None,:],psi[:,ei,:]-avg[:,None,:])
            lin-=2*var[:,:,None]*sm[m,None,None,:]
        return cost,lin

    def calculate(recipe):
        items=sheet(recipe)
        if any(schedules[j][0] is None for l,(j,q)in items):
            return None
        coeff,items0=zip(*items)
        ff=[fields(j,q) for j,q in items0]
        tau,eta,bal,g,B,bp=[sum(l*f[k]for l,f in zip(coeff,ff,strict=True)) for k in range(6)]
        # Blend the original *reciprocal* radial rows.
        recip=sum(l/(schedules[j][0]-lift)for l,(j,q) in items)
        c=1/recip+lift
        p=pivot(c,tau)
        repair=0.
        if p<=.0002:
            c,repair,p,new_tau=mix_schedule(c,tau)
            if c is None:
                return None
            eta-=2*(new_tau-tau)*bp
            tau=new_tau
        # Put the mixed radial reference profile at the exact physical D900 head.
        if len(items)==2:
            delta=ff[0][0]-ff[1][0]
            eta+=2*coeff[0]*coeff[1]*delta*(ff[0][5]-ff[1][5])
        C=W*row*(c[ii]-lift)
        Kg=W[:,None]*(Lags@B-tau*phi[:,None]*bp[None,:])
        constant=np.sum(C[:,None]*g*g)-np.sum(B*B)+tau*(bp@bp)
        mom=W[:,None]*(phi[:,None]*eta[None,:]+bal[None,:])+2*(C[:,None]*g-Kg)
        AC,Alin=angmain(tuple(items))
        cost=sum(l*DS[z[-1]]for l,z in zip(coeff,ff,strict=True))+(W*row*c[ii])[:,None]*Z**2
        score=cost[:,None,:]-mom[:,:,None]*Z[None,None,:]+Alin
        Wmax=(score[:,0,idx[0]]+score[:,1,idx[1]]+score[:,2,idx[2]]).max(axis=1)
        vv=constant+AC+Wmax.sum()
        return [float(vv),float(tau),np.sort(eta).tolist(),float(p),float(repair)]

    bank=[]
    used=set()
    candidates=old["recipes"]+ [["raw",i]for i in range(len(raw))]
    hist=Counter()
    for recipe in candidates:
        code=json.dumps(recipe,separators=(",",":"))
        if code in used:continue
        used.add(code)
        score=calculate(recipe)
        hist[(recipe[0],score is not None)]+=1
        if score is not None:
            bank.append((recipe,*score))
        # Uncached shape/support by design: each angular array at this resolution
        # has ≈12 MB of state, so do not accumulate a bank of its evaluations.
        angmain.cache_clear()
    print("bank recipes",dict(hist),"usable",len(bank),flush=True)
    QXY=[(Q(0),Q(0)),(Q(769,2500),Q(769,5000)),(Q(769,2500),Q(2123,10000)),
         (Q(2123,20000),Q(2123,10000))]
    tri=[("0",(QXY[0],QXY[1],QXY[2])),("1",(QXY[0],QXY[2],QXY[3]))]
    for _ in range(args.levels):
        tri=[(path+str(i),X)for path,T in tri for i,X in enumerate(subdivide(T))]
    if bank:
        vv=np.asarray([[c,t,eta[0]-eta[1],eta[1]-eta[2]]for rec,c,t,eta,_,_ in bank])
    else:
        vv=np.asarray([[1.,0.,0.,0.]])
    results=[]
    for p,T in tri:
        e=np.asarray([float(energy(w))for w in T])
        vertices=np.asarray([[1.,a,float(x),float(y)]for a,(x,y) in zip(e,T,strict=True)])
        val=(vv@vertices.T).max(axis=1)
        j=val.argmin()
        best=float(val[j])
        results.append((p,[[str(v)for v in q]for q in T],int(j),best,float(e.max()**.5)))
    bins=Counter(("inside"if norm<=.0259 else "far", "strict"if bound<0 else "open")
                 for _,_,_,bound,norm in results)
    print("numerical polygon",bins, "worst",max(x[3]for x in results),
          "min",min(x[3]for x in results),flush=True)
    for p,T,j,b,n in sorted(results,key=lambda x:-x[3])[:8]:
        print("worst",p,[[float(Q(a))for a in x]for x in T],b,n,bank[j][:2]if bank else (),flush=True)
    for rad in (.02,.04,.08,.14,.21,.28,.40):
        local=[z for z in results if z[-1]<=rad]
        print("norm up to",rad,"tri",len(local),"clear",sum(z[3]<0 for z in local),flush=True)
    out={"rate":str(RATE),"radial_degree":N,"tail":str(tail),"source":REC.name,
         "status":"floating search only","triangles":results,"recipes":bank,
         "schedules":[([float(v)for v in c]if c is not None else None,o,p,tau)
                      for c,o,p,tau in schedules],"cuts":cuts.tolist()}
    if args.output is not None:
        with lzma.open(args.output, "wt") as stream:
            json.dump(out, stream, separators=(",", ":"))
        print(args.output, flush=True)


if __name__=="__main__":
    main()
