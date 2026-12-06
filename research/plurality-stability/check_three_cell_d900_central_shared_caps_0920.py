"""Replay the two complete .920 central caps without solving any LP."""

import argparse
from fractions import Fraction as Q
import json
import lzma
from itertools import permutations
from math import factorial
from pathlib import Path
from time import perf_counter

from flint import arb,ctx
from check_three_cell_d900_angular_rank_one_0920 import ROOT as F,angular_row_mass
from check_three_cell_d900_central_transport_0920 import tree,cost
from check_three_cell_d900_joint_moment_0920 import R,directions
from check_three_cell_d900_positive_corridor_0920 import common_steps,radial_difference
from check_three_cell_d900_positive_ray_high_0920 import inverse
from check_three_cell_d900_positive_upper_right_0920 import law_head
from check_three_cell_d900_two_phase_west_head_0920 import (
    JointSupport,parse,verify_geometry,verify_quadratic,
)
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


D=2**28
SUPPORT_D=2**34
N=10
E=tuple(tuple(Q(int(i==j))for j in range(N))for i in range(N))
Dround=2**24
target=Q(".00023")

def dot(v,u):
    return sum(a*b for a,b in zip(v,u,strict=True))

def mat(v,M):
    return tuple(dot(v,c) for c in zip(*M,strict=True))

def neg(v):
    return tuple(-a for a in v)

def qread(f):
    return json.loads(f.read_text())



def scope(name):
    def row(j,s,k):
        return tuple(s*a for a in E[j]),Q(k)
    common=(row(0,1,".201"),row(0,-1,"-.172"),row(1,1,".196"),row(1,-1,"-.166"),
            row(2,-1,"0"),row(3,1,".255"))
    if name=="west.019":
        return common+(row(2,1,".019"),)
    if name=="low.078":
        direction=add(E[2],tuple(Q(".64")*b for b in E[3]))
        return common+(row(3,1,".080"),(direction,Q(".078")))
    assert name=="high.065"
    direction=add(E[2],tuple(-Q("1.2")*b for b in E[3]))
    return common+(row(3,-1,"-.23"),(direction,Q(".065")-Q("1.2")*Q(".23")))


def prices(T,diag,M,gram,additional=(),half_grams=()):
    Ti=inverse(T)
    tab={}
    for k in ("west","top","apex"):
        state=qread(F/f"three_cell_d900_two_phase_{k}_head_0920.json")
        p=qread(F/f"three_cell_d900_two_phase_{k}_price_0920.json")
        T0,d0,l,e,M0=verify_quadratic(state,p)
        assert T0==T and diag==d0 and M0==M
        tab[k]=(l,Q(p["intercept"])+e)
    base_price=p
    for name,packet in additional:
        assert tuple(packet["resolution"][2:])==tuple(base_price["resolution"][2:])
        assert name not in tab
        for key in ("rate","c","theta","tail","alpha","diagonal_order","modes"):
            assert packet[key]==base_price[key]
        eta=packet["price"]["eta"]
        assert len(eta)==2 and all(len(row)==3 for row in eta)
        ell=tuple(Q(a-b,2**24)for row in eta for a,b in zip(row[:-1],row[1:],strict=True))
        phase=packet["phase_price"]
        assert len(phase)==2 and all(len(row)==3 for row in phase)
        ell+=tuple(Q(a,2**24)*(lo+hi)/2
                   for row,(lo,hi) in zip(phase,M,strict=True)for a in row)
        error=sum(abs(Q(a,2**24))*(hi-lo)
                  for row,(lo,hi) in zip(phase,M,strict=True)for a in row)
        tab[name]=(ell,Q(packet["intercept"])+error)
    for a,b,g in gram:
        l0,c0=tab[a]
        l1,c1=tab[b]
        for j in range(1,8):
            w=Q(j,8)
            tab[f"{a}-{b}-{j}"]=(tuple(w*u+(1-w)*v for u,v in zip(l0,l1,strict=True)),
                                 w*c0+(1-w)*c1-w*(1-w)*Q(g))
    for a,b,g in half_grams:
        l0,c0=tab[a]
        l1,c1=tab[b]
        assert Q(g)>0
        tab[f"{a}-{b}-half"]=(tuple((u+v)/2 for u,v in zip(l0,l1,strict=True)),
                               (c0+c1)/2-Q(g)/4)
    result=[]
    B=((Q(1),Q(0)),(Q(-1),Q(1)),(Q(0),Q(-1)))
    for k,(ell,c) in tab.items():
        for perm in permutations(range(3)):
            R=(B[perm[0]],neg(B[perm[2]]))
            phase=tuple(ell[j+perm.index(i)]for j in range(4,N,3)for i in range(3))
            lin=mat(ell[:2],R)+mat(ell[2:4],R)+phase
            result.append((k+"".join(map(str,perm)),mat(lin,Ti),c))
    return result


def affine_box(u,l,h):
    return sum(max(a*x,a*y) for a,x,y in zip(u,l,h,strict=True))
def qsecant(diag,l,u):
    return tuple(d*(a+b)for d,a,b in zip(diag,l,u,strict=True)),-sum(d*a*b for d,a,b in zip(diag,l,u,strict=True))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def upper(f,den=2**36):
    z=Q(int((f.upper()*den).ceil().unique_fmpz())+1,den)
    assert f<enclose(z)
    return z


def bank(regions,width=36,radial=92,support=None):
    ctx.prec=300
    clock=perf_counter()
    planes={}
    first=None
    for area in regions:
        j=json.loads((F/f"three_cell_d900_two_phase_{area}_head_0920.json").read_text())
        p=json.loads((F/f"three_cell_d900_two_phase_{area}_price_0920.json").read_text())
        assert j["region"]==area
        base=verify_geometry(j)
        T,d,ell,err,M=verify_quadratic(j,p)
        if support is None:
            support=JointSupport(width,radial,186,M)
        root=tuple(map(parse,j["verified_root"]))
        if first is None: first=(T,d,M)
        else: assert first==(T,d,M)
        Tinv=inverse(T)
        nodes=tree(j,*root)
        def add(a,q,G):
            xi=parse(q["balance_multipliers"])
            v=list(a)
            for i,k in q["ineq_multipliers"]:
                assert k>0 and 0<=i<len(G)
                u,t=G[i]
                v=[x-Q(k,SUPPORT_D)*y for x,y in zip(v,u,strict=True)]
            key=tuple(v)
            b=upper(support.upper(v,xi))
            if key not in planes or b<planes[key][0]:
                z=tuple(sum(v[i]*Tinv[i][j]for i in range(10))for j in range(10))
                planes[key]=(b,xi,z)
        for k,rec in enumerate(j["axis_receipts"]):
            for direction,v in zip((-1,1),rec,strict=True):
                a=tuple(direction*t for t in T[k])
                assert parse(v["direction"])==a
                add(a,v,base)
        for r in j["frontier"]:
            l,u=nodes[r["id"]]
            direction,_=cost(T,d,l,u,ell)
            G=base+tuple(zip(T,u,strict=True))+tuple((tuple(-e for e in a),-b)
                                                 for a,b in zip(T,l,strict=True))
            add(direction,r["query"],G)
        print(area,"plane count",len(planes),"time",perf_counter()-clock,flush=True)
    T,d,M=first
    return {"T":[list(map(str,k))for k in T],"d":list(map(str,d)),
            "M":[list(map(str,k))for k in M],"width":width,"radial":radial,
            "planes":[dict(original=list(map(str,k)),hi=str(b),xi=list(map(str,m)),z=list(map(str,z)))
                      for k,(b,m,z)in planes.items()]}


def angular_difference(p,q,limit=186,degrees=18):
    edges0,edges1=(tuple(map(Q,d["edges"]))for d in (p,q))
    edges=tuple(sorted(set(edges0+edges1),reverse=True))
    d=1-R*R
    times=[-enclose(e).log()/enclose(d)for e in edges[:-1]]
    moments=[]
    for n in range(1,limit+1):
        a=1+arb(n)/2
        g=a.gamma()
        endpoints=[t.gamma_upper(a)/g for t in times]+[arb(0)]
        weights=[x-y for x,y in zip(endpoints[:-1],endpoints[1:],strict=True)]
        moments.append((weights,2*enclose(d*R**n)*g*g))
    totals=[]
    for m in range(1,degrees+1):
        a0,a1=(tuple(tuple(Q(x,SCALE)for x in row)for row in d["price"]["probes"][m-1])for d in (p,q))
        e,u=common_steps(edges0,edges1,a0,a1)
        assert e==edges
        sq=[enclose(sum(q*q for q in v))for v in u]
        u=tuple(tuple(map(enclose,v))for v in u)
        col=tuple(zip(*u,strict=True))
        row_mass=[arb(0)for _ in u]
        energy=arb(0)
        scale=1/(m*arb.pi())**2
        for n in range(m,limit+1,2):
            weights,lead=moments[n-1]
            coefficient=scale*lead/(factorial((n-m)//2)*factorial((n+m)//2))
            row_mass=[a+coefficient*b for a,b in zip(row_mass,weights,strict=True)]
            energy-=coefficient*sum(sum(a*b for a,b in zip(weights,v,strict=True))**2 for v in col)
        mass=sum(row_mass)
        second=sum(a*b for a,b in zip(row_mass,sq,strict=True))
        energy+=second
        if m<=2:
            assert limit==186
            variance=second-sum(sum(a*b for a,b in zip(row_mass,v,strict=True))**2 for v in col)/mass
            energy-=enclose(Q(p["alpha"]))*variance
        totals.append(max(arb(0),energy.lower()))
    return totals

def gram_lower(p,q):
    for k in ("rate","c","theta","tail","alpha","diagonal_order","modes"):
        assert p[k]==q[k]
    assert p["modes"]==[1,2] and Q(p["alpha"])==1-R**2
    assert p["diagonal_order"]==186 and len(p["price"]["probes"])==len(q["price"]["probes"])==18
    ctx.prec=420
    value=radial_difference(p,q)+sum(angular_difference(p,q))
    fixed=Q(int((value.lower()*10**12).floor().unique_fmpz())-1,10**12)
    assert 0<enclose(fixed)<value
    return fixed


def exact_upper(G,lo,hi,v,receipt):
    a=list(v)
    c=Q(0)
    for k,j in receipt:
        assert j>0 and 0<=k<len(G)
        w=Q(j,D)
        c+=w*G[k][1]
        a=[s-w*t for s,t in zip(a,G[k][0],strict=True)]
    return c+affine_box(a,lo,hi)


def verify(case,payload,old_support,gram,physical_scope=None,additional=(),half_grams=()):
    clock=perf_counter()
    T=tuple(map(parse,old_support["T"]))
    Ti=inverse(T)
    d=parse(old_support["d"])
    M=tuple(map(parse,old_support["M"]))
    G=tuple((parse(p["z"]),Q(p["hi"]))for p in old_support["planes"])
    bounds=scope(case)if physical_scope is None else physical_scope
    phys=tuple((mat(a,Ti),b)for a,b in bounds)
    G+=phys
    K=prices(T,d,M,gram,additional,half_grams=half_grams)
    assert all(sum(x*x for x in v)<1 for v in directions())
    initial=((Q(-1),Q(1)),)*4+((Q(-2),Q(1)),)*6
    L=tuple(sum(min(v*l,v*u)for v,(l,u)in zip(a,initial,strict=True))for a in T)
    U=tuple(sum(max(v*l,v*u)for v,(l,u)in zip(a,initial,strict=True))for a in T)
    frontier={0:(L,U)}
    used={0}
    point=(Q(0),)*N
    ctx.prec=300
    support=JointSupport(80,144,186,M)if payload["extras"] else None
    extras=payload["extras"]
    recorded=0
    assert payload["open"]==0 and payload["nodes"]==len(payload["records"])
    for row in payload["records"]:
        i=row["id"]
        l,u=frontier.pop(i)
        g=G
        terminal=False
        for step in row["steps"]:
            assert not terminal
            if "split" in step:
                k,m,a,b=step["split"]
                p=Q(m)
                assert a!=b and a not in used and b not in used and l[k]<p<u[k]
                left,right=list(l),list(u)
                left[k]=right[k]=p
                frontier.update({a:(l,tuple(right)),b:(tuple(left),u)})
                used.update((a,b))
                terminal=True
                continue
            if "infeasible" in step:
                assert exact_upper(g,l,u,point,step["infeasible"])<0
                terminal=True
                continue
            if "disjoint" in step:
                k,w0,w1=step["disjoint"]
                lower=max(l[k],-exact_upper(g,l,u,neg(E[k]),w0))
                upper=min(u[k],exact_upper(g,l,u,E[k],w1))
                assert lower>upper
                terminal=True
                continue
            updated=[]
            for a,x,y,w in zip(E,l,u,step["queries"],strict=True):
                x=max(x,-exact_upper(g,l,u,neg(a),w[0]))
                y=min(y,exact_upper(g,l,u,a,w[1]))
                assert x<=y
                updated.append((Q(x*Dround//1,Dround),Q(-((-y*Dround)//1),Dround)))
            l,u=tuple(zip(*updated,strict=True))
            a,c=qsecant(d,l,u)
            expressions=tuple((add(a,v),c+b)for _,v,b in K)
            extra_rows=tuple((neg(v),b+target)for v,b in expressions)
            if "close" in step:
                assert exact_upper(g+extra_rows,l,u,point,step["close"])<0
                terminal=True
                continue
            assert step.get("adverse")
            g+=extra_rows
            if "extra" not in step:
                continue
            j=step["extra"]
            assert j==recorded
            recorded+=1
            q=extras[j]
            v=parse(q["direction"])
            ub=Q(q["upper"])
            assert support.upper(mat(v,T),parse(q["balance"]))<enclose(ub)
            assert all(len(pl)==N for pl,b in G)
            G+=((v,ub),)
            if "close_width" not in step:
                continue
            assert step["close_width"]==j
            pp=tuple((k,Q(w))for k,w in q["prices"])
            ff=tuple((k,Q(w))for k,w in q["facets"])
            geom=phys+tuple(zip(E,u,strict=True))+tuple((neg(e),-b)for e,b in zip(E,l,strict=True))
            assert all(0<=k<len(expressions) and w>0 for k,w in pp)
            assert all(0<=k<len(geom) and w>0 for k,w in ff)
            assert not pp or sum(w for k,w in pp)==1
            response=tuple(sum(w*expressions[k][0][i]for k,w in pp)
                           -sum(w*geom[k][0][i]for k,w in ff)for i in range(N))
            assert response==v
            offset=sum(w*expressions[k][1]for k,w in pp)+sum(w*geom[k][1]for k,w in ff)
            assert ub+offset<(-target if pp else 0)
            terminal=True
        assert terminal
    assert not frontier and recorded==len(extras)
    margin=verify_d900_piecewise_chord(Q(".0006994055"),target)
    print(case,"complete directed comparison",len(used),"tree nodes",recorded,
          "extra joint Gaussian supports","chord surplus",float(margin),"time",perf_counter()-clock,flush=True)

def verify_attainment(low,high,west):
    ctx.prec=350
    a=law_head(low)
    b=law_head(high)
    c=law_head(west)
    for h in (a,b,c):
        assert enclose(Q(".172"))<h[0]<enclose(Q(".201"))
        assert enclose(Q(".166"))<h[1]<enclose(Q(".196"))
        assert h[2]>enclose(Q(".0075")) and h[3]<enclose(Q(".254"))
        assert h[2]-enclose(Q(".65"))*h[3]<enclose(Q(".196"))
    assert a[3]<enclose(Q(".08"))
    assert a[2]+enclose(Q(".64"))*a[3]<enclose(Q(".078"))
    low_guard=qread(F/"three_cell_d900_rank_low_classifier_head_0920.json")["base_queries"][8]
    bound=sum(enclose(x)*y for x,y in zip(parse(low_guard[0]),a,strict=True))-enclose(Q(low_guard[1]))
    assert bound>enclose(Q(".0772"))
    other=qread(F/"three_cell_d900_rank_low_displaced_box_0920.json")
    assert any(abs(x-enclose(y))>enclose(Q(other["phase_radius"]))
               for x,y in zip(a[4:],parse(other["phase_center"]),strict=True))
    assert enclose(Q(".23"))<b[3]<enclose(Q(".255"))
    assert b[2]-enclose(Q("1.2"))*(b[3]-enclose(Q(".23")))<enclose(Q(".065"))
    assert enclose(Q(".012"))<c[2]<enclose(Q(".019"))
    assert enclose(Q(".115"))<c[3]<enclose(Q(".23"))
    old=next(x for x in qread(F/"three_cell_d900_angular_variance_0920.json")
             if x["name"]=="width-law-neighborhood")
    l,u=map(Q,old["phase_bounds"][0])
    for h in (a,b,c):
        phase=h[4]/angular_row_mass(Q(".92"),186,1).sqrt()
        assert abs(phase-enclose((l+u)/2))>enclose(102*(u-l)/2)
        print("strict attained cap",*[float(x.mid()) for x in h[:4]],
              "first sine mean",float(phase.mid()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-bank",action="store_true")
    parser.add_argument("--full-gram",action="store_true")
    args=parser.parse_args()
    source=Path(__file__).with_name("three_cell_d900_central_shared_caps_0920.json.xz")
    with lzma.open(source,"rt") as file:
        packet=json.load(file)
    phi,gram=packet["bank"],packet["gram"]
    if args.full_bank:
        checked=bank(("west","top"))
        assert checked==phi
    if args.full_gram:
        for i,j,b in gram:
            x,y=[qread(F/f"three_cell_d900_two_phase_{p}_price_0920.json")for p in (i,j)]
            assert gram_lower(x,y)>=Q(b)
    cases=packet["cases"]
    assert set(cases)=={"low.078","high.065","west.019"}
    for case,data in cases.items():
        verify(case,data,phi,gram)
    verify_attainment(*packet["laws"])


if __name__=="__main__":
    main()
