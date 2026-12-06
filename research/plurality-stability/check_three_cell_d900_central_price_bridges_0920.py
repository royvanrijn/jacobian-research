"""Exact common residual norm for two verified central D900 prices."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
import lzma
from math import factorial
from pathlib import Path
from flint import arb,ctx
from check_three_cell_d900_angular_rank_one_0920 import ROOT
from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_central_middle_west_0920 import center_upper,inverse,verify_quadratic
from check_three_cell_d900_central_template_hull_0920 import normalize_head
from check_three_cell_d900_joint_moment_0920 import N,R,directions
from check_three_cell_d900_positive_radial_residual_0920 import weighted_mass
from check_three_cell_radial_angular_price_cell import q as polar_coefficient
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_sharp_angular_diagonal import sharp_rows

SCALE=2**24
INPUT=Path(__file__).with_name("three_cell_d900_central_price_bridges_0920.json.xz")
JOIN=Q(".00023")

def rows(values):
    return tuple(tuple(map(Q,row)) for row in values)

def differences(a,b):
    return tuple(tuple(x-y for x,y in zip(row,col,strict=True))for row,col in zip(a,b,strict=True))

def common_inputs(left,right):
    for k in ("rate","c","tail","edges","theta","alpha","diagonal_order"):
        assert left[k]==right[k]
    assert left["resolution"][2:]==right["resolution"][2:]
    assert Q(left["rate"])==R and Q(left["alpha"])==1-R**2
    edges=tuple(map(Q,left["edges"]))
    assert all(a>b for a,b in zip(edges[:-1],edges[1:],strict=True)) and edges[0]==1 and edges[-1]==0
    return edges

def radial_difference_norm(left,right,edges,ends):
    g=differences(rows(left["template"]),rows(right["template"]))
    assert len(g)==len(edges)-1 and g[-1]==(Q(0),)*3
    mass=tuple(a-b for a,b in zip(edges[:-1],edges[1:],strict=True))
    assert all(sum(a*b for a,b in zip(mass,col,strict=True))==0 for col in zip(*g,strict=True))
    assert all(sum(row)==0 for row in g)
    cap=Q(left["tail"])
    c=Q(left["c"])
    radial=arb(0)
    sharp=sharp_rows(R,True)
    for a,b,row in zip(ends[:-1],ends[1:],g,strict=True):
        if not any(row):continue
        w=sum(value*weighted_mass(a,b,enclose(lo),None if hi is None else enclose(hi),near)
                    for lo,hi,value,near in sharp)
        radial+=w*enclose((c-cap)*sum(t*t for t in row))
    primitives=[]
    for e,t in zip(edges[:-1],ends[:-1],strict=True):
        lag=laguerre_values(t,N)
        primitives.append(tuple(enclose(e)*(lag[j-1]-lag[j]) for j in range(1,N+1)))
    primitives.append((arb(0),)*N)
    coeff=directions()
    theta=rows(left["theta"])
    for i in range(3):
        vec=tuple(sum(enclose(row[i])*(primitives[j+1][n]-primitives[j][n])
                      for j,row in enumerate(g)) for n in range(N))
        radial-=sum(enclose(R**(2*(n+1)))*v*v for n,v in enumerate(vec))
        head=tuple(sum(enclose(c)*v for c,v in zip(row,vec,strict=True))for row in coeff)
        radial+=sum(enclose(theta[j][k])*head[j]*head[k]for j in range(2)for k in range(2))
    return radial

def angular_difference_norm(left,right,ends):
    polar,diag,count=left["resolution"][2:]
    assert count==len(left["price"]["probes"])==len(right["price"]["probes"])
    d=enclose(1-R**2)
    r=enclose(R)
    pi=arb.pi()
    args=tuple(t/d if t is not None else None for t in ends)
    gram={}
    for n in range(1,polar+1):
        alpha=1+arb(n)/2
        tail=[x.gamma_upper(alpha,1) if x is not None else arb(0) for x in args]
        gm=tuple(x-y for x,y in zip(tail[:-1],tail[1:],strict=True))
        gram[n]=(gm,d*(2*r)**n*alpha.gamma()**2/factorial(n))
    result=arb(0)
    vals=[]
    for m,(x,y) in enumerate(zip(left["price"]["probes"],right["price"]["probes"],strict=True),1):
        G=tuple(tuple(enclose(Q(a-b,SCALE))for a,b in zip(row,col,strict=True))
                for row,col in zip(x,y,strict=True))
        assert len(G)==len(ends)-1
        angular,mean,mass,norm=arb(0),[arb(0)]*3,arb(0),arb(0)
        for n in range(m,polar+1,2):
            gm,a=gram[n]
            coef=a*polar_coefficient(n,m)/(m*pi)**2
            m1=tuple(sum(w*v for w,v in zip(gm,col,strict=True))for col in zip(*G,strict=True))
            m2=sum(w*sum(v*v for v in vv)for w,vv in zip(gm,G,strict=True))
            angular+=coef*(m2-sum(v*v for v in m1))
            if m<=2 and n<=diag:
                mass+=coef
                norm+=coef*m2
                mean=[a+coef*b for a,b in zip(mean,m1,strict=True)]
        if m<=2:
            angular-=enclose(1-R**2)*(norm-sum(v*v for v in mean)/mass)
        vals.append(angular)
        result+=angular
    return result,vals

def separation(left,right):
    ctx.prec=500
    edges=common_inputs(left,right)
    ends=tuple(-enclose(x).log()for x in edges[:-1])+(None,)
    radial=radial_difference_norm(left,right,edges,ends)
    angular,parts=angular_difference_norm(left,right,ends)
    return radial+angular,radial,parts

def inherited_prices():
    with lzma.open(ROOT/"three_cell_d900_central_recentered_price_0920.json.xz","rt")as stream:
        old=json.load(stream)["refined"]
    old=dict(old,shifted_radius=".1409",box_multipliers=["0","0","0",old["normal_multiplier"]])
    with lzma.open(ROOT/"three_cell_d900_central_middle_west_0920.json.xz","rt")as stream:
        second=json.load(stream)
    return {"first":old,"middle-west":second}

def geometry():
    p=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    source=json.loads((ROOT/"three_cell_d900_two_phase_west_head_0920.json").read_text())
    T,weights,*_=verify_quadratic(source,p)
    return T,inverse(T),tuple(map(enclose,weights)),p

def frame(packet,T,Ti,d,base):
    price=packet["price"]
    assert price["theta"]==base["theta"]
    assert price["alpha"]==base["alpha"] and price["c"]==base["c"] and price["tail"]==base["tail"]
    v,c,*_=center_upper(price,tuple(map(Q,packet["center"])),tuple(map(Q,packet["box_multipliers"])),T,Ti,d)
    return v,c

def values(head,frames,T,d):
    assert enclose(Q(".172"))<head[0]<enclose(Q(".201"))
    assert enclose(Q(".166"))<head[1]<enclose(Q(".196"))
    z=tuple(sum(enclose(a)*v for a,v in zip(row,head,strict=True))for row in T)
    return {name:u+sum(w*(a-b)*(a-b)for w,a,b in zip(d,z,c,strict=True))
            for name,(u,c) in frames.items()}


def verify(packet,full_price=True,audit_inherited=False):
    old=inherited_prices()
    new=packet["new_prices"]
    assert set(new)=={"middle-spine","mid-east","low-east"}
    assert tuple(Q(new[x]["shifted_radius"])for x in ("middle-spine","mid-east","low-east"))==tuple(map(Q,(".099",".064",".062")))
    if full_price:
        for record in new.values():
            replay_price(record["price"])
    if audit_inherited:
        for record in old.values():
            replay_price(record["price"])
    T,Ti,d,base=geometry()
    ctx.prec=500
    both=dict(old,**new)
    frames={k:frame(p,T,Ti,d,base)for k,p in both.items()}
    for k,entry in both.items():
        v,_=frames[k]
        radius=enclose(Q(entry["shifted_radius"]))
        assert v+radius*radius<-enclose(JOIN)
        print(k,"whole ball radius",entry["shifted_radius"],"gain upper",float((v+radius*radius).upper()),flush=True)
    with lzma.open(ROOT/"three_cell_d900_central_shared_caps_0920.json.xz","rt")as stream:
        shoulder=normalize_head(json.load(stream)["laws"][1])
    for name,p in new.items():
        law=normalize_head(p["law"])
        head=tuple((1023*a+b)/1024 for a,b in zip(law,shoulder,strict=True))
        score=values(head,frames,T,d)
        assert score[name]<-enclose(JOIN)
        assert min(score[k].lower()for k in old)>-enclose(JOIN)
        print(name,"attained extension",tuple(float(v.mid())for v in head[:4]),flush=True)
    for entry in packet["bridges"]:
        a,b=entry["pair"]
        assert a=="first" and b in ("middle-west","middle-spine")
        norm,_,_=separation(both[a]["price"],both[b]["price"])
        rebate=enclose(Q(entry["norm_lower"]))
        assert norm>rebate>0
        va,ca=frames[a]
        vb,cb=frames[b]
        center_distance=sum(w*(x-y)*(x-y)for w,x,y in zip(d,ca,cb,strict=True))
        middle=(va+vb)/2+(center_distance-rebate)/4
        radius=enclose(Q(entry["midpoint_radius"]))
        assert middle+radius*radius<-enclose(JOIN)
        head=normalize_head(entry["law"])
        assert enclose(Q(".080"))<head[3]<enclose(Q(".23"))
        score=values(head,frames,T,d)
        assert min(v.lower() for v in score.values())>-enclose(JOIN)
        bridged=(score[a]+score[b])/2-rebate/4
        threshold={"middle-west":Q(".00055"),"middle-spine":Q(".00058")}
        assert bridged<-enclose(threshold[b])
        print("blend",a,b,"same-profile residual separation lower",entry["norm_lower"],
              "midpoint radius",entry["midpoint_radius"],"attained single minimum lower",
              float(min(v.lower() for v in score.values())),
              "attained blend upper",float(bridged.upper()),
              "physical head",tuple(float(v.mid())for v in head[:4]),flush=True)
    chord=verify_d900_piecewise_chord(Q(".0006994055"),JOIN)
    assert chord>0
    print("Fixed-profile chord lower",float(chord),flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--cached-prices",action="store_true")
    parser.add_argument("--audit-inherited",action="store_true")
    args=parser.parse_args()
    with lzma.open(INPUT,"rt")as stream:
        verify(json.load(stream),not args.cached_prices,args.audit_inherited)

if __name__=="__main__":
    main()
