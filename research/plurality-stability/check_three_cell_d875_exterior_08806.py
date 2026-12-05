"""Directed exterior D875 price cover at correlation .8806."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
import subprocess
import sys

from flint import ctx

import check_three_cell_radial_angular_d875_seventh_outer as exterior
import check_three_cell_radial_angular_d875_projected_088 as projected
from check_three_cell_sharp_angular_diagonal import WITNESSES
from check_three_cell_scaled_hermite_chord import (
    verify_curvature, verify_quadratic_cap, verify_scaled_chord,
)
from check_three_cell_radial_angular_price_band import energy,subdivide
from check_three_cell_radial_angular_price_secants import SCALE

ANCHOR=Q(".88")
REF=Q(".875")
END=Q(".8806")
LEFT_MARGIN=Q(".0000006")
RIGHT_MARGIN=Q(".00000084")
INPUT=Path(__file__).with_name("three_cell_d875_exterior_08806.json.xz")



def verify_outer(workers, direction, caps, *, rate=END, input_file=INPUT,
                 radius=Q(".020"), reserve=RIGHT_MARGIN, counts=(10, 555, 61)):
    """Replay the same exterior construction for a fixed rate and moment ball."""
    ctx.prec=384
    data=exterior.read(exterior.RECEIPT)
    proj=exterior.read(projected.RECEIPT)
    assert Q(data["rate"])==ANCHOR and Q(proj["rate"])==ANCHOR
    assert Q(data["probe_rate"])==REF and Q(proj["probe_rate"])==REF
    assert data["degree"]==proj["degree"]==len(direction)==48
    assert tuple(data["direction"])==tuple(proj["direction1"])==direction
    assert tuple(map(Q,data["caps"]))==caps
    assert Q(data["radius"])==exterior.RADIUS==Q(".020")
    assert Q(data["reserve"])==exterior.RESERVE==LEFT_MARGIN
    assert all(type(v) is int for v in proj["direction"]) and len(proj["direction"])==48
    with lzma.open(input_file,"rt") as source:
        witness=json.load(source)
    assert Q(witness["rate"])==rate
    tail=Q(witness["tail"])
    radial_mix=tuple(map(Q,witness["radial_mix"]))
    projected_mix=tuple(map(Q,witness["projected_mix"]))
    assert all(0<=v<1 for v in radial_mix+projected_mix)
    vector=exterior.probe_vector(direction,48,rate,REF)
    radial=[]
    for (old,tau,_),mix in zip(data["radial"],radial_mix,strict=True):
        tau=Q(tau)
        schedule=tuple((Q(z),Q(c)+(1-Q(c))*mix) for z,c in old)
        assert 0<tau<1
        assert all(0<c<1 for _,c in schedule)
        exterior.verify_annular_gram(rate,48,vector,tau,schedule,tail,True)
        radial.append((schedule,tau,tail))
    edges=tuple(map(Q,data["edges"]))
    jobs=[(rate,rate,edges,i,p,radial[p["row"]][0],Q(1),True,True,
            (REF,direction),tuple(p["resolution"])) for i,p in enumerate(data["prices"])]
    base_count=len(jobs)
    assert {i for _,i in data["accepted"]}==set(range(base_count))
    refits=Path(exterior.__file__).with_name("three_cell_radial_angular_d875_8803_refits.json.xz")
    with lzma.open(refits,"rt") as source:
        extra_prices=json.load(source)
    assert [entry["source"] for entry in extra_prices]==[35,36,36,22,29]
    for i,entry in enumerate(extra_prices,base_count):
        original=data["prices"][entry["source"]]
        price=dict(entry["price"],row=original["row"])
        data["prices"].append(price)
        jobs.append((rate,rate,edges,i,price,radial[price["row"]][0],Q(1),True,True,
                     (REF,direction),tuple(original["resolution"])))
    for i,entry in enumerate(witness["refits"],len(jobs)):
        original=data["prices"][entry["source"]]
        row=original["row"]
        if "schedule" in entry:
            schedule=tuple(tuple(map(Q,rec)) for rec in entry["schedule"])
            tau=Q(entry["tau"])
            assert 0<tau<1
            assert schedule[0][0]==0 and all(0<c<1 for _,c in schedule)
            assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
            exterior.verify_annular_gram(rate,48,vector,tau,schedule,tail,True)
            row=len(radial)
            radial.append((schedule,tau,tail))
            data["radial"].append((schedule,tau,tail))
        price=dict(entry["price"],row=row)
        data["prices"].append(price)
        jobs.append((rate,rate,edges,i,price,radial[row][0],Q(1),True,True,
                     (REF,direction),tuple(original["resolution"])))
    other=tuple(proj["direction"])
    pjobs=[]
    for i,(p,mix) in enumerate(zip((proj["main"],*proj["strips"]),projected_mix,strict=True)):
        oldtail=Q(p["tail"])
        new=dict(p,annuli=[[z,str(1/(1/Q(inv)+(1-oldtail-1/Q(inv))*mix))]
                           for z,inv in p["annuli"]],tail=str(tail))
        pjobs.append((i,new,tuple(map(Q,proj["edges"])),(direction,other),
                      tuple(p.get("resolution",proj["resolution"])),rate,REF))
    if workers==1:
        constants=dict(map(exterior.evaluate,jobs))
        pconstants=list(map(projected.verify_price,pjobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            constants=dict(pool.map(exterior.evaluate,jobs))
            pconstants=list(pool.map(projected.verify_price,pjobs))
    verify_cover(data, proj, constants, pconstants, caps,
                 radius=radius, reserve=reserve, expected_counts=counts)


def verify_cover(data, proj, bounds, pconstants, caps, *, radius=Q(".020"),
                 reserve=RIGHT_MARGIN, expected_counts=(10, 555, 61)):
    """Cover both compact moment triangles using valid rational prices."""
    depth=4
    prices=[]
    for j,p in enumerate(data["prices"]):
        tau=Q(data["radial"][p["row"]][1])
        eta=tuple(sorted(Q(x,SCALE) for x in p["eta"]))
        assert tau>0
        prices.append((bounds[j],tau,eta))
    U,L=caps
    assert U/2<L and L/2<U
    paths=set(dict(data["accepted"]))|set(data["local"])|{k for k,_ in data["projected"]}
    prefixes={path[:j] for path in paths for j in range(1,len(path))}
    assert not(paths&prefixes)
    holes=[]
    counts=[0,0,0]
    def visit(path,tri,left):
        if path in prefixes:
            for j,child in enumerate(subdivide(tri)):
                visit(path+str(j),child,left)
            return
        assert path in paths or any(path[:j] in paths for j in range(1,len(path)))
        en=tuple(map(energy,tri))
        if max(en)<=radius*radius:
            counts[0]+=1
            return
        labels=tuple(map(exterior.label,tri))
        ub,j=min((C+max(tau*e+sum(a*b for a,b in zip(eta,lab,strict=True))
                          for e,lab in zip(en,labels,strict=True)),j)
                 for j,(C,tau,eta) in enumerate(prices))
        if ub < -reserve:
            counts[1]+=1
            return
        try:
            vs=projected.adverse_vertices(proj["strips"],pconstants[1:],labels,reserve)
            pb=projected.joint_vertex_upper(proj["main"],pconstants[0],vs)
        except AssertionError:
            pb=Q(1)
        if pb < -reserve:
            counts[2]+=1
            return
        if left:
            for j,child in enumerate(subdivide(tri)):
                visit(path+str(j),child,left-1)
        else:
            holes.append((min(ub,pb),path,j,tri))
    visit("0",((Q(0),Q(0)),(U,U/2),(U,L)),depth)
    visit("1",((Q(0),Q(0)),(U,L),(L/2,L)),depth)
    print("counts",counts,"holes",len(holes),flush=True)
    for g,p,k,t in sorted(holes,reverse=True)[:12]:
        print(float(g),p,k,[list(map(float,x)) for x in t],flush=True)
    assert not holes
    assert tuple(counts) == expected_counts

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--full",action="store_true",help="also replay both inner endpoints and the inner join")
    args=parser.parse_args()
    point,=[entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(entry["rate"])==REF]
    direction=tuple(point["direction"])
    caps=tuple(map(Q,point["caps"]))
    verify_outer(args.workers,direction,caps)
    print("strict exterior comparison at",END,flush=True)
    verify_quadratic_cap()
    verify_curvature(ANCHOR,END)
    margin=verify_scaled_chord(ANCHOR,END,LEFT_MARGIN,RIGHT_MARGIN)
    print("strict exterior join through",END,"with surplus",margin,flush=True)
    if args.full:
        for name,option in (
            ("check_three_cell_d875_multiphase_inner.py","--full"),
            ("check_three_cell_d875_relative_inner_join.py","--replay-left"),
        ):
            subprocess.run([sys.executable,"-B",str(INPUT.with_name(name)),option],check=True)
        print("unrestricted strict comparison through",END,flush=True)

if __name__=="__main__":
    main()
