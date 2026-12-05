"""Directed reuse of D875 price witnesses and direct closing chords."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_radial_angular_price_inner as inner
import check_three_cell_radial_angular_d875_seventh_outer as exterior
import check_three_cell_radial_angular_d875_projected_088 as projected
from check_three_cell_sharp_angular_diagonal import sharp_rows,WITNESSES
from check_three_cell_radial_angular_d875_fourth import verify_radial
from check_three_cell_radial_angular_probe_transition import verify_chord
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_price_band import energy,subdivide
from check_three_cell_radial_angular_price_secants import SCALE

ANCHOR=Q(".88")
REF=Q(".875")
END=Q(".8803")
LEFT_MARGIN=Q(".0000006")
RIGHT_MARGIN=Q(".00000001")
TAIL=Q(".000054671")
RADIAL_MIX=tuple(map(Q,(".02",".003",".02",".02","0","0","0",".02",".02",".02")))
PROJECTED_MIX=tuple(map(Q,(".006",".02",".02",".02",".02")))
INNER_END=Q(".8803")
INNER_ROWS=(
    tuple(map(Q,(".8697311",".8696762",".6627"))),
    tuple(map(Q,(".8704298",".8703749",".660"))),
    tuple(map(Q,(".8713743",".8713194",".657"))),
)
WINDOWS=(
    ("small", ".008",  ".0105","1",   680),
    ("middle",".0103", ".012", "1",   680),
    ("middle",".0117", ".014", "1",   680),
    ("middle",".0138", ".016", ".94", 750),
    ("large", ".0158", ".01620",".935",740),
    ("large", ".01620",".01660",".9375",740),
    ("large", ".01660",".017",".94",740),
    ("large", ".017",  ".0185",".94", 740),
    ("large", ".018",  ".0192",".95", 800),
    ("large", ".019",  ".0194",".98",850),
    ("large", ".0194", ".0197",".98",850),
    ("large", ".0197", ".01985",".965",850),
    ("large", ".01985", ".020",".9575",850),
)


def verify_outer(workers,direction,caps):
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
    vector=exterior.probe_vector(direction,48,END,REF)
    radial=[]
    for (old,tau,_),mix in zip(data["radial"],RADIAL_MIX,strict=True):
        tau=Q(tau)
        schedule=tuple((Q(z),Q(c)+(1-Q(c))*mix) for z,c in old)
        assert 0<tau<1
        assert all(0<c<1 for _,c in schedule)
        exterior.verify_annular_gram(END,48,vector,tau,schedule,TAIL,True)
        radial.append((schedule,tau,TAIL))
    edges=tuple(map(Q,data["edges"]))
    jobs=[(END,END,edges,i,p,radial[p["row"]][0],Q(1),True,True,
            (REF,direction),tuple(p["resolution"])) for i,p in enumerate(data["prices"])]
    base_count=len(jobs)
    assert {i for _,i in data["accepted"]}==set(range(base_count))
    refits=Path(__file__).with_name("three_cell_radial_angular_d875_8803_refits.json.xz")
    with lzma.open(refits,"rt") as source:
        extra_prices=json.load(source)
    assert [entry["source"] for entry in extra_prices]==[35,36,36,22,29]
    for i,entry in enumerate(extra_prices,base_count):
        original=data["prices"][entry["source"]]
        price=dict(entry["price"],row=original["row"])
        data["prices"].append(price)
        jobs.append((END,END,edges,i,price,radial[price["row"]][0],Q(1),True,True,
                     (REF,direction),tuple(original["resolution"])))
    other=tuple(proj["direction"])
    pjobs=[]
    for i,(p,mix) in enumerate(zip((proj["main"],*proj["strips"]),PROJECTED_MIX,strict=True)):
        oldtail=Q(p["tail"])
        new=dict(p,annuli=[[z,str(1/(1/Q(inv)+(1-oldtail-1/Q(inv))*mix))]
                           for z,inv in p["annuli"]],tail=str(TAIL))
        pjobs.append((i,new,tuple(map(Q,proj["edges"])),(direction,other),
                      tuple(p.get("resolution",proj["resolution"])),END,REF))
    if workers==1:
        constants=dict(map(exterior.evaluate,jobs))
        pconstants=list(map(projected.verify_price,pjobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            constants=dict(pool.map(exterior.evaluate,jobs))
            pconstants=list(pool.map(projected.verify_price,pjobs))
    verify_cover(data,proj,constants,pconstants,caps)


def verify_cover(data,proj,bounds,pconstants,caps):
    """Cover both compact moment triangles using valid rational prices."""
    reserve=RIGHT_MARGIN
    depth=4
    R=Q(".020")
    prices=[]
    for j,p in enumerate(data["prices"]):
        tau=Q(data["radial"][p["row"]][1])
        eta=tuple(Q(x,SCALE) for x in p["eta"])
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
        if max(en)<=R*R:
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
    assert counts==[10,445,69]

def verify_inner(direction):
    ctx.prec=384
    source=Path(inner.__file__).with_name("three_cell_d875_seventh_angular_inner.json")
    records=json.loads(source.read_text())
    row=sharp_rows(INNER_END,fine=True)
    for total,finite,tau in INNER_ROWS:
        verify_radial(row,INNER_END,direction,tau,finite,total)
    inner.configure_width_grid(420,Q(7,200),diagonal_degrees=56)
    rate=enclose(INNER_END)
    previous=Q(".008")
    for record,lower,upper,knob,density in WINDOWS:
        lo,hi,k=map(Q,(lower,upper,knob))
        assert lo<=previous<hi
        total,finite,tau=INNER_ROWS[2 if lo>=Q(".01985") else 1 if lo>=Q(".0197") else 0]
        inner.load_case(INNER_END,INNER_END,dict(records[record],c=str(total),tau=str(tau)),
                        probe=(direction,REF),radial_row=row,signed_remainder=True)
        s=enclose(k)
        value=inner.run_test(rate,rate,enclose(k*hi),density,enclose(k*lo))
        upper_gain=inner.TAU-s*inner.GAMMA+s*s*(value+inner.GAMMA-inner.TAU)
        assert upper_gain<-enclose(Q(".0001")),(lo,hi,upper_gain)
        print("endpoint inner",lo,hi,"relative upper",float(upper_gain.upper()),flush=True)
        previous=hi
    assert previous==Q(".020")
    # Use the same signed price over a live interval, with the .88 row.
    right=INNER_END
    assert END==right
    row=sharp_rows(ANCHOR,fine=True)
    total,finite,tau=map(Q,(".8677384",".8676834",".68"))
    verify_radial(row,right,direction,tau,finite,total)
    inner.load_case(ANCHOR,right,dict(records["second_band"],c=str(total),tau=str(tau)),
                    probe=(direction,REF),radial_row=row,signed_remainder=True)
    mid=(ANCHOR+right)/2
    for a,b in [(ANCHOR,mid),(mid,right)]:
        upper=inner.run_test(enclose(a),enclose(b),enclose(Q(".008")),620)
        assert upper<-enclose(Q(".020")),(a,b,upper)
        print("whole inner ball",a,b,"relative upper",float(upper.upper()),flush=True)
    # Minimum left absolute reserve on the unchanged annuli is
    # .019^2*.00073. At the right use the uniform .0001 relative cap.
    verify_chord(ANCHOR,INNER_END,Q("4.1"),Q(".019")**2*Q(".00073"),Q(".008")**2*Q(".0001"))
    verify_chord(ANCHOR,END,Q("4.1"),LEFT_MARGIN,RIGHT_MARGIN)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    point,=[entry for entry in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(entry["rate"])==REF]
    direction=tuple(point["direction"])
    caps=tuple(map(Q,point["caps"]))
    verify_outer(args.workers,direction,caps)
    verify_inner(direction)
    print("unrestricted strict comparison through",END,flush=True)

if __name__=="__main__":
    main()
