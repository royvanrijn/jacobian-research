"""Directed shared affine majorants for angular-pair projections of one negative-ray leaf."""
import argparse
import json
from functools import lru_cache
import lzma
from pathlib import Path
from time import perf_counter

from fractions import Fraction as Q
from flint import ctx
import check_three_cell_d900_rank_low_classifier_0920 as COVER
from check_three_cell_d900_rank_low_classifier_0920 import JointSupport, replay_query
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_d900_joint_moment_0920 import R
import check_three_cell_d900_rank_ray_0920 as RAY



SQ = ((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
SIGNS = ((1,1),(1,-1),(-1,1),(-1,-1))


def clip(poly,a,b):
    if not poly:
        return poly
    out=[]
    for p,q in zip(poly,(*poly[1:],poly[0]),strict=True):
        cp=sum(x*y for x,y in zip(a,p,strict=True))-b
        cq=sum(x*y for x,y in zip(a,q,strict=True))-b
        if cp<=0:
            out.append(p)
        if cp*cq<0:
            out.append(tuple((cq*x-cp*y)/(cq-cp)for x,y in zip(p,q,strict=True)))
    return tuple(out)


def box(state,leaf):
    return RAY.split_boxes(state)[0][leaf]


def query(support,rec,normal,constraints):
    return replay_query(support,dict(rec,direction=list(map(str,normal))),constraints,2**34)


@lru_cache(maxsize=3)
def make_support(mesh,order):
    return JointSupport(mesh,order,186)


def verify(state,price,proposal,*,mesh,order):
    start=perf_counter()
    ctx.prec=300
    axes=tuple(tuple(map(Q,row))for row in state["axes"])
    d=tuple(map(Q,state["q_diagonal"]))
    ell=tuple(map(Q,state["ell"]))
    assert len(axes)==len(d)==len(ell)==16 and all(z>0 for z in d)
    lo,hi=box(state,proposal["id"])
    sharper=proposal.get("sharper",False)
    fixed=Q(0)
    if sharper:
        d,ell,fixed=sharper_coefficients(state,price,lo,hi)
    mid=tuple((a+b)/2 for a,b in zip(lo,hi,strict=True))
    radius=tuple((b-a)/2 for a,b in zip(lo,hi,strict=True))
    base=tuple((tuple(map(Q,a)),Q(b)) for a,b in state["base_queries"])
    constraints=base+tuple(zip(axes,hi,strict=True))+tuple(
        (tuple(-a for a in v),-l)for v,l in zip(axes,lo,strict=True))
    normal=[a+sum(w*(l+u)*v[j]for w,l,u,v in zip(d,lo,hi,axes,strict=True))
            for j,a in enumerate(ell)]
    constant=fixed-sum(w*l*u for w,l,u in zip(d,lo,hi,strict=True))
    face=proposal.get("face")
    if face:
        constraints=constraints+((tuple(-a for a in normal),constant-Q(face)),)

    support=make_support(mesh,order)
    assert all(x>=r.alpha for m,r in enumerate(support.rank)for x in d[4+3*m:7+3*m])
    assert d[10:]==((Q(".804"),)*3+(Q(".799"),)*3 if sharper else (Q(1),)*6)
    receipts=[]
    pairs=tuple(tuple(p)for p in proposal["pairs"])
    assert len(set(i for pair in pairs for i in pair))==2*len(pairs)
    for k,((i,j),queries) in enumerate(zip(pairs,proposal["cap_queries"],strict=True)):
        assert 4<=i<j<16
        scales=(radius[i],radius[j])
        w=(d[i]*radius[i]**2,d[j]*radius[j]**2)
        poly=SQ
        rows=[]
        for (u,v),rc in zip(SIGNS,queries,strict=True):
            direction=tuple(u*a/radius[i]+v*b/radius[j] for a,b in zip(axes[i],axes[j],strict=True))
            upper=(query(support,rc,direction,constraints)-enclose(u*mid[i]/radius[i]+v*mid[j]/radius[j])).upper()
            cap=Q(int((upper*2**36).ceil().unique_fmpz())+1,2**36)
            assert upper<enclose(cap)
            poly=clip(poly,(u,v),cap)
            rows.append(str(cap))
        assert poly
        den=2**34
        ai,aj=(Q(round(proposal["planes"][k*3+l]*den),den)for l in (0,1))
        ci=max(w[0]*x*x+w[1]*y*y-ai*x-aj*y for x,y in poly)
        for t in range(16):
            normal[t]+=ai*axes[i][t]/scales[0]+aj*axes[j][t]/scales[1]
        constant+=ci-sum(w)-ai*mid[i]/scales[0]-aj*mid[j]/scales[1]
        receipts.append({"pair":[i,j],"caps":rows,"slopes":[str(ai),str(aj)],"intercept":str(ci)})
        print("pair",i,j,"caps",list(map(float,map(Q,rows))),"vertices",len(poly),flush=True)
    upper=(query(support,proposal["outside_query"],normal,constraints)+enclose(constant)).upper()
    matched_intercept=Q(price["intercept"])
    assert matched_intercept==Q(".068494229485")
    print("with matched intercept",float(upper+enclose(matched_intercept)))
    print("outside",float(upper),"time",perf_counter()-start)
    upper_gate=Q(int((upper*2**36).ceil().unique_fmpz())+1,2**36)
    assert upper<enclose(upper_gate)
    passes_face=bool(face and upper_gate<Q(face))
    if face:
        print("full leaf gate",face,"proved",passes_face,flush=True)
    full_leaf_upper=(Q(face) if passes_face else None) if face else upper_gate
    assert upper<enclose(Q(proposal["outside_guard"]))
    assert full_leaf_upper is not None
    return {"outside_dyadic":str(upper_gate),"full_leaf_upper":str(full_leaf_upper) if full_leaf_upper is not None else None,"mesh":mesh,"radial_order":order,"leaf":proposal["id"],"planes":receipts,
            "upper":str(upper)}


def sharper_coefficients(state,price,lo,hi):
    ctx.prec=300
    centers=RAY.template_centers(price)
    factors=(Q(".804"),)*3+(Q(".799"),)*3
    old_d=tuple(map(Q,state["q_diagonal"]))
    old_ell=tuple(map(Q,state["ell"]))
    assert old_d[10:]==(Q(1),)*6
    centers_q=tuple(Q(round(float(c)*10**10),10**10) for c in centers)
    assert all(abs(c-enclose(q)).upper()<enclose(Q("1e-10")) for c,q in zip(centers,centers_q,strict=True))
    ell=old_ell[:10]+tuple(p+2*(1-f)*c for p,f,c in zip(old_ell[10:],factors,centers_q,strict=True))
    const=-sum((1-f)*c*c for f,c in zip(factors,centers_q,strict=True))
    for f,c,l,u in zip(factors,centers_q,lo[10:],hi[10:],strict=True):
        e=Q("1e-10")
        const+=(1-f)*e*(2*max(abs(l-c),abs(u-c))+e)
    return old_d[:10]+factors,ell,const

def verify_bundle(packet, *, full=False, state=None, price=None):
    ctx.prec=300
    assert packet["schema"]==1
    canonical=Path(COVER.__file__).resolve().parent
    if state is None:
        with lzma.open(canonical/"three_cell_d900_rank_ray_head_0920.json.xz","rt") as file:
            state=json.load(file)
    if price is None:
        price=json.loads((canonical/"three_cell_d900_rank_ray_price_0920.json").read_text())
    assert state["dual_scale"]==2**34 and state["diagonal_order"]==186
    assert Q(price["rate"])==R==Q(".920") and state["region"]=="ray-negative"
    assert price["resolution"][3]==186
    axes,_,_=COVER.verify_quadratic(state,price)
    if full:
        _,diag,ell=COVER.verify_quadratic(state,price)
        RAY.sharper_quadratic(ell,diag,price)
        RAY.price_intercept(price,tuple(price["resolution"]))
        ctx.prec=300
        RAY.reconstruct_boxes(state,axes,make_support(72,128),RAY.geometry(state))
    results={}
    for row in packet["rows"]:
        leaf=row["id"]
        assert leaf not in results
        results[leaf]=verify(state,price,row,mesh=72,order=128)
    assert set(results)=={418,562,438,513,514,627,456,466}
    gate=Q("-.0694943")
    assert all(Q(v["full_leaf_upper"])<=gate for v in results.values())
    margin=-gate-Q(price["intercept"])
    print("Joint pair leaves:",len(results),"strict whole-leaf rate-.920 reserve:",float(margin))
    assert RAY.verify_d900_piecewise_chord(Q(".000126126"),RAY.RESERVE)>0
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="also replay the inherited price, rank and root inputs")
    parser.add_argument("--input",type=Path,default=Path(__file__).with_name("three_cell_d900_joint_pair_envelopes_0920.json.xz"))
    args=parser.parse_args()
    with lzma.open(args.input,"rt") as file:
        verify_bundle(json.load(file),full=args.full)


if __name__=="__main__":
    main()
