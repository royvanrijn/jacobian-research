"""Verify repeated angular-projection guards on two positive-ray ancestors."""
import argparse
import json
import lzma
from functools import lru_cache
from pathlib import Path
from time import perf_counter

from fractions import Fraction as Q
from flint import ctx
from check_three_cell_d900_rank_low_classifier_0920 import JointSupport, replay_query
from check_three_cell_radial_angular_prices import enclose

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


from check_three_cell_d900_rank_ray_0920 import template_centers
import check_three_cell_d900_rank_ray_0920 as RAY
import check_three_cell_d900_positive_ray_high_0920 as HIGH

q=lambda x:tuple(map(Q,x))


def boxes(state):
    lo,hi=tuple(map(q,state["root_bounds"]))
    nodes={0:(lo,hi)}
    for parent,left,right,i,point in state["splits"]:
        lo,hi=nodes[parent]
        w0,w1=list(lo),list(hi)
        w0[i]=w1[i]=Q(point)
        assert lo[i]<w0[i]<hi[i] and left!=right and left not in nodes and right not in nodes
        nodes[left]=lo,tuple(w1)
        nodes[right]=tuple(w0),hi
    return nodes


def coefficients(state,price,bank,lo,hi):
    ctx.prec=300
    assert Q(price["rate"])==Q(".920") and Q(price["c"])==Q(".92")
    base=tuple((q(v),Q(b)) for v,b in state["geometry"])
    axes=tuple(map(q,state["axes"]))
    diag=q(state["diagonal"])
    theta=tuple(map(q,price["theta"]))
    expected=tuple(tuple(theta[i//2][j//2]*(2 if i%2==j%2 else -1)for j in range(4))for i in range(4))
    assert all(sum(diag[k]*axes[k][i]*axes[k][j]for k in range(16))==(
        expected[i][j] if i<4 and j<4 else Q(".804") if i==j and 10<=i<13 else Q(".799") if i==j and i>=13 else
        diag[i] if i==j and 4<=i<10 else Q(0)) for i in range(16)for j in range(16))
    assert all(di>0 for di in diag) and diag[10:]==(Q(".804"),)*3+(Q(".799"),)*3
    rad=tuple(tuple(Q(a,2**24)for a in row)for row in price["price"]["eta"])
    ang=tuple(Q(a,2**24)for u in price["phase_price"]for a in u)
    ell=tuple(row[i]-row[i+1]for row in rad for i in range(2))+ang
    cq=q(state["template_centers"][bank])
    true=template_centers(price)
    err=Q("1e-10")
    assert all(abs(c-enclose(p)).upper()<enclose(err)for c,p in zip(true,cq,strict=True))
    ell=ell[:10]+tuple(p+2*(1-f)*c for p,f,c in zip(ell[10:],diag[10:],cq,strict=True))
    constant=Q(price["intercept"])-sum((1-f)*c*c for f,c in zip(diag[10:],cq,strict=True))
    for j in range(10,16):
        lo_j=sum(min(axes[k][j]*lo[k],axes[k][j]*hi[k])for k in range(4,16))
        hi_j=sum(max(axes[k][j]*lo[k],axes[k][j]*hi[k])for k in range(4,16))
        constant+=(1-diag[j])*err*(2*max(abs(lo_j-cq[j-10]),abs(hi_j-cq[j-10]))+err)
    return axes,diag,ell,constant,base



def query(support,rec,normal,constraints):
    # The support computation is positively homogeneous. Preserve old guards
    # exactly and rescale only if the existing int64 overflow guard fires.
    for scale in (1,4,16,64,256):
        directions=list(str(a/scale)for a in normal)
        balances=list(str(Q(a)/scale)for a in rec["balance_multipliers"])
        scaled=dict(rec,direction=directions,balance_multipliers=balances)
        try:
            return scale*replay_query(support,scaled,constraints,scale*2**34)
        except AssertionError as error:
            traceback=error.__traceback__
            while traceback.tb_next is not None:
                traceback=traceback.tb_next
            if traceback.tb_frame.f_code.co_name!="dot_upper":
                raise
    raise ArithmeticError("support rescaling exceeded 256")



@lru_cache(maxsize=3)
def make_support(mesh,order):
    return JointSupport(mesh,order,186)


def verify(state,price,proposal,*,mesh,order):
    start=perf_counter()
    ctx.prec=300
    lo,hi=boxes(state)[proposal["id"]]
    axes,d,ell,fixed,base=coefficients(state,price,proposal["bank"],lo,hi)
    assert len(axes)==len(d)==len(ell)==16 and all(z>0 for z in d)
    mid=tuple((a+b)/2 for a,b in zip(lo,hi,strict=True))
    radius=tuple((b-a)/2 for a,b in zip(lo,hi,strict=True))
    constraints=base+tuple(zip(axes,hi,strict=True))+tuple(
        (tuple(-a for a in v),-l)for v,l in zip(axes,lo,strict=True))
    normal=[a+sum(w*(l+u)*v[j]for w,l,u,v in zip(d,lo,hi,axes,strict=True))
            for j,a in enumerate(ell)]
    constant=fixed-sum(w*l*u for w,l,u in zip(d,lo,hi,strict=True))
    face=proposal.get("face")
    if face:
        constraints=constraints+((tuple(-a for a in normal),constant-Q(face)),)
    constraints+=tuple((tuple(map(Q,a)),Q(b))for a,b in proposal.get("affine_input",[]))

    support=make_support(mesh,order)
    assert all(x>=r.alpha for m,r in enumerate(support.rank)for x in d[4+3*m:7+3*m])
    assert d[10:]==(Q(".804"),)*3+(Q(".799"),)*3
    receipts=[]
    pairs=tuple(tuple(p)for p in proposal["pairs"])
    assert len(set(i for pair in pairs for i in pair))==2*len(pairs)
    for k,((i,j),queries) in enumerate(zip(pairs,proposal["cap_queries"],strict=True)):
        assert 0<=i<j<16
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
    print("gain upper on tested set",float(upper),"time",perf_counter()-start)
    upper_gate=Q(int((upper*2**36).ceil().unique_fmpz())+1,2**36)
    assert upper<enclose(upper_gate)
    passes_face=bool(face and upper_gate<Q(face))
    if face:
        print("full leaf gate",face,"proved",passes_face,flush=True)
    full_leaf_upper=(Q(face) if passes_face else None) if face else upper_gate
    return {"outside_dyadic":str(upper_gate),"full_leaf_upper":str(full_leaf_upper) if full_leaf_upper is not None else None,"mesh":mesh,"radial_order":order,"leaf":proposal["id"],"planes":receipts,
            "upper":str(upper),"bank":proposal["bank"],"tag":proposal["tag"],
            "affine_guard":[[str(-a)for a in normal],str(constant-Q(face))] if face else None}



def replay_bundle(packet, *, full=False):
    ctx.prec=300
    state0,negative=RAY.load_inputs()
    high=HIGH.load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    ceiling_bank=HIGH.load_xz("three_cell_d900_negative_ray_cap_bank_0920.json.xz")["bank"]
    state=dict(high["head"],diagonal=ceiling_bank["new_diag"],template_centers=packet["template_centers"])
    prices=[high["prices"][1]]
    assert state["dual_scale"]==2**34
    axes=tuple(map(q,state["axes"]))
    if full:
        geometry=HIGH.positive_geometry(state,state0)
        support=make_support(72,128)
        root,_=HIGH.positive_boxes(state,support,geometry,axes)
        HIGH.prices_and_terms(high,state0,negative,axes,root,support,False)
        price=prices[0]
        RAY.price_intercept(price,tuple(price["resolution"]))
        ctx.prec=300
    verified={}
    for chain in packet["chains"]:
        leaf=chain["id"]
        assert leaf not in verified
        lower_guards=[]
        bank=chain["rounds"][0]["bank"]
        for stage,receipt in enumerate(chain["rounds"],1):
            assert receipt["id"]==leaf and receipt["bank"]==bank
            assert Q(receipt["face"])==Q(packet["gate"])
            assert receipt.get("affine_input",[])==lower_guards
            print("ancestor",leaf,"stage",stage,flush=True)
            out=verify(state,prices[bank],receipt,mesh=72,order=128)
            lower_guards.append(out["affine_guard"])
        assert Q(out["full_leaf_upper"])==Q(packet["gate"])
        verified[leaf]=out
    print("verified positive-ray boxes at .920",sorted(verified),flush=True)
    assert RAY.verify_d900_piecewise_chord(Q(".000126126"),RAY.RESERVE)>0
    return verified


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="also replay the inherited root and prices")
    parser.add_argument("--input",type=Path,default=Path(__file__).with_name("three_cell_d900_positive_ray_pair_chain_0920.json.xz"))
    cfg=parser.parse_args()
    with lzma.open(cfg.input,"rt") as f:
        replay_bundle(json.load(f),full=cfg.full)


if __name__=="__main__":
    main()
