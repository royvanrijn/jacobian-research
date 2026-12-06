"""Directed replay of the high positive D900 ray."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import ctx

import check_three_cell_d900_rank_low_classifier_0920 as COVER
import check_three_cell_d900_rank_ray_0920 as RAY
from check_three_cell_d900_negative_ray_complete_0920 import inverse, support_bound
from check_three_cell_radial_angular_prices import enclose


ROOT=Path(__file__).resolve().parent
ZERO=Q(0)
CENTER_ERROR=Q("1e-8")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def load_xz(name):
    with lzma.open(ROOT/name,"rt") as source:
        return json.load(source)


def positive_geometry(ph,old_state):
    old_rows=RAY.geometry(old_state)
    expect=list(old_rows)
    axis=tuple(Q(i==2)for i in range(16))
    assert expect[5]==(axis,Q(0))
    expect[5]=(tuple(-x for x in axis),Q(0))
    # On y2 >= .14 the stored oblique cap is redundant. A directed
    # radial support already bounds x2 below the threshold .666.
    assert any(v==axis and c<Q(".666") for v,c in old_rows[6:])
    expect.append((tuple(Q(-int(i==3))for i in range(16)),Q("-.14")))
    actual=tuple((COVER.parse(v),Q(c))for v,c in ph["geometry"])
    assert actual==tuple(expect)
    return actual

def positive_boxes(ph,support,geometry,axes):
    den=ph["dual_scale"]
    root_lo,root_hi=map(COVER.parse,ph["root_bounds"])
    for j,(neg,pos) in enumerate(ph["axis_receipts"]):
        assert root_lo[j]<root_hi[j]
        assert COVER.parse(neg["direction"])==tuple(-v for v in axes[j])
        assert COVER.parse(pos["direction"])==axes[j]
        assert COVER.replay_query(support,neg,geometry,den)<=enclose(-root_lo[j])
        assert COVER.replay_query(support,pos,geometry,den)<=enclose(root_hi[j])
    boxes={0:(root_lo,root_hi)}
    for parent,left,right,i,cut in ph["splits"]:
        lo,hi=boxes.pop(parent)
        cut=Q(cut)
        assert lo[i]<cut<hi[i] and left!=right and left not in boxes and right not in boxes
        l0,l1=list(lo),list(hi)
        l0[i]=l1[i]=cut
        boxes[left]=lo,tuple(l1)
        boxes[right]=tuple(l0),hi
    assert set(boxes)=={row["id"]for row in ph["frontier"]} and len(boxes)==424
    return (root_lo,root_hi),boxes


def prices_and_terms(packet,state,negative,axes,root,support,full_price):
    """Put all six upper prices in the same sharper quadratic form."""
    prices=list(packet["prices"])
    prices.insert(2,negative)
    diag=None
    rows=[]
    for price in prices:
        if full_price:
            RAY.price_intercept(price,tuple(price["resolution"]))
            ctx.prec=420
        eta=tuple(tuple(Q(a,2**24)for a in row)for row in price["price"]["eta"])
        gamma=tuple(Q(a,2**24)for u in price["phase_price"]for a in u)
        ell=tuple(row[i]-row[i+1]for row in eta for i in range(2))+gamma
        actual=dict(state,ell=list(map(str,ell)))
        price_axes,d,ell=COVER.verify_quadratic(actual,price)
        assert price_axes==axes
        assert Q(price["rate"])==RAY.R and price["resolution"][3]==RAY.ORDER
        assert all(w>=probe.alpha for j,probe in enumerate(support.rank)for w in d[4+3*j:7+3*j])
        d1,ell1,fixed,centers,errors=RAY.sharper_quadratic(ell,d,price)
        if diag is None:
            diag=d1
        else:
            assert diag==d1
        error=sum(enclose(1-f)*e*(enclose(2*max(abs(l-r),abs(u-r)))+e)
              for f,l,u,r,e in zip(diag[10:],root[0][10:],root[1][10:],centers,errors,strict=True))
        assert error<enclose(CENTER_ERROR)
        rows.append((ell1,fixed+Q(price["intercept"])+CENTER_ERROR))
    return diag,rows


def static_replay(packet,boxes,geometry,axes,diag,terms,support):
    accepted=set()
    den=packet["head"]["dual_scale"]
    for row in packet["first_prices"]:
        kid=row["id"]
        assert kid not in accepted
        lo,hi=boxes[kid]
        planes=RAY.leaf_constraints(geometry,axes,lo,hi)
        witness=dict(row["query"])
        if row.get("infeasible"):
            assert COVER.parse(witness["direction"])==(ZERO,)*16
            assert COVER.replay_query(support,witness,planes,den)<0
        else:
            ell,fixed=terms[row["price"]]
            direction=tuple(p+sum(d*(l+u)*a[j]for d,l,u,a in zip(diag,lo,hi,axes,strict=True))
                            for j,p in enumerate(ell))
            witness["direction"]=list(map(str,direction))
            value=COVER.replay_query(support,witness,planes,den)+enclose(
                  fixed-sum(d*l*u for d,l,u in zip(diag,lo,hi,strict=True)))
            assert value<enclose(-RAY.RESERVE),(kid,value)
        accepted.add(kid)
    assert len(accepted)==35
    for row in packet["blends"]:
        kid=row["leaf"]
        assert kid not in accepted
        lo,hi=boxes[kid]
        planes=RAY.leaf_constraints(geometry,axes,lo,hi)
        upper,full=terms[1],terms[0]
        alpha=Q(row["blend"])
        assert 0<=alpha<=1
        ell=tuple((1-alpha)*x+alpha*y for x,y in zip(upper[0],full[0],strict=True))
        fixed=(1-alpha)*upper[1]+alpha*full[1]
        direction=tuple(p+sum(d*(l+u)*a[j]for d,l,u,a in zip(diag,lo,hi,axes,strict=True))
                        for j,p in enumerate(ell))
        witness=dict(row["query"],direction=list(map(str,direction)))
        value=COVER.replay_query(support,witness,planes,den)+enclose(
              fixed-sum(d*l*u for d,l,u in zip(diag,lo,hi,strict=True)))
        assert value<enclose(-RAY.RESERVE),(kid,value)
        accepted.add(kid)
    assert len(accepted)==63
    return accepted


def contracted_replay(packet,geometry,axes,diag,terms,support,root,boxes):
    old=load_xz("three_cell_d900_negative_ray_cap_bank_0920.json.xz")["bank"]
    old_caps=[row["cap"]for row in old["caps"]]
    all_caps=old_caps+packet["learned"]
    columns=tuple(zip(*inverse(axes),strict=True))

    def in_axes(direction):
        return tuple(dot(direction,v)for v in columns)

    combined=list(geometry)+[(COVER.parse(v),Q(c))for v,c,_ in all_caps]
    planes0=[(in_axes(v)+(ZERO,),c)for v,c in combined]
    epigraphs=[]
    rootlo,roothi=root
    for ell,c in terms:
        slope=in_axes(ell)
        assert -1<c+sum(min(k*l,k*u)for k,l,u in zip(slope,rootlo,roothi,strict=True))
        assert c+sum(max(k*l,k*u)for k,l,u in zip(slope,rootlo,roothi,strict=True))<1
        epigraphs.append((tuple(-x for x in slope)+(Q(1),),c))
    initial=planes0+epigraphs
    accepted=set()
    used=set()
    for leaf,stages in packet["closed"]:
        assert leaf not in accepted
        lo,hi=boxes[leaf]
        planes=initial[:]
        indices=set()
        assert stages
        for cnt,step in enumerate(stages):
            slope=tuple(d*(l+u)for d,l,u in zip(diag,lo,hi,strict=True))+(Q(1),)
            constant=-sum(d*l*u for d,l,u in zip(diag,lo,hi,strict=True))
            lo17,hi17=lo+(Q(-1),),hi+(Q(1),)
            if "farkas" in step:
                assert cnt==len(stages)-1
                val=support_bound((ZERO,)*17,step["farkas"],planes,lo17,hi17)
                indices.update(i for i,m in step["farkas"]["a"]if m>0)
                assert val<0,(leaf,"farkas",val)
                break
            if cnt==len(stages)-1:
                result=support_bound(slope,step["dual"],planes,lo17,hi17)+constant
                indices.update(i for i,m in step["dual"]["a"]if m>0)
                assert result<-RAY.RESERVE,(leaf,result)
                break
            planes.append((tuple(-x for x in slope),constant+RAY.RESERVE))
            target=stages[cnt+1]
            wantlo,wanthi=(COVER.parse(target[k])for k in ("lo","hi"))
            low,high=list(lo),list(hi)
            for s,(neg,pos) in step["cuts"].items():
                i=int(s)
                eneg=tuple(Q(-int(i==j))for j in range(17))
                epos=tuple(-x for x in eneg)
                l=-support_bound(eneg,neg,planes,lo17,hi17)
                u=support_bound(epos,pos,planes,lo17,hi17)
                if wantlo[i]>lo[i]:
                    low[i]=max(lo[i],min(wantlo[i],l))
                if wanthi[i]<hi[i]:
                    high[i]=min(hi[i],max(wanthi[i],u))
                for rr in (neg,pos):
                    indices.update(k for k,m in rr["a"]if m>0)
            lo,hi=tuple(low),tuple(high)
            assert all(l<u for l,u in zip(lo,hi,strict=True))
        accepted.add(leaf)
        used.update(i-len(geometry)for i in indices if len(geometry)<=i<len(planes0))

    assert len(accepted)==388
    new_support=COVER.JointSupport(48,108,RAY.ORDER)
    for i in sorted(used):
        v,c,x=all_caps[i]
        engine=support if i<len(old_caps) else new_support
        assert engine.upper(COVER.parse(v),COVER.parse(x))<enclose(Q(c)),i
    print("Contracted epigraph leaves",len(accepted),"directed Gaussian caps",len(used),flush=True)
    return accepted


def replay(packet,*,full_price=False):
    ctx.prec=420
    state,negative=RAY.load_inputs()
    ph=packet["head"]
    axes=tuple(COVER.parse(r)for r in state["axes"])
    assert axes==tuple(COVER.parse(r)for r in ph["axes"])
    geometry=positive_geometry(ph,state)
    support=COVER.JointSupport(72,128,RAY.ORDER)
    root,boxes=positive_boxes(ph,support,geometry,axes)
    diag,terms=prices_and_terms(packet,state,negative,axes,root,support,full_price)
    old=static_replay(packet,boxes,geometry,axes,diag,terms,support)
    all_ids={0}|{k for _,a,b,*_ in ph["splits"]for k in (a,b)}
    for parent,left,right,i,cut in packet["splits"]:
        assert parent not in old
        lo,hi=boxes.pop(parent)
        cut=Q(cut)
        assert lo[i]<cut<hi[i] and left!=right and left not in all_ids and right not in all_ids
        l0,l1=list(lo),list(hi)
        l0[i]=l1[i]=cut
        boxes[left]=lo,tuple(l1)
        boxes[right]=tuple(l0),hi
        all_ids.update((left,right))
    new=contracted_replay(packet,geometry,axes,diag,terms,support,root,boxes)
    assert not old&new and old|new==set(boxes) and len(boxes)==451
    surplus=RAY.verify_d900_piecewise_chord(Q(".000126126"),RAY.RESERVE)
    print("Complete high positive ray",len(boxes),"leaves, uncovered 0; normalized chord surplus",
          float(surplus),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    packet=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")
    assert packet["schema"]==1
    replay(packet,full_price=args.full_price)


if __name__=="__main__":
    main()
