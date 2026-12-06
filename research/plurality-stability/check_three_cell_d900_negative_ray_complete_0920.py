"""Verify the full negative-ray comparison with a common Gaussian support bank."""
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path
import lzma

from flint import ctx
import check_three_cell_d900_rank_low_classifier_0920 as COVER
import check_three_cell_d900_rank_ray_0920 as RAY
import check_three_cell_d900_joint_pair_envelopes_0920 as PAIR
from check_three_cell_radial_angular_prices import enclose

ROOT=Path(__file__).resolve().parent
B=2**36
ZERO=Q(0)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))

def inverse(matrix):
    n=len(matrix)
    aug=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    for j in range(n):
        pos=next(i for i in range(j,n) if aug[i][j])
        aug[j],aug[pos]=aug[pos],aug[j]
        p=aug[j][j]
        aug[j]=[x/p for x in aug[j]]
        for k in range(n):
            if k!=j and aug[k][j]:
                p=aug[k][j]
                aug[k]=[x-p*y for x,y in zip(aug[k],aug[j],strict=True)]
    return tuple(tuple(row[n:])for row in aug)

def support_bound(direction, witness, planes, lo, hi):
    response=list(direction)
    overhead=ZERO
    used=set()
    for i,l in witness["a"]:
        assert 0<=i<len(planes) and i not in used
        used.add(i)
        assert isinstance(l,int)
        weight=Q(l,B)
        assert weight>=0
        if not weight:
            continue
        vector,cap=planes[i]
        response=[x-weight*y for x,y in zip(response,vector,strict=True)]
        overhead+=weight*cap
    assert len(response)==len(lo)==len(hi)
    # The residual includes all effects of rounding the multipliers.
    # Bound it over the current rational coordinate intervals.
    return overhead+sum(max(l*v,u*v)for l,u,v in zip(lo,hi,response,strict=True))

def replay(records,bank,*,full_price=False):
    ctx.prec=420
    state,price=RAY.load_inputs()
    if full_price:
        RAY.price_intercept(price,tuple(price["resolution"]))
        ctx.prec=420
    axes,d,ell=COVER.verify_quadratic(state,price)
    support=COVER.JointSupport(state["width_order"],state["radial_order"],RAY.ORDER)
    assert all(x>=probe.alpha for i,probe in enumerate(support.rank)for x in d[4+3*i:7+3*i])
    base=RAY.geometry(state)
    boxes=RAY.reconstruct_boxes(state,axes,support,base)
    diag,linear,fixed,centers,errors=RAY.sharper_quadratic(ell,d,price)
    assert (diag,linear,fixed,centers)==(COVER.parse(bank["new_diag"]),COVER.parse(bank["new_ell"]),
                                        Q(bank["fixed"]),COVER.parse(bank["centers"]))
    radius=Q(bank["center_radius_bound"])
    fixed+=Q(price["intercept"])+radius
    inv=inverse(axes)
    columns=tuple(zip(*inv,strict=True))
    def in_axes(direction):
        return tuple(dot(direction,v)for v in columns)
    ell_z=in_axes(linear)
    stored=set()
    planes0=[(in_axes(direction),c)for direction,c in base]
    for row in bank["caps"]:
        v,c,_=row["cap"]
        planes0.append((in_axes(COVER.parse(v)),Q(c)))
    accepted=set()
    for s,record in records.items():
        kid=int(s)
        lo,hi=boxes[kid]
        err=sum(enclose(1-f)*e*(enclose(2*max(abs(l-r),abs(u-r)))+e)
                for f,l,u,r,e in zip(diag[10:],lo[10:],hi[10:],centers,errors,strict=True))
        assert err<enclose(radius)
        planes=planes0[:]
        final_vars=[]
        for count,part in enumerate(record):
            assert bool("contract" in part)==(count<len(record)-1)
            slope=tuple(p+q*(l+u)for p,q,l,u in zip(ell_z,diag,lo,hi,strict=True))
            const=fixed-sum(q*l*u for q,l,u in zip(diag,lo,hi,strict=True))
            if "contract" not in part:
                val=support_bound(slope,part["dual"],planes,lo,hi)+const
                final_vars.append(part["dual"])
                assert val<-RAY.RESERVE,(kid,float(val))
                accepted.add(kid)
                for w in final_vars:
                    stored.update(i-len(base) for i,a in w["a"]
                                  if len(base)<=i<len(planes0) and a>0)
                break
            planes.append((tuple(-v for v in slope),const+RAY.RESERVE))
            target=record[count+1]
            newlo,newhi=(tuple(map(Q,target[k])) for k in ("lo","hi"))
            lows,highs=list(lo),list(hi)
            for s_i,(neg,pos) in part["contract"].items():
                i=int(s_i)
                eneg=tuple(Q(-int(i==j))for j in range(len(diag)))
                epos=tuple(-p for p in eneg)
                l=-support_bound(eneg,neg,planes,lo,hi)
                u=support_bound(epos,pos,planes,lo,hi)
                if newlo[i]>lo[i]:
                    lows[i]=max(lo[i],min(newlo[i],l))
                if newhi[i]<hi[i]:
                    highs[i]=min(hi[i],max(newhi[i],u))
                final_vars.extend((neg,pos))
            lo,hi=tuple(lows),tuple(highs)
            assert all(l<u for l,u in zip(lo,hi,strict=True))

    assert len(accepted)==230
    for i in sorted(stored):
        v,c,x=bank["caps"][i]["cap"]
        assert support.upper(COVER.parse(v),COVER.parse(x))<enclose(Q(c))
    print("Contracted leaves",len(accepted),"Gaussian caps replayed",len(stored),flush=True)

    # Recheck the other common-price leaves in the same ambient tree.
    uncontracted=set(state["closed"])
    assert not accepted & uncontracted and len(uncontracted)==209
    den=state["dual_scale"]
    for cell in state["frontier"]:
        i=cell["id"]
        if i in uncontracted:
            lo,hi=boxes[i]
            upper=RAY.sharper_leaf_upper(support,cell,axes,lo,hi,base,den,price,
                                         (diag,linear,fixed-Q(price["intercept"])-radius,centers,errors))
            assert upper<enclose(-RAY.RESERVE),(i,upper)

    with lzma.open(ROOT/"three_cell_d900_joint_pair_envelopes_0920.json.xz","rt") as source:
        pair_bounds=PAIR.verify_bundle(json.load(source))
    paired={
        i for i,v in pair_bounds.items()
        if Q(v["full_leaf_upper"])+Q(price["intercept"])<-RAY.RESERVE
    }
    assert set(boxes)==accepted|uncontracted|paired
    slack=RAY.verify_d900_piecewise_chord(Q(".000126126"),RAY.RESERVE)
    print("Complete negative ray",len(boxes),"leaves, uncovered 0; normalized chord surplus",
          float(slack),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    with lzma.open(ROOT/"three_cell_d900_negative_ray_cap_bank_0920.json.xz","rt") as source:
        packet=json.load(source)
    assert packet["schema"]==1
    replay(packet["records"],packet["bank"],full_price=args.full_price)


if __name__=="__main__":
    main()
