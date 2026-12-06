"""Verify local prices on exact oriented head boxes in the negative ray."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from pathlib import Path
from flint import arb,ctx
import check_three_cell_d900_rank_ray_0920 as RAY

import check_three_cell_d900_rank_low_classifier_0920 as COVER
from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord


def exact_box(state, leaf):
    return tuple(map(COVER.parse,state["axes"])),RAY.split_boxes(state)[1][leaf]


def verify_root(state,support):
    axes=tuple(map(COVER.parse,state["axes"]))
    RAY.reconstruct_boxes(state,axes,support,RAY.geometry(state))


def query(state, price,support):
    leaf=price["domain_leaf"]
    axes,(lo,hi)=exact_box(state,leaf)
    eta=tuple(tuple(Q(a,2**24)for a in row)for row in price["price"]["eta"])
    gamma=tuple(Q(a,2**24)for u in price["phase_price"]for a in u)
    ell=tuple(row[i]-row[i+1]for row in eta for i in range(2))+gamma
    actual=dict(state,ell=list(map(str,ell)))
    _,diagonal,ell=COVER.verify_quadratic(actual,price)
    assert state["diagonal_order"]==186
    assert tuple(price["resolution"])[3]==state["diagonal_order"]
    den=state["dual_scale"]
    assert den==2**34
    base=tuple((tuple(map(Q,v)),Q(b))for v,b in state["base_queries"])
    constraints=base+tuple(zip(axes,hi,strict=True))+tuple(
        (tuple(-a for a in v),-b)for v,b in zip(axes,lo,strict=True))
    if price.get("sharper_rank"):
        original_diagonal=diagonal
        diagonal,ell,const_shift,rational,radii=RAY.sharper_quadratic(ell,diagonal,price)
        error=sum(enclose(1-f)*e*(enclose(2*max(abs(l-c),abs(u-c)))+e)
              for f,e,l,u,c in zip(diagonal[10:],radii,lo[10:],hi[10:],rational,strict=True))
    else:
        original_diagonal=diagonal
        const_shift=Q(0)
        error=arb(0)
    if price.get("conditional_caps"):
        q_axes=tuple(tuple(map(Q,u))for u in price["q_axes"])
        q_diag=tuple(map(Q,price["q_diagonal"]))
        q_lo,q_hi=(tuple(map(Q,u))for u in price["q_interval"])
        assert len(q_axes)==len(q_diag)==len(q_lo)==len(q_hi)==16
        assert all(w>0 for w in q_diag)
        def entry(m,d,i,j):
            return sum(w*v[i]*v[j]for w,v in zip(d,m,strict=True))
        assert all(entry(q_axes,q_diag,i,j)==entry(axes,diagonal,i,j)
                   for i in range(16)for j in range(16))
        caps={}
        for rec in price["conditional_caps"]:
            j,sg=rec["axis"],rec["sign"]
            assert 0<=j<16 and sg in (-1,1) and (j,sg) not in caps
            assert tuple(map(Q,rec["direction"]))==tuple(sg*w for w in q_axes[j])
            value=Q(rec["bound"])
            assert COVER.replay_query(support,rec,constraints,den)<=enclose(value),(j,sg,value)
            caps[j,sg]=value
        for j in range(16):
            assert q_lo[j]<q_hi[j]
            lower_ok=(q_axes[j]==axes[j] and lo[j]>=q_lo[j]) or caps.get((j,-1),-q_lo[j]+1)<=-q_lo[j]
            upper_ok=(q_axes[j]==axes[j] and hi[j]<=q_hi[j]) or caps.get((j,1),q_hi[j]+1)<=q_hi[j]
            assert lower_ok and upper_ok
    else:
        q_axes,q_diag,q_lo,q_hi=axes,diagonal,lo,hi
    direction=tuple(a+sum(d*(q_lo[i]+q_hi[i])*q_axes[i][j] for i,d in enumerate(q_diag))
                    for j,a in enumerate(ell))
    constant=const_shift-sum(d*a*b for a,b,d in zip(q_lo,q_hi,q_diag,strict=True))
    request=dict(price["support_receipt"],direction=list(map(str,direction)))
    return original_diagonal,request,constraints,den,constant,error


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--head",type=Path,default=source/"three_cell_d900_rank_ray_head_0920.json.xz")
    parser.add_argument("--price",nargs="+",type=Path,default=[source/"three_cell_d900_rank_ray_local_prices_0920.json.xz"])
    parser.add_argument("--full-price",action="store_true")
    parser.add_argument("--leaf-margin",default=".000900")
    parser.add_argument("--width",type=int,default=72)
    parser.add_argument("--radial",type=int,default=128)
    args=parser.parse_args()
    if args.head.suffix==".xz":
        with lzma.open(args.head,"rt") as file:
            state=json.load(file)
    else:
        state=json.loads(args.head.read_text())
    ctx.prec=300
    support=COVER.JointSupport(args.width,args.radial,186)
    verify_root(state,support)
    rb=Q(args.leaf_margin)
    packets=[]
    for path in args.price:
        if path.suffix==".xz":
            with lzma.open(path,"rt") as file:
                records=json.load(file)
        else:
            records=json.loads(path.read_text())
        packets.extend(records if isinstance(records,list) else [records])
    accepted=set()
    for price in packets:
        if "resolution" not in price:
            price["resolution"]=[486,756,198,186,18]
        a,req,planes,den,c,err=query(state,price,support)
        assert all(w>=r.alpha for j,r in enumerate(support.rank)for w in a[4+3*j:7+3*j])
        assert a[10:]==(Q(1),)*6
        ub=COVER.replay_query(support,req,planes,den)+enclose(c)+err
        print("leaf",price["domain_leaf"],"outside upper",float(ub.upper()),flush=True)
        if "intercept" not in price:
            assert not args.full_price
            continue
        if args.full_price:
            price_intercept(price,tuple(price["resolution"]))
        val=(ub+enclose(Q(price["intercept"]))).upper()
        print("leaf",price["domain_leaf"],".920 gain upper",float(val),flush=True)
        if rb>0:
            assert val<enclose(-rb)
            accepted.add(price["domain_leaf"])
            surplus=verify_d900_piecewise_chord(Q(".000126126"),rb)
            print("same-profile scaled chord on leaf",price["domain_leaf"],"reserve",float(surplus),flush=True)

    parents={child:parent for parent,a,b,*_ in state["cut_history"] for child in (a,b)}
    def covered(node):
        while node not in accepted:
            if node not in parents:
                return False
            node=parents[node]
        return True
    count=sum(covered(row["id"])for row in state["frontier"])
    if args.price==[source/"three_cell_d900_rank_ray_local_prices_0920.json.xz"] and rb==Q(".000900"):
        assert count==31
    print("verified terminal boxes",count,flush=True)

if __name__=="__main__":
    main()
