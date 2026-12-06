"""Replay the .892 endpoint prices on the complete Low and Ray first boxes."""
from fractions import Fraction as Q
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import chain, product
from flint import ctx
from check_three_cell_d900_exterior_0892 import INPUT, RIGHT, ancestor
from check_three_cell_d900_corner_head_support import clip
from check_three_cell_d900_joint_moment_0920 import directions

BOXES={
    "low":(("-.172",".201","-.166",".196"),".0006994055"),
    "ray":(("-.208",".229","-.106",".125"),".000126126"),
}

def raw_indices(recipe):
    method,index,*args=recipe
    yield index
    if method in ("mix","mix_tau","mix_tau_perm"):
        yield args[0]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("region",choices=tuple(BOXES))
    parser.add_argument("--workers",type=int,default=5)
    args=parser.parse_args()
    data=ancestor.load(INPUT)
    physical=tuple(Q(x,2**24)*Q(".9")**j for j,x in enumerate(ancestor.DIRECTION,1))
    first=directions()[0]
    assert first[:len(physical)]==physical and not any(first[len(physical):])
    endpoints,minimum=BOXES[args.region]
    caps=tuple(map(Q,endpoints))
    def region(path):
        pts=ancestor.old_full.reconstruct(path)
        for z,cap in zip(((-1,0),(1,0),(0,-1),(0,1)),caps,strict=True):
            pts=clip(pts,z,cap) if pts else []
        return pts
    assert all(not region(path)for path in data["inner"])
    relevant=[(path,k,pts)for path,_,k,method,*_ in data["outer"] if (pts:=region(path))]
    assert relevant and all(isinstance(k,int)for path,k,pts in relevant)
    indices=sorted({k for _,k,_ in relevant})
    raw=sorted(set(chain.from_iterable(raw_indices(data["recipes"][k])for k in indices)))
    print("reserve",args.region,"leaves",len(relevant),"recipes",indices,"raw",raw,flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        replayed=list(pool.map(ancestor.evaluate,((RIGHT,data["raw"][k])for k in raw)))
    constants=[Q(0) for _ in data["raw"]]
    for k,c in zip(raw,replayed,strict=True):
        constants[k]=c
    ctx.prec=220
    bank=dict(zip(indices,ancestor.old_full.make_price_bank(RIGHT,data["raw"],constants,
              [data["recipes"][k]for k in indices]),strict=True))
    def upper(k,pts):
        c,t,eta=bank[k]
        return max(c+t*ancestor.energy(w)+sum(x*y for x,y in zip(eta,ancestor.label(w),strict=True)) for w in pts)
    worst=max((upper(k,pts),path,k)for path,k,pts in relevant)
    assert worst[0]<-Q(minimum)
    print("directed upper",float(worst[0]),"worst leaf",worst[1:],flush=True)
    if args.region=="ray":
        from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
        surplus=verify_d900_piecewise_chord(Q(minimum),Q(".000900"))
        assert surplus>Q(".00000924")
        print("join if .920 deficit is .000900, normalized surplus",float(surplus),flush=True)
        subregions=(
            ("lower y1",(((0,1),".114"),),".0010090",".000200"),
            ("lower x1 and upper y1",(((1,0),".209"),((0,-1),"-.124")),".0003919",".000500"),
        )
        for name,cuts,left,right in subregions:
            leaves=[]
            for path,k,polygon in relevant:
                for direction,c in cuts:
                    polygon=clip(polygon,direction,Q(c)) if polygon else ()
                if polygon:
                    leaves.append(upper(k,polygon))
            assert leaves and max(leaves)<-Q(left)
            joined=verify_d900_piecewise_chord(Q(left),Q(right))
            print(name,"left reserve",left,"right requirement",right,
                  "normalized surplus",float(joined),flush=True)

        # Recipe 121 is valid on the entire first-head rectangle. Its
        # exact Gaussian intercept was already evaluated above.
        assert data["recipes"][121]==["raw",47] and bank[121][1]>=0
        for name,xl,yl,left,right in (
            ("single price on the full ray rectangle",".208",".106",
             ".000607",".000300"),
            ("single price on the upper-right ray corner",".227",".124",
             ".001030",".000100"),
        ):
            corners=tuple(product((Q(xl),Q(".229")),(Q(yl),Q(".125"))))
            value=upper(121,corners)
            assert value<-Q(left)
            joined=verify_d900_piecewise_chord(Q(left),Q(right))
            print(name,"directed upper",float(value),"right requirement",right,
                  "normalized surplus",float(joined),flush=True)

if __name__=="__main__":
    main()
