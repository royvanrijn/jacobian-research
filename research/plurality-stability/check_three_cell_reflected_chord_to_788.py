"""Direct signed angular integration for the zero-reserve reflected chord."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import json
from unittest.mock import patch
from flint import arb,ctx
import check_three_cell_reflected_chord_to_786 as reflected_anchor
import check_three_cell_sharp_reflected_curvature as curv
from check_three_cell_two_anchor_curvature import flat, initial_row_data
from check_three_cell_signed_spectral_sine_support import square_enclosure as sq

ctx.prec=96
ex=curv.enclose
phi0=(2*arb.pi()).rsqrt()
bar=ex(Q(19,25))
left,right=Q(393,500),Q(197,250)
r,s=map(ex,(left,right))
u1,u2=r/(1-sq(r)).sqrt(),s/(1-sq(s)).sqrt()
u=u1.union(u2)
rowdata=initial_row_data(left,left)
d,kappa,row=rowdata
scale=(2*d).sqrt()

def phi(x): return phi0*(-sq(x)/2).exp()
def Phi(x): return (-x/arb(2).sqrt()).erfc()/2

def sinc(box):
    a=box.lower()
    b=box.upper()
    if not b<arb.pi():
        raise ValueError("Sinc monotonicity range exceeded")
    vmax=arb(1) if a<=0 else (a.sin()/a).upper()
    vmin=arb(1) if b<=0 else (b.sin()/b).lower()
    return vmin.union(vmax)

def terms(a,w,sgn,n):
    P=sq(phi0)*(-sq(a)/2).exp()
    total=arb(0)
    for j in range(n):
        X=ex(Q(j,n)).union(ex(Q(j+1,n)))
        v=w*X
        if not v.upper()<arb.pi():
            return arb(100)
        b,c=v.sin(),v.cos()
        value=sinc(v)*(P*c-a*sq(b)*phi(a*b)*Phi(a*c))
        theta=2*arb.pi()/3+sgn*v
        b,c=theta.sin(),theta.cos()
        b2,c2=sq(b),sq(c)
        M=phi(a*b)*Phi(a*c)
        K=a*b2*c*(sq(a)*b2-3)*M+P*(sq(a)*sq(b2)+c2-b2)
        A=ex(Q(2*j+1,2*n*n))
        B=ex(Q(2*n-2*j-1,2*n*n))
        total+=(A*value-B*K).upper()
    return total.upper()

def old(a,R):
    return curv.loss_curvature(a,R,Q(9,32))

def interval_radius(c,d):
    lo,hi=ex(c),ex(d)
    R=scale*lo.union(hi)
    a=u*R
    omega=(lo*row(lo)*(-kappa*sq(hi)).exp()/4).lower()
    if not omega>0:
        raise ValueError("Nonpositive radius row")
    if old(a,R)<bar*omega:
        return True,(old(a,R)/omega).upper(),0
    limit=(bar*omega/(2*arb.pi()*sq(R.upper()))).lower()
    # Coarse widths first. A failed trial is split with an exact full cover.
    stack=[(Q(j,16),Q(j+1,16),sign,0) for sign in (-1,1) for j in range(16)]
    vmax=arb(-100)
    calls=0
    while stack:
        lo,hi,sign,depth=stack.pop()
        width=(arb.pi()/3 if sign==-1 else 2*arb.pi()/3)*ex(lo).union(ex(hi))
        value=terms(a,width,sign,32 if depth<2 else 64)
        calls+=1
        if value<limit:
            vmax=max(vmax,value.upper())
        elif depth<3:
            mid=(lo+hi)/2
            stack.extend(((lo,mid,sign,depth+1),(mid,hi,sign,depth+1)))
        else:
            return False,value,calls
    cap = (2 * arb.pi() * sq(R.upper()) * max(vmax, arb(0)) / omega).upper()
    return True, cap, calls

def piece(c,d,dep=0):
    ok,cap,n=interval_radius(c,d)
    if ok:
        return [(str(c),str(d),str(cap.upper()),n)]
    if dep>4:
        raise ValueError(f"Uncovered signed curvature radius interval [{c},{d}], cap={cap}")
    m=(c+d)/2
    return piece(c,m,dep+1)+piece(m,d,dep+1)

def job(task):
    return piece(*task)

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one worker")
    core=arb(1)/20
    A=u*scale*core
    angular=phi0*ex(Q(9,32))*A+2*sq(phi0)
    low=(4*arb.pi()*sq(scale)*core*angular*(kappa*sq(core)).exp()/row[0]).upper()
    exterior=ex(flat.EXTERIOR_FLOOR)
    R=10*scale
    high=(old(u*R,R)/exterior).upper()
    if not (low<bar and high<bar and 10*r>7 and 3*sq(u2)<5
            and 200*3*sq(u.lower())*2*d/8>5
            and flat.flat_row_lower(arb(7))>exterior):
        raise ValueError("Core, exterior or tail guard failed")
    print("Signed curvature core/exterior",low,high,flush=True)
    split=[Q(1,20)+Q(j,100) for j in range(996)]
    assert split[-1]==10
    tasks=list(zip(split,split[1:]))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        result=[]
        for i,chunk in enumerate(pool.map(job,tasks,chunksize=4)):
            result.extend(chunk)
            if i%100==99:
                print("Verified radii parent cells",i+1,flush=True)
    expect=Q(1,20)
    for lo,hi,cap,count in result:
        if Q(lo)!=expect or not Q(lo)<Q(hi) or not arb(cap)<bar:
            raise ValueError("Truncated or nonfinite signed curvature cover")
        expect=Q(hi)
    if expect!=10:
        raise ValueError("Incomplete signed curvature cover")
    with patch.multiple(curv,RADIAL_BOUNDS=reflected_anchor.RADIAL,
                        JOINED_HEAD_BOUND=reflected_anchor.ANGULAR):
        curv.certify_blocks(rowdata,u1,u2,10_000)
        curv.check_joint_ratio()
    C=bar+ex(reflected_anchor.ANGULAR)
    charge=C*sq(u2-u1)/2
    margin=arb(1)/4000-charge
    if not margin>0:
        raise ValueError("The zero right reserve conditional join did not pass")
    if args.receipt is not None:
        args.receipt.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print("Completed conditional .786 to .788 zero-reserve chord at",C,"charge",charge,
          "margin",margin.lower(),"with",len(result),"radial cells",flush=True)

if __name__=="__main__":
    main()
