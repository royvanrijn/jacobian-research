"""Directed Gaussian support for radial and two weighted angular moments."""
import argparse,json
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter
from flint import arb,ctx
import numpy as np
from check_three_cell_d900_joint_moment_0920 import R,directions
from check_three_cell_radial_angular_price_band import END,TABLE_SCALE
from check_three_cell_radial_angular_price_cell import dyad
from check_three_cell_radial_angular_price_secants import prepare,dot_upper
from check_three_cell_radial_angular_prices import enclose

def parse(sequence):
    return tuple(map(Q,sequence))

def nonnegative(x):
    return max(arb(0),x.upper())

class JointSupport:
    def __init__(self,mesh,n,polar,ms):
        self.mesh=mesh
        self.n=n
        self.polar=polar
        self.mass=[enclose(a).union(enclose(b))for a,b in ms]
        self.pi=arb.pi()
        P,quad,tail,factors,_=prepare(R,R,Q(1),directions(),1,
            (Q(1),Q(0)),((Q(0),Q(1)),),n,polar,2)
        assert Q(END)==16
        assert polar in (186,190)
        self.angular_tail=[]
        for m in (1,2):
            rows=list(zip(range(m,polar+1,2),factors[m-1],strict=True))
            integrated=sum(f*quad[k-1][2] for k,f in rows)
            mm=self.mass[m-1]
            assert mm.lower()<=integrated and integrated<=mm.upper()
            self.mass[m-1]=integrated
            self.angular_tail.append(
                sum(f*quad[k-1][2]*quad[k-1][1] for k,f in rows).upper()/integrated)
        self.poly_tail=tail
        self.tail_e=(-arb(int(END))).exp()
        self.bounds=[]
        self.nodes=[]
        def dense(gs):
            return [sum(f*gs[k] for k,f in rows)
                    for m,rows in ((1,list(zip(range(1,polar+1,2),factors[0],strict=True))),
                                   (2,list(zip(range(2,polar+1,2),factors[1],strict=True))))]
        for i,p in enumerate(P):
            ste,w0,w1,rw,c0,c1,guard,F,Fpp,g,gpp,hpp,F0,F1,g0,g1,h0,h1,ri,ci=p
            if i==0:
                self.nodes.append((tuple(F0),tuple(dense(g0))))
            self.nodes.append((tuple(F1),tuple(dense(g1))))
            self.bounds.append((w0,w1,rw,tuple(abs(a).upper()for a in Fpp),
                                tuple(abs(a).upper()for a in dense(gpp))))
        wp=[Q(j,mesh)for j in range(mesh+1)]
        basis=[[enclose(x) for x in wp]]
        for m in (1,2):
            constant=enclose(Q(m,3)).sin_pi()
            basis.append([(m*enclose(x)).sin_pi()-constant for x in wp])
        self.widths=np.array([[dyad(a)for a in row]for row in basis],dtype=np.int64).transpose(0,2,1)
        self.grid=np.asarray([(i,j,mesh-i-j)for i in range(mesh+1)for j in range(mesh+1-i)]).T

    def upper(self,v,xi):
        rlin=(v[:2],v[2:4])
        dlin=(v[4:7],v[7:10])
        rprice=tuple(tuple(w for w in c)for c in ((rlin[0][0],rlin[1][0]),(Q(0),Q(0)),(-rlin[0][1],-rlin[1][1])))
        ap=tuple(tuple(enclose(a)/m for a in b)for b,m in zip(dlin,self.mass,strict=True))
        xs=[enclose(a)for a in xi]
        RP=tuple(tuple(map(enclose,r))for r in rprice)
        supports=[]
        for p,d in self.nodes:
            terms=[]
            for i,rs in enumerate(RP):
                terms.append(dot_upper((sum(a*b for a,b in zip(rs,p,strict=True))-xs[i],
                                       ap[0][i]*d[0],ap[1][i]*d[1]),self.widths))
            s=int(np.max(sum(row[indices]for row,indices in zip(terms,self.grid,strict=True))))
            supports.append(arb(s)/TABLE_SCALE**2)
        upper=sum(xs)/3
        rweight=[sum(abs(a)for a in row)for row in zip(*RP,strict=True)]
        aweight=[2*sum(abs(a)for a in row)for row in ap]
        for j,(w0,w1,rw,P2,D2) in enumerate(self.bounds):
            bend=sum(a*b for a,b in zip(rweight,P2,strict=True))+sum(a*b for a,b in zip(aweight,D2,strict=True))
            upper+=(w0*supports[j]+w1*supports[j+1]+rw*bend).upper()
        upper+=sum(a*b for a,b in zip(rweight,self.poly_tail,strict=True))
        upper+=2*sum(self.angular_tail[m]*enclose(sum(abs(a)for a in dlin[m]))for m in range(2))
        upper+=self.tail_e*sum(abs(a)for a in xs)
        # Coordinate oscillation on each mesh-simplex cell is at most 1/mesh.
        upper+=sum((m*self.pi)**2*enclose(sum(abs(a)for a in dlin[m-1]))for m in (1,2))/(8*self.mesh**2)
        return upper.upper()

def replay_query(check,rec,constraints,den):
    s=parse(rec["direction"])
    xi=parse(rec["balance_multipliers"])
    mult=rec["ineq_multipliers"]
    assert all(0<=i<len(constraints) and j>0 for i,j in mult)
    response=list(s)
    constant=Q(0)
    for i,j in mult:
        norm,cap=constraints[i]
        lam=Q(j,den)
        response=[x-lam*y for x,y in zip(response,norm,strict=True)]
        constant+=lam*cap
    return (enclose(constant)+check.upper(response,xi)).upper()


def verify_geometry(state):
    import check_three_cell_d900_corner_head_support as HEAD
    source=state["head_support"]
    x0,x1,y0,y1=map(Q,(".172",".201",".166",".196"))
    T=((x0,y0),(x1,y0),(x1,y1),(x0,y1))
    assert tuple(parse(q)for q in source["first"])==T
    assert sum(a*a for a in directions()[1])<1
    W=((Q(-1),Q(-1)),(Q(1),Q(-1)),(Q(1),Q(1)),(Q(-1),Q(1)))
    for rec in source["support"]:
        v,eta,xi=[parse(rec[k])for k in ("v","eta","xi")]
        value,_=HEAD.bound(v,eta,xi,T)
        q=Q(rec["value"])
        assert value<enclose(q)
        W=HEAD.clip(W,v,q)
    assert W==tuple(parse(u)for u in source["second"])
    region=state["region"]
    assert region in ("west","top","apex")
    if region=="west":
        W=HEAD.clip(W,(Q(1),Q(0)),Q(0))
    else:
        lower=Q(".255") if region=="top" else Q(".28")
        W=HEAD.clip(W,(Q(-1),Q(0)),Q(0))
        W=HEAD.clip(W,(Q(0),Q(-1)),-lower)
    assert W
    base=tuple((parse(u),Q(c))for u,c in state["base_queries"])
    for a,d in base:
        assert len(a)==10 and all(v==0 for v in a[4:])
        assert max(sum(v*b for v,b in zip(a[:2],u,strict=True))for u in T)+max(
            sum(v*b for v,b in zip(a[2:4],u,strict=True))for u in W)<=d
    return base

def verify_quadratic(state,price):
    theta=tuple(parse(u)for u in price["theta"])
    assert theta[0][1]==theta[1][0] and theta[0][0]*theta[1][1]>theta[0][1]**2 and theta[0][0]>0
    qrad=tuple(tuple(theta[i//2][j//2]*(2 if i%2==j%2 else -1)for j in range(4))for i in range(4))
    axes=tuple(parse(u)for u in state["axes"])
    diagonal=parse(state["q_diagonal"])
    M=tuple(parse(u)for u in state["mass_angular"])
    assert len(axes)==len(diagonal)==10 and all(d>0 for d in diagonal)
    assert all(axes[i][j]==int(i==j) for i in range(10)for j in range(10)if max(i,j)>=4)
    assert all(sum(diagonal[k]*axes[k][i]*axes[k][j]for k in range(4))==qrad[i][j]
               for i in range(4)for j in range(4))
    assert Q(price["alpha"])==1-R**2 and price["modes"]==[1,2]
    assert diagonal[4:]==tuple(Q(price["alpha"])*M[k][1] for k in range(2)for i in range(3))
    eta=tuple(tuple(Q(a,2**24)for a in row)for row in price["price"]["eta"])
    gamma=tuple(tuple(Q(a,2**24)for a in row)for row in price["phase_price"])
    ell=tuple(row[i]-row[i+1]for row in eta for i in range(2))
    ell+=tuple(gamma[m][i]*sum(M[m])/2 for m in range(2)for i in range(3))
    assert ell==parse(state["ell"])
    err=sum(abs(gamma[m][i])*(M[m][1]-M[m][0])for m in range(2)for i in range(3))
    assert err==Q(state["coefficient_error"])
    return axes,diagonal,ell,err,M

def verify_cover(state,price):
    ctx.prec=300
    clock=perf_counter()
    base=verify_geometry(state)
    axes,d,ell,err,M=verify_quadratic(state,price)
    assert price["diagonal_order"]==186 and Q(price["rate"])==R
    check=JointSupport(36,92,price["diagonal_order"],M)
    den=state["dual_scale"]
    assert den==2**34
    root_lo,root_hi=(parse(q)for q in state["verified_root"])
    assert len(state["axis_receipts"])==len(axes)==len(root_lo)==len(root_hi)==10
    assert all(a<b for a,b in zip(root_lo,root_hi,strict=True))
    for i,(p,m) in enumerate(state["axis_receipts"]):
        assert parse(p["direction"])==tuple(-a for a in axes[i])
        assert parse(m["direction"])==axes[i]
        assert replay_query(check,p,base,den)<=enclose(-root_lo[i])
        assert replay_query(check,m,base,den)<=enclose(root_hi[i])
    nodes={0:(root_lo,root_hi)}
    for parent,left,right,index,point in state["cut_history"]:
        lo,hi=nodes.pop(parent)
        boundary=Q(point)
        assert lo[index]<boundary<hi[index]
        newlo=list(lo)
        newhi=list(hi)
        newlo[index]=newhi[index]=boundary
        assert left!=right and left not in nodes and right not in nodes
        nodes[left]=(lo,tuple(newhi))
        nodes[right]=(tuple(newlo),hi)
    worst=None
    for row in state["frontier"]:
        lo,hi=nodes.pop(row["id"])
        constraints=base+tuple(zip(axes,hi,strict=True))+tuple(
            (tuple(-a for a in u),-b)for u,b in zip(axes,lo,strict=True))
        req=dict(row["query"])
        direction=tuple(a+sum(da*(u+l)*axes[i][j]for i,(l,u,da) in enumerate(zip(lo,hi,d,strict=True)))
                        for j,a in enumerate(ell))
        const=-sum(q*l*u for q,l,u in zip(d,lo,hi,strict=True))+err
        req["direction"]=list(map(str,direction))
        value=(replay_query(check,req,constraints,den)+enclose(const)).upper()
        worst=value if worst is None else max(worst,value)
    assert not nodes
    proved=Q(state["directed_outside_upper"])
    assert worst<enclose(proved)
    print(state["region"],"whole joint outside upper",float(worst),"leaves",len(state["frontier"]),
          "elapsed",perf_counter()-clock,flush=True)
    return proved

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--head",type=Path,default=source/"three_cell_d900_two_phase_west_head_0920.json")
    parser.add_argument("--price",type=Path,default=source/"three_cell_d900_two_phase_west_price_0920.json")
    args=parser.parse_args()
    state=json.loads(args.head.read_text())
    price=json.loads(args.price.read_text())
    assert state["region"]=="west"
    upper=verify_cover(state,price)
    # This independent intercept upper is verified by the matching signed
    # radial and phase-price replay. This entry point checks the head cover.
    intercept=Q(".103893908921373")
    right_reserve=Q(".00228")
    assert upper+intercept<-right_reserve
    from check_three_cell_scaled_hermite_chord import (
        verify_quadratic_cap, verify_curvature, verify_scaled_chord,
    )
    left=Q(".892")
    cap=Q("9/5")
    verify_quadratic_cap()
    verify_curvature(left,R,cap,1024)
    surplus=verify_scaled_chord(left,R,Q(0),right_reserve,cap)
    print("scaled same-profile join paid",float(surplus),flush=True)

if __name__=="__main__":
    main()
