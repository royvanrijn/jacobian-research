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

class JointSupport:
    def __init__(self,mesh,n,polar):
        self.mesh=mesh
        self.pi=arb.pi()
        P,quad,tail,factors,_=prepare(R,R,Q(1),directions(),1,
            (Q(1),Q(0)),((Q(0),Q(1)),),n,polar,2)
        assert Q(END)==16 and polar==186
        import three_cell_radial_angular_rank_probe as util
        from check_three_cell_sharp_angular_diagonal import sharp_rows
        self.rank=[]
        self.angular_mass=[]
        self.angular_tail=[]
        self.rank_norm=[]
        for m in (1,2):
            rows=list(zip(range(m,polar+1,2),factors[m-1],strict=True))
            integrated=sum(f*quad[k-1][2] for k,f in rows)
            self.angular_mass.append(integrated)
            self.angular_tail.append(sum(f*quad[k-1][2]*quad[k-1][1] for k,f in rows).upper())
            correction=util.make_rank_probe(R,polar,m,integrated,(Q(1),Q(0)))
            entry,_,_=util.verified_rank_entry(R,m)
            factor2=enclose(Q("1.001")*Q(entry["increment"])/Q(entry["finite"]))*2/(m*self.pi)**2
            l2=sum(Q(a,2**24)**2*R**(m+2*j)for j,a in enumerate(entry["direction"]))
            self.rank_norm.append((factor2*enclose(l2)).sqrt().upper())
            self.rank.append(correction)
        self.poly_tail=tail
        self.tail_e=(-arb(int(END))).exp()
        self.bounds=[]
        self.nodes=[]
        locations={Q(i*i,n*n)for i in range(4*n+1)}
        locations.update(lo for lo,_,_,_ in sharp_rows(R,True)if lo<END)
        knots=tuple(enclose(a).sqrt()for a in sorted(locations))
        assert len(knots)==len(P)+1
        def dense(gs):
            return tuple(sum(f*gs[k] for k,f in zip(range(m,polar+1,2),factors[m-1],strict=True))
                         for m in (1,2))
        for i,p in enumerate(P):
            ste,w0,w1,rw,c0,c1,guard,F,Fpp,g,gpp,hpp,F0,F1,g0,g1,h0,h1,ri,ci=p
            if i==0:
                self.nodes.append((tuple(F0),dense(g0),tuple(r.evaluate(knots[0])for r in self.rank)))
            self.nodes.append((tuple(F1),dense(g1),tuple(r.evaluate(knots[i+1])for r in self.rank)))
            self.bounds.append((w0,w1,rw,tuple(abs(a).upper()for a in Fpp),
                                tuple(abs(a).upper()for a in dense(gpp)),
                                tuple(abs(r.evaluate(knots[i].union(knots[i+1]),True)).upper()
                                      for r in self.rank)))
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
        chi=(v[10:13],v[13:16])
        assert all(len(q)==3 for q in (*dlin,*chi))
        rprice=tuple(tuple(w for w in c)for c in ((rlin[0][0],rlin[1][0]),(Q(0),Q(0)),(-rlin[0][1],-rlin[1][1])))
        ap=tuple(tuple(enclose(a)/M.sqrt()-enclose(b)*rank.center_coefficient
                       for a,b in zip(u,c,strict=True))
                 for u,c,M,rank in zip(dlin,chi,self.angular_mass,self.rank,strict=True))
        bp=tuple(tuple(map(enclose,u))for u in chi)
        xs=[enclose(a)for a in xi]
        RP=tuple(tuple(map(enclose,r))for r in rprice)
        supports=[]
        for p,d,t in self.nodes:
            terms=[]
            for i,rs in enumerate(RP):
                terms.append(dot_upper((sum(a*b for a,b in zip(rs,p,strict=True))-xs[i],
                                       ap[0][i]*d[0]+bp[0][i]*t[0],
                                       ap[1][i]*d[1]+bp[1][i]*t[1]),self.widths))
            s=int(np.max(sum(row[indices]for row,indices in zip(terms,self.grid,strict=True))))
            supports.append(arb(s)/TABLE_SCALE**2)
        upper=sum(xs)/3
        rweight=[sum(abs(a)for a in row)for row in zip(*RP,strict=True)]
        aweight=[2*sum(abs(a)for a in row)for row in ap]
        bweight=[2*sum(abs(a)for a in row)for row in bp]
        for j,(w0,w1,rw,P2,D2,R2) in enumerate(self.bounds):
            bend=sum(a*b for a,b in zip(rweight,P2,strict=True))+sum(a*b for a,b in zip(aweight,D2,strict=True))
            bend+=sum(a*b for a,b in zip(bweight,R2,strict=True))
            upper+=(w0*supports[j]+w1*supports[j+1]+rw*bend).upper()
        upper+=sum(a*b for a,b in zip(rweight,self.poly_tail,strict=True))
        upper+=sum(a*b for a,b in zip(aweight,self.angular_tail,strict=True))
        upper+=sum(a*r.tail for a,r in zip(bweight,self.rank,strict=True))
        upper+=self.tail_e*sum(abs(a)for a in xs)
        # Coordinate oscillation on each mesh-simplex cell is at most 1/mesh.
        upper+=sum((m*self.pi)**2*(self.angular_mass[m-1]*aweight[m-1]
                                   +self.rank_norm[m-1]*bweight[m-1])for m in (1,2))/(16*self.mesh**2)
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


def low_geometry():
    import check_three_cell_d900_corner_head_support as HEAD
    from check_three_cell_d900_angular_variance_0920 import verified_first_box
    first,second=verified_first_box()
    second=HEAD.clip(second,(Q(-1),Q(0)),Q(0))
    second=HEAD.clip(second,(Q(0),Q(1)),Q(".08"))
    assert second
    return first,second


def verify_geometry(state):
    first,second=low_geometry()
    base=tuple((parse(u),Q(c))for u,c in state["base_queries"])
    assert len(base)==9
    for a,d in base[:-1]:
        assert len(a)==16 and all(v==0 for v in a[4:])
        assert max(sum(v*b for v,b in zip(a[:2],u,strict=True))for u in first)+max(
            sum(v*b for v,b in zip(a[2:4],u,strict=True))for u in second)<=d
    return base

def verify_quadratic(state,price):
    theta=tuple(parse(u)for u in price["theta"])
    assert theta[0][1]==theta[1][0] and theta[0][0]*theta[1][1]>theta[0][1]**2 and theta[0][0]>0
    qrad=tuple(tuple(theta[i//2][j//2]*(2 if i%2==j%2 else -1)for j in range(4))for i in range(4))
    axes=tuple(parse(u)for u in state["axes"])
    diagonal=parse(state["q_diagonal"])
    n=16
    assert len(axes)==len(diagonal)==n and all(d>0 for d in diagonal)
    assert all(axes[i][j]==int(i==j) for i in range(n)for j in range(n)if max(i,j)>=4)
    assert all(sum(diagonal[k]*axes[k][i]*axes[k][j]for k in range(4))==qrad[i][j]
               for i in range(4)for j in range(4))
    eta=tuple(tuple(Q(a,2**24)for a in row)for row in price["price"]["eta"])
    gamma=tuple(Q(a,2**24)for u in price["phase_price"]for a in u)
    ell=tuple(row[i]-row[i+1]for row in eta for i in range(2))+gamma
    assert ell==parse(state["ell"])
    assert Q(state["coefficient_error"])==0
    return axes,diagonal,ell

def verify_cover(state,price):
    ctx.prec=300
    clock=perf_counter()
    base=verify_geometry(state)
    axes,d,ell=verify_quadratic(state,price)
    assert state["diagonal_order"]==186 and Q(price["rate"])==R
    assert state["diagonal_order"]==price["resolution"][3]
    check=JointSupport(state["width_order"],state["radial_order"],state["diagonal_order"])
    assert all(x>=r.alpha for m,r in enumerate(check.rank) for x in d[4+3*m:7+3*m])
    assert d[10:]==(Q(1),)*6
    den=state["dual_scale"]
    assert den==2**34
    root_lo,root_hi=(parse(q)for q in state["verified_root"])
    assert len(state["axis_receipts"])==len(axes)==len(root_lo)==len(root_hi)==16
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
        const=-sum(q*l*u for q,l,u in zip(d,lo,hi,strict=True))
        req["direction"]=list(map(str,direction))
        value=(replay_query(check,req,constraints,den)+enclose(const)).upper()
        worst=value if worst is None else max(worst,value)
    assert not nodes
    proved=Q(state["directed_outside_upper"])
    assert worst<enclose(proved)
    print("Low classifier outside upper",float(worst),"leaves",len(state["frontier"]),
          "elapsed",perf_counter()-clock,flush=True)
    return proved

def verify_displaced_box(source,full_price):
    from itertools import product
    from check_three_cell_d900_angular_rank_one_0920 import (
        angular_row_mass, make_rank_probe, outside_phase, price_intercept,
    )
    from check_three_cell_d900_joint_moment_0920 import affine
    from check_three_cell_d900_joint_moment_band import R0, chord

    path=source/"three_cell_d900_rank_low_displaced_box_0920.json"
    packet=json.loads(path.read_text())
    resolution=tuple(packet["resolution"])
    assert resolution==(360,540,198,186,18)
    if full_price:
        price_intercept(packet,resolution)
    ctx.prec=420
    first,second=low_geometry()
    assert min(x for x,_ in first)>Q(".0259")
    first,second=(tuple((x,y-x,-y) for x,y in polygon) for polygon in (first,second))
    theta=tuple(parse(row) for row in packet["theta"])
    radial=affine(product(first,second),packet["price"],theta)
    caps=[]
    for m in (1,2):
        mass=angular_row_mass(R,resolution[3],m)
        probe=make_rank_probe(R,resolution[3],m,mass,parse(packet["edges"]))
        caps.extend((probe.alpha,)*3)
    center=parse(packet["phase_center"])
    radius=Q(packet["phase_radius"])
    assert len(center)==12 and radius==Q(".055")
    box=tuple((a-radius,a+radius) for a in center)
    angular=outside_phase(packet["phase_price"],(*caps,*(Q(1),)*6),box)
    upper=Q(packet["intercept"])+radial+angular
    reserve=Q(".0036")
    assert Q(packet["reserve"])==reserve and upper<-reserve
    chord()
    debit=Q("7.5")*(R-R0)**2/2
    assert debit==Q(".00294") < reserve
    print("Displaced Low box, .920 upper",float(upper),
          "linear chord surplus",float(reserve-debit),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    import check_three_cell_d900_angular_rank_one_0920 as rank_price
    parser.add_argument("--head",type=Path,default=source/"three_cell_d900_rank_low_classifier_head_0920.json")
    parser.add_argument("--price",type=Path,default=rank_price.ROOT/"three_cell_d900_rank_low_box_0920.json")
    parser.add_argument("--full-price",action="store_true")
    parser.add_argument("--displaced-box",action="store_true")
    args=parser.parse_args()
    if args.displaced_box:
        verify_displaced_box(source,args.full_price)
        return
    state=json.loads(args.head.read_text())
    price=json.loads(args.price.read_text())
    upper=verify_cover(state,price)
    # The existing angular rank-one receipt certifies the matching intercept.
    intercept=Q(price["intercept"])
    if args.full_price:
        assert rank_price.price_intercept(price,tuple(price["resolution"]))[0]<=intercept
    reserve=Q(".0004544")
    assert upper+intercept<-reserve
    from check_three_cell_scaled_hermite_chord import (
        verify_quadratic_cap, verify_curvature, verify_scaled_chord,
    )
    left=Q(".892")
    cap=Q("9/5")
    verify_quadratic_cap()
    verify_curvature(left,R,cap,1024)
    surplus=verify_scaled_chord(left,R,Q(".0006994055"),reserve,cap)
    print("Low classifier .920 right reserve",float(reserve),"scaled join surplus",float(surplus),flush=True)

if __name__=="__main__":
    main()
