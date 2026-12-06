"""Directed common-width comparison on the northern axial strips."""
import argparse
from fractions import Fraction as Q
import json
import lzma
from time import perf_counter

from flint import ctx, fmpq_mat
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection

from check_three_cell_d900_signed_middle_0920 import (
    D,JOIN_RESERVE,ROOF_SQUARES,SCALE_SINE,SOURCE,angular_support_bank,as_flint,as_q,
    base_geometry,dot,exact_vertex_walk,feature_queries,identify_radial_axes,infer_angular_constant,
    verify_angular_coefficients,verify_d900_piecewise_chord,
)
from check_three_cell_d900_far_southern_cap_0920 import upper_q
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_shared_price_residual import high_price_inputs,run
from check_three_cell_radial_angular_prices import enclose


PROBE_DEN = 2**42


def balanced_probe(edges, entries):
    blocks = [tuple(tuple(Q(a, PROBE_DEN) for a in row) for row in block)
              for block in entries]
    widths = [a-b for a,b in zip(edges[:-1], edges[1:], strict=True)]
    radial = [(a,b,-a-b) for a,b,_ in blocks[0]]
    average = [sum(w*x for w,x in zip(widths, col, strict=True))
               for col in zip(*radial, strict=True)]
    centered = [tuple(a-b for a,b in zip(row, average, strict=True)) for row in radial]
    return {"edges": list(map(str, edges)),
            "directions": [[list(map(str, row)) for row in block]
                           for block in (centered, *blocks[1:])]}


def lift_higher_probe(source, target, blocks):
    slots = []
    j = 0
    for a,b in zip(target[:-1], target[1:], strict=True):
        while a <= source[j+1]:
            j += 1
        assert source[j] >= a > b >= source[j+1]
        slots.append(j)
    return tuple(tuple(mode[k] for k in slots) for mode in blocks)


def roof_vertices(normals,caps):
    arr=np.asarray(normals,float)
    bounds=np.asarray(caps,float)
    cheb=linprog([0.,0.,0.,0.,-1.],A_ub=np.c_[arr,np.linalg.norm(arr,axis=1)],b_ub=bounds,
                 bounds=[(None,None)]*5,method="highs")
    assert cheb.success and cheb.x[-1]>0,cheb.message
    points=HalfspaceIntersection(np.c_[arr,-bounds],cheb.x[:-1]).intersections
    A=tuple(tuple(map(as_flint,row))for row in normals)
    B=tuple(map(as_flint,caps))
    for v in points:
        ids=tuple(sorted(np.argsort(np.abs(arr@v-bounds))[:4]))
        try:
            inverse=fmpq_mat([A[i]for i in ids]).inv()
        except ZeroDivisionError:
            continue
        x=tuple(sum(inverse[j,k]*B[i]for k,i in enumerate(ids))for j in range(4))
        slacks=tuple(b-sum(u*t for u,t in zip(a,x,strict=True))for a,b in zip(A,B,strict=True))
        if min(slacks)>=0 and tuple(i for i,s in enumerate(slacks)if s==0)==ids:
            return exact_vertex_walk(A,B,ids),ids
    raise AssertionError("float search did not propose a verifiable starting vertex")


def cap_over_bank(block,geometry):
    center,scale,normals,bounds=block
    reference=base_geometry(Q(".086"))
    assert all(geometry[i][0]==v for i,(v,_) in reference.items())
    caps=[bound+sum(Q(a,D)*(geometry[j][1]-reference[j][1])for j,a in price)
          for bound,price in bounds]
    return center,scale,list(normals),caps


def raw_query(record):
    multipliers = [(j, Q(w,D)) for j,w in record["inequality"]]
    assert all(w>0 for _,w in multipliers)
    return multipliers, tuple(Q(w,D) for w in record["balance"])

def compose(case,direction,shape,higher,price):
    direction=list(direction)
    L=Q(0)
    multipliers,balance=raw_query(price)
    for j,w in multipliers:
        if j==100:
            assert case["guard"] is not None
            const,normal,high_normal=case["guard"]
            L+=w*(const+JOIN_RESERVE)
            assert len(normal)==len(direction)
            direction=[a+w*b for a,b in zip(direction,normal,strict=True)]
            shape+=w
            higher+=w*high_normal
        else:
            a,b=case["geometry"][j]
            L+=w*b
            for i,v in enumerate(a):
                direction[i]-=w*v
    return tuple(direction),tuple(balance),L,shape,higher


def apply_support(case,direction,price,*,shape=Q(0),higher=Q(0),diagnostics=None):
    v,xi,C,sh,hi=compose(case,direction,shape,higher,price)
    if sh or hi or any(v[16:18]):
        val=case["direct"].upper(v,xi,diagnostics,shape=sh,higher=hi)
    else:
        stored=case["plain"]
        val=stored.upper((*v[:16],*v[18:]),xi,diagnostics)
    return upper_q(val+enclose(C),36)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower-strip", action="store_true")
    args = parser.parse_args()
    ctx.prec=420
    clock=perf_counter()
    if args.lower_strip:
        low, high = Q(".065"), Q(".072")
        name = "three_cell_d900_direct_shape_north_lower_0920.json.xz"
    else:
        low, high = Q(".072"), Q(".082")
        name = "three_cell_d900_direct_shape_north_0920.json.xz"
    with lzma.open(SOURCE/name, "rt") as source:
        data=json.load(source)
    assert len(data["stages"])==2
    with lzma.open(SOURCE/"three_cell_d900_middle_signed_roof_proposal_0920.json.xz","rt") as source:
        original=json.load(source)
    proposal={"vectors":data["vectors"]}
    assert original["vectors"]==proposal["vectors"]
    verify_angular_coefficients(proposal)
    features=feature_queries(proposal)
    price=high_price_inputs()[0]
    edges=as_q(data["edges"])
    initial_probe=balanced_probe(edges,data["stages"][0]["probe"])
    second_probe=(initial_probe if args.lower_strip else
                  balanced_probe(edges,data["stages"][1]["probe"]))
    probes=(initial_probe, second_probe)
    high_probe=tuple(tuple(tuple(Q(v,PROBE_DEN) for v in row) for row in block)
                     for block in data["higher_probe"])
    case={"geometry":base_geometry(low),"guard":None}
    vector,b=case["geometry"][36]
    case["geometry"][36]=vector,b+high-Q(".096")
    case["plain"]=ObserverSupport(128,160,198,(),price,spectral=features)
    initial=ObserverSupport(128,160,186,(),price,spectral=features)
    bank=angular_support_bank(original,initial)
    del initial
    print("first angular bank",perf_counter()-clock,flush=True)
    bodies=[cap_over_bank(block,case["geometry"])for block in bank]
    retained=[0,0,0]
    axes,weights,_,_=identify_radial_axes(price)
    scale=tuple(Q(s,PROBE_DEN) for s in data["radial_scaling"])
    assert len(scale)==4 and min(scale)>0
    direct=None
    for stage,record in enumerate(data["stages"]):
        intervals=[]
        for j,(axis,sc) in enumerate(zip(axes,scale,strict=True)):
            v=tuple(sc*a for a in axis)+(Q(0),)*8
            lo=-apply_support(case,tuple(-a for a in v),record["radial_prices"][2*j])
            hi=apply_support(case,v,record["radial_prices"][2*j+1])
            assert lo<hi
            intervals.append((lo,hi))
        print("actual radial intervals",stage,[[float(x)for x in p]for p in intervals],perf_counter()-clock,flush=True)
        segments=[]
        for i,(body,roof) in enumerate(zip(bodies,record["roofs"],strict=True)):
            c,s,normals,caps=body
            candidate=roof["supports"][retained[i]:]
            for j,rec in enumerate(candidate):
                v=[Q(0)]*24
                normal=tuple(Q(x,PROBE_DEN) for x in rec["normal"])
                for k,x,r,y in zip((4+i,18+i,7+i,21+i),normal,s,SCALE_SINE,strict=True):
                    v[k]=x*y/r
                b=apply_support(case,v,rec["price"])-dot(normal,tuple(a/b for a,b in zip(c,s,strict=True)))
                normals.append(normal)
                caps.append(b)
            retained[i]+=len(candidate)
            vertices,seed=roof_vertices(normals,caps)
            slope=tuple(Q(x,PROBE_DEN) for x in roof["slope"])
            defect=max(sum(h*y*y for h,y in zip(ROOF_SQUARES,Y,strict=True))-dot(slope,Y)
                for Y in (tuple(x+y*Q(int(z.numerator),int(z.denominator))for x,y,z in zip(c,s,v,strict=True))
                          for v in vertices.values()))
            segments.append((slope,defect))
            print("verified angular roof",stage,i,len(vertices),float(defect),flush=True)
        if direct is None:
            direct=ObserverSupport(180,192,198,probes,price,spectral=features,
                                   shape_harmonic=22,higher_probe=high_probe)
            case["direct"]=direct
        active_edges=edges
        probe=probes[stage]
        if stage==1 and args.lower_strip:
            # The guard and its caps were verified on the original grid.
            # Only the final shared tangent uses the refined probe grid.
            active_edges=as_q(data["terminal_edges"])
            probe=balanced_probe(active_edges,data["terminal_probe"])
            lifted=lift_higher_probe(edges,active_edges,high_probe)
            direct=ObserverSupport(228,208,198,(initial_probe,probe),price,
                                   spectral=features,shape_harmonic=22,higher_probe=lifted)
            case["direct"]=direct
        residual=run(probe,198,with_centers=False)
        partial=[Q(0)]*23
        constant=Q(residual["q_upper"])+infer_angular_constant(proposal,active_edges,
                       [tuple(map(as_q,block)) for block in probe["directions"]],partial)
        direction=[*partial[:16],Q(-2*(stage==0)),Q(-2*(stage==1)),*partial[17:]]
        for j,((lo,hi),axis,weight,sc) in enumerate(zip(intervals,axes,weights,scale,strict=True)):
            constant-=weight*lo*hi/(sc*sc)
            for k,v in enumerate(axis):
                direction[k]+=weight*(lo+hi)*v/sc
        for i,(sl,o) in enumerate(segments):
            constant+=o
            for k,a,b in zip((4+i,18+i,7+i,21+i),sl,SCALE_SINE,strict=True):
                direction[k]+=a*b
        beta=Q(record["higher_price"],PROBE_DEN)
        constant+=beta*beta*upper_q(direct.higher_norm,42)
        higher_direction=-2*beta
        # The first upper supplies the shape guard whether or not its
        # directed supremum falls below the requested terminal threshold.
        if not stage:
            case["guard"]=(constant,tuple(direction),higher_direction)
            print("exact first shape guard",float(constant),perf_counter()-clock,flush=True)
            continue
        diagnostics={}
        terminal=constant+apply_support(case,direction,record["terminal_price"],
                                        shape=Q(1),higher=higher_direction,diagnostics=diagnostics)
        assert terminal < -JOIN_RESERVE
        surplus=verify_d900_piecewise_chord(Q(".000607"),JOIN_RESERVE)
        print("direct shape upper",float(terminal),"axial slab",(float(low),float(high)),
              "same-profile chord surplus",float(surplus),"seconds",perf_counter()-clock,flush=True)


if __name__=="__main__":
    main()
