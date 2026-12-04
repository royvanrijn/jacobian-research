"""Replay the complete D875 exterior at correlation 22/25."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from flint import ctx

from check_three_cell_radial_angular_d875_projected_088 import (
    RECEIPT as PROJECTED, adverse_vertices, joint_vertex_upper, verify_price as verify_projected,
)
from check_three_cell_radial_angular_price_band import energy, subdivide
from check_three_cell_radial_angular_price_secants import certify_price, SCALE
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_annular_gram
from check_three_cell_sharp_angular_diagonal import WITNESSES


RATE, PROBE_RATE = Q(".88"), Q(".875")
RADIUS, RESERVE = Q(".020"), Q(".0000006")
RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d875_seventh_outer.json.xz")


def read(path):
    with lzma.open(path, "rt") as source:
        return json.load(source)


def label(p):
    x,y=p
    return (x,y-x,-y)


def verify_cover(data, constants, radial, projected, projected_constants, caps):
    used=set()
    bound=Q(-1)
    accepted=dict(data["accepted"])
    local=set(data["local"])
    projection={path for path, _ in data["projected"]}
    assert len(accepted)==len(data["accepted"])
    assert len(local)==len(data["local"])
    assert len(projection)==len(data["projected"])
    leaves=set(accepted)|local|projection
    assert len(leaves)==len(accepted)+len(local)+len(projection)
    prefixes={path[:j] for path in leaves for j in range(1,len(path))}
    assert not prefixes & leaves

    def visit(path, triangle):
        nonlocal bound
        if path in accepted:
            idx=accepted[path]
            p=data["prices"][idx]
            _,tau,_=radial[p["row"]]
            eta=[Q(x,SCALE) for x in p["eta"]]
            upper=constants[idx]+max(tau*energy(u)+sum(x*y for x,y in zip(eta,label(u),strict=True))
                                     for u in triangle)
            assert upper < -RESERVE, (path, idx, upper)
            bound=max(bound,upper)
        elif path in local:
            assert max(map(energy,triangle))<=RADIUS*RADIUS
        elif path in projection:
            # At any barycentric point, each strip quadratic is bounded by the
            # affine interpolation of its vertex values. The conditional bounds
            # on each second coordinate can therefore be interpolated affinely.
            # The resulting joint set is contained in the convex hull of these
            # vertex and corner pairs, where the final joint quadratic is tested.
            vertices=adverse_vertices(projected["strips"],projected_constants[1:],
                                      list(map(label,triangle)),RESERVE)
            upper=joint_vertex_upper(projected["main"],projected_constants[0],vertices)
            assert upper < -RESERVE, (path, upper)
            bound=max(bound,-RESERVE)
        else:
            assert path in prefixes, path
            for j,child in enumerate(subdivide(triangle)):
                visit(path+str(j),child)
            return
        assert path not in used
        used.add(path)

    U,L=caps
    assert U/2<L and L/2<U
    zero=(Q(0),Q(0))
    corner=(U,L)
    visit("0",(zero,(U,U/2),corner))
    visit("1",(zero,corner,(L/2,L)))
    assert used==leaves
    print("exterior",RATE,"radius",RADIUS,"certified margin",float(-bound),
          "rank-one",len(accepted),"rank-two",len(projection),"inner",len(local),flush=True)
    return bound


def evaluate(job):
    idx,bound=certify_price(job)
    print("exterior price",idx,"intercept",float(bound),flush=True)
    return idx,bound


def verify_outer(data, workers, projected=None):
    if projected is None:
        projected=read(PROJECTED)
    assert Q(data["rate"])==RATE and Q(data["probe_rate"])==PROBE_RATE
    assert Q(data["radius"])==RADIUS and Q(data["reserve"])==RESERVE
    point,=[row for row in json.loads(WITNESSES.read_text())["point_rank_one"]
            if Q(row["rate"])==PROBE_RATE]
    direction=tuple(point["direction"])
    caps=tuple(map(Q,point["caps"]))
    degree=len(direction)
    assert data["degree"]==degree==48 and tuple(data["direction"])==direction
    assert tuple(map(Q,data["caps"]))==caps
    edges=tuple(map(Q,data["edges"]))
    assert edges[0]==1 and edges[-1]==0 and all(a>b for a,b in zip(edges,edges[1:]))
    ctx.prec=384
    vector=probe_vector(direction,degree,RATE,PROBE_RATE)
    radial=[(tuple((Q(z),Q(c)) for z,c in rows),Q(tau),Q(tail)) for rows,tau,tail in data["radial"]]
    for schedule,tau,tail in radial:
        assert 0<tau<1 and tail>0 and schedule[0][0]==0 and all(0<c<1 for _,c in schedule)
        assert all(a<b for (a,_),(b,_) in zip(schedule,schedule[1:]))
        pivot=verify_annular_gram(RATE,degree,vector,tau,schedule,tail,True)
        print("exterior radial pivot",float(pivot),flush=True)
    jobs=[(RATE,RATE,edges,i,p,radial[p["row"]][0],Q(1),True,True,
           (PROBE_RATE,direction),tuple(p["resolution"])) for i,p in enumerate(data["prices"])]
    assert {i for _,i in data["accepted"]}==set(range(len(jobs)))
    assert Q(projected["rate"])==RATE and Q(projected["probe_rate"])==PROBE_RATE
    assert projected["degree"]==degree and tuple(projected["direction1"])==direction
    other=tuple(projected["direction"])
    assert len(other)==degree and all(type(v) is int for v in other)
    pedges=tuple(map(Q,projected["edges"]))
    assert pedges[0]==1 and pedges[-1]==0 and all(a>b for a,b in zip(pedges,pedges[1:]))
    pj=[(i,p,pedges,(direction,other),tuple(projected["resolution"]),RATE,PROBE_RATE)
        for i,p in enumerate([projected["main"],*projected["strips"]])]
    if workers==1:
        pconstant=list(map(verify_projected,pj))
        constants=dict(map(evaluate,jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            pconstant=list(pool.map(verify_projected,pj))
            constants=dict(pool.map(evaluate,jobs))
    return verify_cover(data,constants,radial,projected,pconstant,caps)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers",type=int,default=1)
    args=cli.parse_args()
    verify_outer(read(RECEIPT),args.workers)
