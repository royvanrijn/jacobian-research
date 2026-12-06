
"""Directed .920 signed middle-region proof and exact same-profile chord."""

import argparse
from collections import deque
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path
from time import perf_counter

from flint import arb, ctx, fmpq, fmpq_mat

from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_d900_far_southern_cap_0920 import metric, upper_q
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_joint_observer_support import ObserverSupport
from check_three_cell_d900_positive_ray_high_0920 import load_xz
from check_three_cell_d900_positive_upper_right_0920 import law_head
from check_three_cell_d900_rank_ray_0920 import load_inputs
from check_three_cell_d900_shared_price_residual import high_price_inputs, run
from check_three_cell_exact_signed_angular_completion import verify as signed_completion
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from check_three_cell_signed_angular_gamma_split import amplitude
from three_cell_radial_angular_rank_probe import make_rank_probe


SOURCE = Path(__file__).resolve().parent
R = Q(".920")
D = 2**34
LAMBDA = (Q(".804"), Q(".799"))
COEFF = (Q(".161"), Q(".165"))
MEAN_SQUARES = (Q(".291859"), Q(".303869"))
SCALE_SINE = tuple(map(Q, ('0.54023976158739', '0.39040132523302773', '0.5512431405468915', '0.39594972583946864')))


ROOF_SQUARES = tuple(m/s**2 for m,s in zip(
    (MEAN_SQUARES[0],COEFF[0],MEAN_SQUARES[1],COEFF[1]),SCALE_SINE,strict=True))
JOIN_RESERVE = Q(".000300")


def as_q(xs):
    return tuple(Q(str(x)) for x in xs)


def dot(xs, ys):
    return sum((x*y for x,y in zip(xs,ys,strict=True)), Q(0))


def as_flint(value):
    return fmpq(value.numerator, value.denominator)


def rational_dot(xs, ys):
    return sum((x*y for x,y in zip(xs,ys,strict=True)), fmpq(0))


def base_geometry(height):
    cap=load_xz("three_cell_d900_far_southern_cap_0920.json.xz")
    n=as_q(cap["normal"])
    h=as_q(cap["center"])
    shift=dot(n,h)
    def unit(i,s=1):return tuple(Q(s*int(i==j))for j in range(16))
    return {0:(unit(0),Q(".229")),1:(unit(0,-1),Q("-.208")),
            2:(unit(1),Q(".125")),5:(unit(2,-1),Q(0)),
            22:(unit(3),Q(".14")),32:(unit(1,-1),Q("-.114")),
            36:(n,Q(".096")+shift),37:(tuple(-v for v in n),-height-shift)}

def feature_queries(data):
    result=[]
    for m,v in enumerate(data["vectors"],1):
        record=dict(harmonic=m,rate=str(R),order=186,direction_den=v["den"],direction=[v["direction"]])
        for i in range(3):result.append((record,0,i))
    return tuple(result)

def projections(weights,mode,v,U):
    coeff=amplitude(R,mode,186)[0]
    mass=sum(coeff)
    rank=make_rank_probe(R,186,mode,mass,weights)
    direction=tuple(enclose(Q(k,v["den"]))for k in v["direction"])
    sqcoeff=tuple(x.sqrt()for x in coeff)
    shift=sum(k*f for k,f in zip(direction,sqcoeff,strict=True))/mass
    breaks=tuple(-enclose(w).log()/enclose(1-R**2)for w in weights[:-1])
    gamma=[]
    for i in range(len(coeff)):
        s=arb(1)+arb(mode)/2+i
        prim=tuple(b.gamma_upper(s)/s.gamma()for b in breaks)+(arb(0),)
        gamma.append(tuple(x-y for x,y in zip(prim[:-1],prim[1:],strict=True)))
    row=[sum(c*vals[j]for c,vals in zip(coeff,gamma,strict=True))for j in range(len(U))]
    yrow=[sum((c*k-d*shift)*vals[j]for c,k,d,vals in zip(sqcoeff,direction,coeff,gamma,strict=True))
          for j in range(len(U))]
    xrow=[x-rank.center_coefficient*y for x,y in zip(rank.masses,row,strict=True)]
    return tuple(sum(a*enclose(b)for a,b in zip(xrow,vec,strict=True))for vec in zip(*U,strict=True)),tuple(
        sum(a*enclose(b)for a,b in zip(yrow,vec,strict=True))for vec in zip(*U,strict=True))

def rounded_scalar(value):
    return Q(int((value.mid()*2**44).floor().unique_fmpz()),2**44)

def infer_angular_constant(data,weights,step,linear):
    c=arb(0)
    e=arb(0)
    for j,(eta,lam,v,U) in enumerate(zip(COEFF,LAMBDA,data["vectors"],step[1:],strict=True)):
        x,y=projections(weights,j+1,v,U)
        for i,(a,b) in enumerate(zip(x,y,strict=True)):
            c+=enclose(eta)*b*b-enclose(lam)*a*a
            correction=(2*enclose(lam)*a,-2*enclose(eta)*b)
            for k,r in zip((10+3*j+i,17+3*j+i),correction,strict=True):
                z=rounded_scalar(r)
                linear[k]+=z
                e+=10*(enclose(z)-r).abs_upper()
    assert e < enclose(Q("1e-8"))
    return upper_q(c)+Q("1e-8")

def identify_radial_axes(price):
    pack=load_xz("three_cell_d900_positive_ray_high_0920.json.xz")["head"]
    axes=tuple(as_q(v)for v in pack["axes"][:4])
    state,_=load_inputs()
    assert as_q(pack["axes"][0])==as_q(state["axes"][0])
    weights=as_q(state["q_diagonal"][:4])
    assert all(not any(row[4:]) for row in axes)
    Q0,linear,const=metric(price)
    assert all(sum(d*a[i]*a[j]for a,d in zip(axes,weights,strict=True))==Q0[i][j]
               for i in range(4)for j in range(4))
    return axes,weights,linear,const+Q("9e-8")

def exact_vertex_walk(normals, bounds, seed):
    n = len(normals[0])
    assert all(len(row) == n for row in normals) and len(normals) == len(bounds)
    axes = [tuple(fmpq(int(i == j)) for i in range(n)) for j in range(n)]
    assert all(row in normals and tuple(-v for v in row) in normals for row in axes)
    seed = tuple(sorted(seed))
    assert len(seed) == len(set(seed)) == n
    todo = deque((seed,))
    visited = {}
    while todo:
        active = todo.popleft()
        if active in visited:
            continue
        basis = fmpq_mat([list(normals[i]) for i in active]).inv()
        rhs = tuple(bounds[i] for i in active)
        vertex = tuple(rational_dot((basis[i,j] for j in range(n)),rhs) for i in range(n))
        slack = tuple(u-rational_dot(a,vertex) for a,u in zip(normals,bounds,strict=True))
        assert all(x >= 0 for x in slack)
        assert tuple(i for i,s in enumerate(slack) if s == 0) == active, active
        visited[active] = vertex
        for i, outgoing in enumerate(active):
            direction = tuple(-basis[j,i] for j in range(n))
            dz = [rational_dot(row,direction) for row in normals]
            step, entered = min((t/d,k) for k,(t,d) in enumerate(zip(slack,dz,strict=True))
                                if d > 0)
            assert step > 0 and entered not in active
            adjacent = tuple(sorted((set(active)-{outgoing})|{entered}))
            if adjacent not in visited:
                todo.append(adjacent)
    return visited



def directed_support(check, geometry, direction, price):
    direction = list(direction)
    constant = Q(0)
    for i, multiplier in price["inequality"]:
        normal, bound = geometry[i]
        weight = Q(multiplier, D)
        assert weight >= 0
        constant += weight*bound
        for j, component in enumerate(normal):
            direction[j] -= weight*component
    balance = tuple(Q(x, D) for x in price["balance"])
    return upper_q(check.upper(tuple(direction), balance)+enclose(constant), 36)


def exact_query(record):
    return dict(inequality=[[i, round(Q(str(v))*D)] for i,v in record["multipliers"]],
                balance=[round(Q(str(v))*D) for v in record["xi"]]+[0])


def verify_angular_coefficients(proposal):
    for m, label_index in ((1, 0), (2, 2)):
        features = feature_queries(proposal)
        record, mode, label = features[3*(m-1)]
        assert mode == label == 0
        sigma, upper = signed_completion(record)
        alpha = 1-sigma
        assert upper < enclose(COEFF[m-1])
        assert alpha == ROOF_SQUARES[label_index]*SCALE_SINE[label_index]**2
        assert COEFF[m-1] == ROOF_SQUARES[label_index+1]*SCALE_SINE[label_index+1]**2


def verify_roofs(proposal, roofdeclarations, check, roof_height):
    original = base_geometry(Q(".086"))
    tightened = base_geometry(roof_height)
    assert Q(".086") <= roof_height <= Q(".096")
    verified = []
    for label, (old, data) in enumerate(zip(proposal["roofs"], roofdeclarations, strict=True)):
        normal_rows = tuple(map(as_q, old["normals"]))
        assert len(normal_rows) == 71
        center, scale = map(as_q, (old["center"], old["scale"]))
        assert len(center) == len(scale) == 4 and min(scale) > 0
        normalized_center = tuple(c/s for c,s in zip(center,scale,strict=True))
        caps = []
        for j, normal in enumerate(normal_rows):
            direction = [Q(0)]*22
            indices = (4+label, 16+label, 7+label, 19+label)
            for k, n, s, w in zip(indices, normal, scale, SCALE_SINE, strict=True):
                direction[k] = n*w/s
            record = exact_query(proposal["support_queries"][65+71*label+j])
            bound = directed_support(check, original, direction, record)
            # Reuse the same affine response at the shifted axial halfspace.
            shift = sum(Q(lam, D)*(tightened[i][1]-original[i][1])
                        for i,lam in record["inequality"])
            caps.append(bound+shift-dot(normal, normalized_center))
        axes = tuple(tuple(map(as_flint, row)) for row in normal_rows)
        vertices = exact_vertex_walk(axes, tuple(map(as_flint, caps)), data["seed"])
        assert len(vertices) == data["vertices"]
        slope = as_q(data["slope"])
        roof_constant = Q(data["constant"])
        C, S, H, K = (tuple(map(as_flint, x)) for x in (center, scale, ROOF_SQUARES, slope))
        def defect(node):
            y = tuple(c+s*x for c,s,x in zip(C,S,node,strict=True))
            return rational_dot((w*x for w,x in zip(H,y,strict=True)),y)-rational_dot(K,node)
        assert max(map(defect, vertices.values())) < as_flint(roof_constant)
        print("verified angular roof",label,len(vertices),"vertices, constant",roof_constant,flush=True)
        verified.append((center,scale,slope,roof_constant))
    return verified


def recover_step(price, probe):
    edges = as_q(probe["edges"])
    old = as_q(price["edges"])
    slots = tuple(next(i for i,(l,r) in enumerate(zip(old[:-1],old[1:],strict=True)) if l>=x>r)
                  for x in edges[:-1])
    assert all(old[i+1]<=x for x,i in zip(edges[1:],slots,strict=True))
    g = (tuple(as_q(price["template"][i]) for i in slots),
         *(tuple(tuple(Q(v,2**24) for v in block[i]) for i in slots)
           for block in price["price"]["probes"][:2]))
    return edges,tuple(tuple(tuple(x-y for x,y in zip(a,as_q(b),strict=True))
                             for a,b in zip(tb,pr,strict=True))
                       for tb,pr in zip(g,probe["directions"],strict=True))


def verify_terminal(proposal, data, price, roofs, features):
    axes, radial_weights, ell, constant = identify_radial_axes(price)
    probe = data["probe"]
    edges, step = recover_step(price, probe)
    data_residual = run(probe, 198)
    check = ObserverSupport(128,160,198,(probe,),price,spectral=features)
    assert all(M<1 for M in check.angular_mass)
    assert all(rb<2 for rb in check.rank_norm) and all(r.center_coefficient.abs_upper()<2 for r in check.rank)
    assert all(sum(abs(x) for x in v)<10 for v in directions())
    assert all(sum(Q(d,v["den"])**2 for d in v["direction"]) < 4 for v in proposal["vectors"])

    constant += Q(data_residual["q_upper"])-2*Q(data_residual["centers"][0][0])
    linear = [*ell,Q(2),*[Q(0)]*6]
    constant += infer_angular_constant(proposal,edges,step,linear)
    for j,(center,scale,slope,upper) in enumerate(roofs):
        indices = (4+j,17+j,7+j,20+j)
        for i,a,s,w in zip(indices,slope,scale,SCALE_SINE,strict=True):
            linear[i] += a*w/s
        constant += upper-dot(slope,tuple(c/s for c,s in zip(center,scale,strict=True)))

    height = Q(data["height"])
    assert Q(".086") <= height <= Q(".096")
    scales = as_q(data["radial_positive_scale"])
    assert len(scales)==4 and min(scales)>0
    geometry = base_geometry(height)
    assert len(data["passes"]) == 3
    for stage_index, stage in enumerate(data["passes"]):
        radial_prices = stage["radial"]
        assert len(radial_prices)==8
        current = list(linear)
        offset = constant
        for j,(axis,q,scaling) in enumerate(zip(axes,radial_weights,scales,strict=True)):
            projected = tuple(scaling*a for a in axis)+(Q(0),)*7
            lower = -directed_support(check,geometry,tuple(-a for a in projected),radial_prices[2*j])/scaling
            upper = directed_support(check,geometry,projected,radial_prices[2*j+1])/scaling
            assert lower<=upper
            for i,a in enumerate(axis):
                current[i]+=q*(lower+upper)*a
            offset-=q*lower*upper
        terminal=directed_support(check,geometry,current,stage["terminal"])+offset
        print("Middle region directed upper",float(terminal),"axial height",height,"pass",stage_index+1,flush=True)
        if terminal < Q(data["comparison_upper"]):
            break
        # A profile with gain at least -JOIN_RESERVE must also satisfy
        # this halfspace, since current·head + offset bounds its gain.
        geometry[38+stage_index]=tuple(-x for x in current),offset+JOIN_RESERVE
    assert terminal<Q(data["comparison_upper"])<-JOIN_RESERVE
    print("same-profile chord surplus",
          float(verify_d900_piecewise_chord(Q(".000607"),JOIN_RESERVE)),flush=True)


def verify_attainment(law, target_height):
    head = law_head(law)
    for normal, ceiling in base_geometry(target_height).values():
        assert sum(enclose(a)*b for a,b in zip(normal,head,strict=True)) < enclose(ceiling)
    assert head[3]-enclose(Q(5,9))*head[2] > enclose(Q("-.230"))
    raw = json.loads((SOURCE/"three_cell_d900_observer_head_gate_0920.json").read_text())
    first = [Q(0)]*16
    for i, multiplier in raw["query"]["ineq_multipliers"]:
        assert 0<=i<32 and multiplier>0
        first[i%16] += Q(-multiplier if i<16 else multiplier,D)
    value = sum(enclose(a)*b for a,b in zip(first,head,strict=True))-enclose(Q(raw["support_cap"]))
    assert value < 0
    second = json.loads((SOURCE/"three_cell_d900_southern_observer_0920.json").read_text())["plane"]
    value = sum(enclose(a)*b for a,b in zip(as_q(second["head_normal"]),head,strict=True))
    assert value < enclose(Q(second["constant"]))
    cap = load_xz("three_cell_d900_far_southern_cap_0920.json.xz")
    normal, center = map(as_q,(cap["normal"],cap["center"]))
    height = sum(enclose(a)*(h-enclose(c)) for a,h,c in zip(normal,head,center,strict=True))
    assert enclose(Q(".09283")) < height < enclose(Q(".09284"))
    print("Attained balanced width law below both observer gates, axial height",
          float(height),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-price", action="store_true")
    args = parser.parse_args()
    start = perf_counter()
    ctx.prec = 500
    with lzma.open(SOURCE/"three_cell_d900_middle_signed_roof_proposal_0920.json.xz","rt") as source:
        proposal=json.load(source)
    with lzma.open(SOURCE/"three_cell_d900_signed_middle_0920.json.xz","rt") as source:
        data=json.load(source)
    price=high_price_inputs()[0]
    if args.full_price:
        price_intercept(price,tuple(price["resolution"]))
    ctx.prec=500
    verify_angular_coefficients(proposal)
    features=feature_queries(proposal)
    roof_support=ObserverSupport(128,160,186,(),price,spectral=features)
    roofs=verify_roofs(proposal,data["roofs"],roof_support,Q(data["height"]))
    del roof_support
    verify_terminal(proposal,data,price,roofs,features)
    verify_attainment(data["attained_law"],Q(data["height"]))
    print("Verified continuum support and all roofs, seconds",perf_counter()-start,flush=True)


if __name__=="__main__":
    main()
