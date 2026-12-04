"""Verify the clipped and carried angular stage-66 endpoint comparison."""
from fractions import Fraction as Q
import json
from pathlib import Path
from unittest.mock import patch
from flint import arb, arb_poly, ctx
import check_three_cell_stage58_zero_reserve_low as low
import check_three_cell_stage112_shaped_terminal as previous
import check_three_cell_stage88_directional_786 as mode
import check_three_cell_joint_shaped_additive_extraction as joint
from three_cell_stage112_tilt2_modulus import tilt_two_resolvent, verify_ap_cap
from three_cell_sine_full_resolvent import full_resolvent
from check_three_cell_restricted_profile_rho75 import finite_enclosure

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import lzma

import check_three_cell_stage58_directional_788 as lineage
import check_three_cell_stage180_terminal_786 as angular_replay

RATE=Q(197,250)
LINEAGE_RESERVE=Q(1,200000)
F1=Q(259911,100000)
TARGET=Q(127,2000)
STAGE=66
MODAL_PRICE=Q(159,1000)
BALANCE_PRICE=Q(-23,500)
GAP=Q(1,100000)
RECEIPT=Path(__file__).with_name("three_cell_stage66_carried_angular_verification.json.xz")

def proof_pins():
    root = Path(__file__).parent
    pair_sources = [
        root / name for name in (
            "check_three_cell_sharp_two_mode.py", "three_cell_sharp_two_mode_verification.json",
            "check_three_cell_optimized_angular.py", "three_cell_optimized_angular_verification.json",
        )
    ]
    sources = (
        Path(__file__), lineage.RECEIPT, Path(previous.__file__), Path(joint.__file__),
        joint.RECEIPT, Path(tilt_two_resolvent.__code__.co_filename),
        Path(full_resolvent.__code__.co_filename), Path(angular_replay.__file__), *pair_sources,
    )
    return lineage.proof_pins() | {
        path.name: sha256(path.read_bytes()).hexdigest() for path in sources
    }


EDGES = tuple(map(Q, (
    "0", ".031", ".04", ".044", ".046", ".05", ".052", ".054",
    ".056", ".058", ".06", ".061", ".0615", ".06175", ".062",
    ".06225", ".0625", ".063", ".06325", ".0635",
)))
SCALAR_EDGE = Q(27, 500)
PANELS = 30_000

def quartic_lower(delta, c, u, v, right):
    poly = arb_poly([delta,-2*delta,c,-u,-v])
    derivative=poly.derivative()
    if not right > 0:
        return delta
    best=min(poly(arb(0)).lower(),poly(right).lower())
    pending=[(arb(0),right,0)]
    while pending:
        lo,hi,depth=pending.pop()
        interval=lo.union(hi)
        derivative_range=derivative(interval)
        if derivative_range>=0:
            best=min(best,poly(lo).lower())
        elif derivative_range<=0:
            best=min(best,poly(hi).lower())
        else:
            mid=(lo+hi)/2
            bound=(poly(mid)-abs(derivative_range).upper()*(hi-lo)/2).lower()
            if bound>=best:
                continue
            if depth>=18:
                best=min(best,bound)
            else:
                pending.append((lo,mid,depth+1))
                pending.append((mid,hi,depth+1))
    return best

def quadratic_lower(delta,s,left,right):
    point=delta/(delta+s)
    if point<left:
        return (delta*(left-1)**2+s*left**2).lower()
    if point>right:
        return (delta*(right-1)**2+s*right**2).lower()
    return (delta*s/(delta+s)).lower()

def clipped_lower(delta, floor, q, d3, d4, budget, weight, hmax, right):
    s=(floor-budget).lower()
    c=(q-budget).lower()
    t=weight.lower()
    if not (c>s and s>0 and t>=0):
        raise ValueError(f"Bad shape coefficients: {c} {s} {t}")
    if hmax is None:
        return quadratic_lower(delta,t*s,arb(0),right)
    u=(d3*hmax).upper()
    v=(d4*hmax**2).upper()
    if not u+v>0:
        return quadratic_lower(delta,t*c,arb(0),right)
    crossing=2*(c-s)/(u+(u*u+4*v*(c-s)).sqrt())
    clipped=min(crossing.upper(),right)
    lower=quartic_lower(delta,delta+t*c,t*u,t*v,clipped)
    if crossing.lower()<right:
        lower=min(lower,quadratic_lower(delta,t*s,crossing.lower(),right))
    return max(arb(0),lower)

def minimizer_box(delta, floor, q, d3, d4, budget, weight, switch, amplitude, g):
    magnitude=abs(g)
    limit=(2*magnitude.upper()).upper()
    if not limit>0:
        return arb(0)
    def derivative(x):
        z=amplitude*x
        quadratic=delta*(x-magnitude)+weight*(floor-budget)*x
        if z>switch:
            return quadratic
        quartic=delta*(x-magnitude)+weight*x*(q-budget-3*d3*z/2-2*d4*z*z)
        if z<switch:
            return quartic
        return quartic.union(quadratic)
    def radius_bound(lower):
        a,b=arb(0),limit
        for _ in range(24):
            mid=(a+b)/2
            value=derivative(mid)
            accept = (value<0) if lower else (not value>0)
            if accept:
                a=mid
            else:
                b=mid
        return a if lower else b
    hi=radius_bound(False)
    if g>0:
        return radius_bound(True).union(hi)
    if g<0:
        return (-hi).union(-radius_bound(True))
    return (-hi).union(hi)

def common_good_bound(bad_costs, pair_costs):
    """Lower the multilinear energy using one good-mass variable per cell."""
    scale = 1 << 50
    def integer_lower(value):
        return int((value.lower()*scale).floor().unique_fmpz())

    bad = [integer_lower(value) for value in bad_costs]
    edges = [[integer_lower(value) for value in row] for row in pair_costs]
    active = set(range(len(bad)))
    remaining_degree = list(map(sum, edges))
    fixed_good_degree = [0]*len(bad)
    constant = 0
    while True:
        changed = False
        for i in sorted(active):
            if bad[i] >= fixed_good_degree[i]+remaining_degree[i]:
                active.remove(i)
                constant += fixed_good_degree[i]
                for j in active:
                    remaining_degree[j] -= edges[j][i]
                    fixed_good_degree[j] += edges[j][i]
                changed = True
            elif bad[i] <= fixed_good_degree[i]:
                active.remove(i)
                constant += bad[i]
                for j in active:
                    remaining_degree[j] -= edges[j][i]
                changed = True
        if not changed:
            break

    # Start with every unresolved vertex good. Deleting a bad vertex
    # removes at most the sum of its incident active and fixed-good edges.
    total = constant + sum(fixed_good_degree[i] for i in active)
    total += sum(remaining_degree[i] for i in active)//2
    total += sum(min(0, bad[i]-fixed_good_degree[i]-remaining_degree[i]) for i in active)
    return arb(total)/scale


def angular_pair_sum(cells, total_mass, coupling):
    params = []
    bad_costs = []
    for a,b,h,residual,distance_sq,mass in cells:
        mass = mass.lower()
        penalty = (residual/(2*total_mass)).lower()
        if not (penalty>0 and mass>0):
            raise ValueError("The angular cell has nonpositive mass or weight")
        params.append((a,b,h,1/penalty,(penalty*distance_sq).lower(),mass))
        bad_costs.append((residual*distance_sq*mass).lower())

    count = len(params)
    links = [[arb(0)]*count for _ in range(count)]
    paired = arb(0)
    for i, (a,b,h,inv,bad,mass) in enumerate(params):
        for j in range(i+1,count):
            a1,b1,h1,inv1,bad1,mass1 = params[j]
            distance = max(arb(0),(h1.lower()-h.upper()).lower(),(h.lower()-h1.upper()).lower())
            kernel = coupling(a,b,a1,b1)
            good = (distance**2/(inv+inv1+1/kernel)).lower()
            both_mass = 2*mass*mass1
            links[i][j] = links[j][i] = (both_mass*good).lower()
            paired += both_mass*min(bad,bad1,good)
    return max(arb(0), paired.lower(), common_good_bound(bad_costs,links))


def angular_bonus(delta, floor,q,d3,d4,budget, amplitude, cap, pg,center,row, r):
    # A single angular budget valid throughout the reflected chord.
    ex = low.P.exact
    rminus=ex(Q(393,500))
    d=1-r*r
    dminus=1-rminus*rminus
    K=ex(Q(1531,1000))
    epsilon=ex(Q(1,20))
    cmin=(arb.pi()*(arb(1)/3+epsilon)).cos()
    cmax=(arb.pi()*(arb(1)/3-epsilon)).cos()
    if not cmax*(1-cmin*cmin)/cmin<K:
        raise ValueError("The angular cube is outside the calibrated coefficient")
    zeta=1+r*K/4
    zeta_root=zeta.sqrt()
    square=low.mode.signed.square_enclosure
    sqrtpi=arb.pi().sqrt()
    gamma=arb.pi()*r/(20*zeta**3)*(rminus/r)*(d/dminus)**2
    distance_coefficient=K*rminus*d/(4*dminus)
    cutoff=(epsilon*(arb(3)/2).sqrt()/amplitude).lower()
    switch=2*(q-floor)/(d3+(d3*d3+4*d4*(q-floor)).sqrt())
    def cdf(x):
        u=zeta_root*x
        return u.erf()-2*u*(-u*u).exp()/sqrtpi
    N=180
    coords=[ex(Q(1,2)+Q(17,10)*j/N) for j in range(N+1)]
    cdfs=list(map(cdf,coords))
    total_mass=cdfs[-1]-cdfs[0]
    cells=[]
    for a,b,fa,fb in zip(coords,coords[1:],cdfs,cdfs[1:]):
        y=a.union(b)
        y2=square(y)
        polynomial=row(y)
        residual_weight=y*polynomial*(-r*r*y2).exp()/4
        field=(pg(y)*(-r*r*y2).exp()-center)/residual_weight
        shape_weight=(r/(2*arb.pi())*8/sqrtpi)/polynomial
        end=switch/amplitude
        if not (delta*(end-abs(field))+
                shape_weight*end*(floor-budget-d3*switch/2-d4*square(switch)))>0:
            raise ValueError(f"No interior shape minimum on angular cell {a},{b}")
        h=minimizer_box(delta,floor,q,d3,d4,budget,shape_weight,switch,amplitude,field)
        hz=(amplitude*abs(h)).upper()
        if not (abs(h).upper()<cap and hz<switch):
            raise ValueError("The shape optimizer must lie inside the clipped quartic branch")
        curvature=(delta+shape_weight*(floor-budget-2*d3*hz-d4*(2*switch*hz+3*hz*hz))).lower()
        if not curvature>0:
            raise ValueError(f"No quadratic growth on angular cell {a},{b}: {curvature}")
        residual_over_mass=polynomial*sqrtpi*((zeta-1)*y2).exp()/(8*zeta**(arb(3)/2))
        residual = (curvature*residual_over_mass).lower()
        distance = max(arb(0),(cutoff-abs(h).upper()).lower())
        cells.append((a,b,h,residual,distance**2,fb-fa))

    v=ex(Q(3,16))
    def angular_coefficient(a):
        if a*(1+v)<1:
            return a*(a*v).exp()/10
        if a*(1+v)>1:
            return (1+v)*a*a*(1-a).exp()/10
        return (a*(a*v).exp()/10).union((1+v)*a*a*(1-a).exp()/10)

    def coupling(a,b,a1,b1):
        separation = max(arb(0),(a1-b).lower())
        first = (gamma*(distance_coefficient*separation**2).exp()).lower()
        aleft = (2*rminus*d*a*a1/dminus).lower()
        aright = (2*r*b*b1).upper()
        joint = min(angular_coefficient(aleft).lower(),angular_coefficient(aright).lower())
        density = (arb.pi()*d/(4*dminus*zeta**3*b*b1)
                   *((zeta-1)*(a*a+a1*a1)).exp()).lower()
        return max(first,(joint*density).lower())

    complete = angular_pair_sum(cells,total_mass,coupling)
    retained = [cell for cell in cells if cell[4]>0]
    if not retained:
        return complete
    trimmed = angular_pair_sum(retained,sum(cell[5] for cell in retained),coupling)
    return max(complete,trimmed)




def replay(stage):
    ctx.prec=128
    epsilon=Q(0)
    P=mode.proof
    ex=P.exact
    sq=mode.signed.square_enclosure
    rr=ex(RATE)
    f1=F1
    tau_theta,xi=previous.theta,previous.xi
    raw_cost=ex(f1)+11*tau_theta/4+2*(1-tau_theta)+27*xi/16
    mean_cost=ex(f1)+5*tau_theta/4+2*(1-tau_theta)-27*xi/16
    with patch.object(mode.signed,"RESERVE",epsilon):
        ws,beta,G,tau,S=mode.signed.field_gram(stage)
        delta = arb(7)/8
        if not finite_enclosure(G)[-1] < tau-delta:
            raise ValueError("The complementary spectral coercivity failed")
        (pg,center),(pf,cf),U,_=mode.metric(stage)
        angular=mode.flat.base.cc10.proof.spent.sharp_moments(len(ws))
        _,_,_,_,_,part,_=mode.flat.flat_parts(rr,RATE,RATE,angular,len(ws),f1,Q(0))
        assert ws[1]<part[1]
    price=ex(MODAL_PRICE)
    pg+=price/delta*pf
    center+=price/delta*cf
    balance=ex(BALANCE_PRICE)
    ww=P.a_row(stage["spectrum"]["ww"])
    center-=balance/delta
    verify_ap_cap()
    if not (rr>arb(59)/78 and Q(59,78)>2*joint.BETA
            and 11*(Q(59,78)-2*joint.BETA)>joint.ALPHA+4*joint.CHI):
        raise ValueError("Nonpositive cubic budget after the joint tilt correction")
    second=tilt_two_resolvent(rr,stage,arb(3),reserve=ex(epsilon),panels=1400)
    assert second[3]>0
    fee=(sq(rr)*second[0].upper()/(32*arb.pi()**2)).upper()
    U+=fee+(sq(price)+ww*sq(balance))/delta
    raw,*_=full_resolvent(rr,stage,arb(7)/2,reserve=ex(epsilon),panels=1400)
    validate=P.phase.base.rescale(previous.validate_shape,"<zero-reserve terminal shape>",{
        "floor=arb(6)":"floor=arb(61)/10",
    })
    C=arb(25)
    validate.__globals__.update(C=C,MEAN=mean_cost)
    floor,a2,a3,a4=validate()
    print("Zero-reserve terminal diagnostics",STAGE,"U",U.upper(),"delta",delta,
          "raw ratio",raw.upper(),"AP fee",fee,"modal price",price,"balance price",balance,flush=True)
    rows=arb_poly(list(map(P.a_row,stage["bank"]["row"])))
    rr2=sq(rr)
    pi=arb.pi()
    f=rr/(2*pi)*8/pi.sqrt()
    if (EDGES[0]!=0 or EDGES[-1]!=TARGET or SCALAR_EDGE not in EDGES
            or any(not a<b for a,b in zip(EDGES,EDGES[1:]))):
        raise ValueError("Incomplete amplitude cover")
    cuts=list(zip(EDGES,EDGES[1:]))
    priced=[(ex(c),raw_cost+C*raw.upper()*sq(ex(c))) for _,c in cuts]
    charges=[arb(0) for _ in cuts]
    step=arb(6)/PANELS
    cap=(arb(2)/3).sqrt().upper()
    for j in range(PANELS):
        y=(j*step).union((j+1)*step)
        y2=sq(y)
        polynomial=rows(y)
        if not polynomial>0:
            raise ValueError("The modal row must be positive")
        score=pg(y)*(-rr2*y2).exp()-center
        density=max(arb(0),(8*sq(score)*((2*rr2-1)*y2).exp()/polynomial).lower())
        weight=y*polynomial*(-rr2*y2).exp()/4
        field_min=(abs(score).lower()/weight.upper()).lower()
        field_max=(abs(score).upper()/weight.lower()).upper() if weight.lower()>0 else None
        radial=(f/polynomial).lower()
        for i,((left,_),(amplitude,budget)) in enumerate(zip(cuts,priced,strict=True)):
            top=min(arb(2),(cap/ex(left)/field_min).upper()) if field_min>0 and left>0 else arb(2)
            effect=(amplitude*field_max).upper() if field_max is not None else None
            lower=clipped_lower(delta,floor,a2,a3,a4,budget,radial,effect,top)
            charges[i]+=density*lower*step
    for (left,right),(amplitude,budget),charge in zip(cuts,priced,charges,strict=True):
        bonus=arb(0)
        if left>=SCALAR_EDGE:
            bonus=angular_bonus(delta,floor,a2,a3,a4,budget,amplitude,cap/ex(left),
                                pg,center,rows,rr)
        margin=(charge+bonus-U).lower()
        if not margin>ex(GAP):
            raise ValueError(f"Uncovered stage-66 amplitude interval [{left},{right}]: {margin}")
        print("Stage66 amplitude",left,right,"angular bonus",bonus,"margin",margin,flush=True)


earlier=lineage.earlier
predecessor=lineage.predecessor
P=lineage.P
authenticate=earlier.compiler(predecessor.verify,"<live .788 stage66 low threshold>",{
    earlier.block:"                dispatch(state,tape,pool,workers)",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "        if stage_index==26:\n            raise CheckpointReached":
        """        if stage_index==66:
            state={key:stage[key] for key in interval.STATE_FIELDS} | {
                "bank":captured["bank"],"spectrum":captured["spectrum"]}
            if state!=FIXTURE:
                raise ValueError("The live stage66 state changed")
            replay(state)
            raise CheckpointReached""",
    "if consumed!=[record[0] for record in SCOPES]:":"if tuple(consumed)!=STAGES:",
    "high.singleton.stage_limit(28)":"high.singleton.stage_limit(68)",
    "Complete directed .786 prefix through stage26 with relative reserve 1/4000":
        "Complete directed .788 stage66 clipped and angular comparison",
})
authenticate.__globals__.update(RATE=RATE,RESERVE=LINEAGE_RESERVE,STAGES=lineage.STAGES,
                               dispatch=lineage.dispatch,replay=replay)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--fixed-late-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:
        parser.error("Choose at least one support worker")
    tape=json.loads(lzma.decompress(RECEIPT.read_bytes()))
    if (tape["source_sha256"]!=proof_pins()
            or tape["scope"]!=[str(RATE),str(LINEAGE_RESERVE),STAGE,"0",str(TARGET)]
            or tape["prices"]!=[str(MODAL_PRICE),str(BALANCE_PRICE)]):
        raise ValueError("Changed exact proof sources or scope")
    ctx.prec=128
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        angular_replay.verify_joint_angular(pool)
    if args.fixed_late_only:
        replay(tape["stage"])
    else:
        prefix=json.loads(lzma.decompress(lineage.RECEIPT.read_bytes()))
        if prefix["source_sha256"]!=lineage.proof_pins():
            raise ValueError("Changed exact preceding ten-gain receipt")
        records=prefix["records"]
        if (tuple(row["stage_index"] for row in records)!=lineage.STAGES
                or tuple(Q(row["gain"]) for row in records)!=lineage.GAINS):
            raise ValueError("Changed exact .788 gain sequence")
        authenticate.__globals__["FIXTURE"] = tape["stage"]
        authenticate(records,args.workers)

if __name__=="__main__":
    main()
