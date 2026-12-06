"""Directed two-end trace and radial variance comparisons at .920."""
import json
from pathlib import Path
from fractions import Fraction as Q
import argparse
from flint import arb, arb_poly, ctx
from check_three_cell_d900_width_hulls_0920 import A, aligned, common_coeffs, physical, simplex
from check_three_cell_signed_two_mode_no_go_995 import gamma_half_tail

from check_three_cell_d900_tilted_trace_0920 import (
    INPUT as TT_INPUT,
    ETA as TT_ETA,
    GAIN_GATE as TT_GATE,
    H0 as TT_HEAD,
    LAMBDA as TT_LAMBDA,
    polynomial_probes,
    score_polynomials,
    step_profile as tt_profile,
    tail_abs_square_root,
    polygon_bound,
)
DATA=Path(__file__).with_name("three_cell_d900_width_hulls_0920.json")
R=Q(".92")
T=Q(12)
U_STEPS=32
TARGET_SHELLS=24
R_SUBDIVISIONS=80
def step_profile(name):
    data=json.loads(DATA.read_text())["anchors"][name]
    original=[(Q(a),Q(b),tuple(map(Q,v)),tuple(map(Q,w))) for a,b,v,w in data]
    edges=[Q(0)]
    profile=[]
    for lo,hi,v,w in original:
        for i in range(24):
            edges.append(lo+(hi-lo)*Q(i+1,24))
            profile.append(tuple(a+(b-a)*Q(2*i+1,48) for a,b in zip(v,w,strict=True)))
    assert edges[0]==0 and edges[-1]==1 and all(a<b for a,b in zip(edges[:-1],edges[1:],strict=True))
    assert all(min(v)>=0 and sum(v)==1 for v in profile)
    for i in range(3):
        assert sum((b-a)*v[i] for a,b,v in zip(edges[:-1],edges[1:],profile,strict=True))==Q(1,3)
    return edges,profile


def coarse_width_floors(edges,profile,d):
    result=[]
    j=0
    for i in range(TARGET_SHELLS):
        a,b=Q(i,TARGET_SHELLS),Q(i+1,TARGET_SHELLS)
        assert a in edges and b in edges
        floors=[Q(1,2)]*3
        while edges[j]<b:
            for k,width in enumerate(profile[j]):
                floors[k]=min(floors[k],width,1-width)
            j+=1
        left=(-A(b).log()/d).sqrt()
        right=(-A(a).log()/d).sqrt() if a else None
        result.append((left,right,floors))
    assert j==len(profile)
    return result


def two_end_row(a0,a1,coefficients):
    # The outer Mehler factor falls in t. The inner exponent rises in v.
    pi=arb.pi()
    upper,lower=a1.sqrt(),a0.sqrt()
    total=arb(0)
    for left,right,c,positive,weight in coefficients:
        v=c*(upper if positive else lower)
        x=left-v
        ex=(-x*x).exp()
        if right is None:
            e=ex+v*pi.sqrt()*x.erfc()
        else:
            y=right-v
            e=ex-(-y*y).exp()+v*pi.sqrt()*(x.erfc()-y.erfc())
        total+=weight*(v*v-a0).exp()*e
    return total.upper()


INPUT=Path(__file__).with_name("three_cell_d900_two_end_trace_0920.json")
PACKET=json.loads(INPUT.read_text())

def triangle_bound(q,curvature,slope,multiplier):
    a=tuple(v-A(multiplier) for v in curvature)
    c=-A(multiplier*sum((x-Q(1,3))**2 for x in q))
    result=[]
    for mask in range(8):
        positive=[bool(mask&(1<<i)) for i in range(3)]
        lo=tuple(Q(0) if z else -v for z,v in zip(positive,q,strict=True))
        hi=tuple(1-v if z else Q(0) for z,v in zip(positive,q,strict=True))
        b=tuple((s.upper() if z else s.lower())-A(2*multiplier*(v-Q(1,3)))
                for s,z,v in zip(slope,positive,q,strict=True))
        v=polygon_bound(a,b,lo,hi)
        if v is not None:
            result.append(v)
    assert result
    return c+max(result)


def compare(case):
    GAIN_GATE=Q(case["trace_threshold"])
    H0=tuple(map(Q,case["head_center"]))
    LAMBDA=Q(case["lambda"])
    GAMMA=tuple(map(Q,case["balance_prices"]))
    ETA=tuple(map(Q,case["head_prices"]))
    assert LAMBDA>0
    ctx.prec=230
    pi=arb.pi()
    r=A(R)
    d=1-r*r
    L=r/(2*pi*d).sqrt()
    edges,profile=step_profile(case["anchor"])
    if case["name"]=="central":
        assert (edges,profile)==tt_profile(TT_DATA["reference"])
    score,score_error=score_polynomials(r,edges,profile)
    tests=polynomial_probes()
    widths=[(lo,hi,q,q) for lo,hi,q in zip(edges[:-1],edges[1:],profile,strict=True)]
    x1,t1,x2,t2=physical(widths)
    target=(x1,x1+t1,x2,x2+t2)
    p1,p2=(A(ETA[0]+ETA[1]),A(ETA[1])),(A(ETA[2]+ETA[3]),A(ETA[3]))
    cap=A(T)
    total=arb(0)
    shells=coarse_width_floors(edges,profile,d)
    su=[Q(k,U_STEPS) for k in range(U_STEPS+1)]
    for i,(l,h,q,_) in enumerate(widths):
        if (-A(h).log())>cap:
            continue
        lo=-A(h).log()
        hi=cap if l==0 else min(cap,-A(l).log())
        if not lo<hi:
            continue
        # The integer is only a subdivision choice.
        pieces=max(1,int(float((hi-lo).upper())*R_SUBDIVISIONS)+1)
        costs=[]
        for k,w in enumerate(q):
            args=[]
            for a,b in zip(su[:-1],su[1:],strict=True):
                for left,right,floors in shells:
                    x=a*(min(w,1-w)+floors[k])
                    args.append((left,right,A(x).cos_pi(),x<=Q(1,2),A(b*b-a*a)))
            costs.append(args)
        for j in range(pieces):
            left=lo+(hi-lo)*j/pieces
            right=lo+(hi-lo)*(j+1)/pieces
            tl,tu=r*r*left/d,r*r*right/d
            curvature=[two_end_row(tl,tu,angles) for angles in costs]

            rl,ru=(2*left).sqrt(),(2*right).sqrt()
            rm=(rl+ru)/2
            tm=rm**2/2
            E=L*(ru-rl)+score_error
            x=(tm/d).sqrt()
            den=(-r*r*tm/d).exp()
            score_t=[f(x)*den+arb(0,E.upper()) for f in score[i]]
            midpoint=(left+right)/2
            cell_rad=(right-left)/2
            u0=arb(0,cell_rad.upper())
            shifted=arb_poly([midpoint,arb(1)])
            phi1,phi2=[f(shifted)(u0) for f in tests]
            slope=[score_t[k]-A(GAMMA[k])-p1[k]*phi1-p2[k]*phi2 for k in range(2)]
            slope.append(score_t[2])
            bound=triangle_bound(q,curvature,slope,LAMBDA)
            total+=((-left).exp()-(-right).exp())*bound

    # Discard the negative trace charge and bound the whole unbounded tail.
    tail_mass=(-cap).exp()
    tail_row=tail_mass+2*r*(pi/d).sqrt()*(pi.sqrt()/2)*gamma_half_tail(cap)
    price1=max(Q(0),ETA[0]+ETA[1],ETA[1])-min(Q(0),ETA[0]+ETA[1],ETA[1])
    price2=max(Q(0),ETA[2]+ETA[3],ETA[3])-min(Q(0),ETA[2]+ETA[3],ETA[3])
    gamma=max(GAMMA)-min(GAMMA)
    tail=2*tail_row+(2+A(gamma))*tail_mass
    tail+=A(price1)*tail_abs_square_root(tests[0],cap)+A(price2)*tail_abs_square_root(tests[1],cap)

    anchor=aligned(r,edges,profile)-simplex(r)
    head_correction=sum(A(a)*(A(b)-c) for a,b,c in zip(ETA,H0,target,strict=True))
    upper=anchor+total+tail+A(LAMBDA*GAIN_GATE)+head_correction
    radial_trace=sum((h-l)*sum((x-Q(1,3))**2 for x in q) for l,h,q,_ in widths)
    actual_gate=A(LAMBDA*(radial_trace-GAIN_GATE))-head_correction
    print("gate target",radial_trace,[x.mid() for x in target],"actual gate difference",actual_gate,flush=True)
    print("anchor",anchor,"support",total,"tail",tail,"directed gain upper",upper.upper(),flush=True)
    assert -upper>A(Q(case["right_deficit"])),upper
    curvature=3/(2*pi*pi)*(1/d+pi*r/(d*d.sqrt())
                          +pi*r/(8*(1-r*r/4)**(arb(3)/2)))
    assert curvature<A(Q("8.4"))
    surplus=-upper-A(Q(PACKET["gate_allowance"]))-curvature*A(Q(".028")**2/2)
    assert surplus>A(Q(".000126126")),surplus
    print(case["name"],"join reserve coefficient",surplus.lower(),flush=True)




SIZE,PHASE=64,32
TT_DATA=json.loads(TT_INPUT.read_text())
def law(record,reverse=False):
    es,p=tt_profile(record,reverse)
    return [(lo,hi,q,q) for lo,hi,q in zip(es[:-1],es[1:],p,strict=True)]


def weights_from_ref(reference):
    # Work in ascending survival. The unbounded outer panel is omitted.
    edges=[Q(j,SIZE) for j in range(SIZE+1)]
    lows,highs=[],[]
    j=0
    for a,b in zip(edges[:-1],edges[1:],strict=True):
        while reference[j][1]<=a:
            j+=1
        bands=[]
        k=j
        while k<len(reference) and reference[k][0]<b:
            bands.append(reference[k][2])
            k+=1
        lows.append([min(q[i] for q in bands) for i in range(3)])
        highs.append([max(q[i] for q in bands) for i in range(3)])
    r=A(R)
    d=1-r*r
    ex=[-A(v).log() for v in edges[1:]]
    sq=[x.sqrt() for x in ex]
    C=[]
    angular=[(Q(u,PHASE),Q(2*u+1,4*PHASE**2)) for u in range(PHASE)]
    for i in range(3):
        data=[[arb(0) for _ in edges[:-1]] for _ in edges[:-1]]
        for j in range(1,SIZE):
            for k in range(j,SIZE):
                dif=max(highs[j][i]-lows[k][i],highs[k][i]-lows[j][i])
                assert 0<=dif<=1
                decay=(-r*r*(ex[j-1]+ex[k-1])/d).exp()/d
                short=2*r/d*sq[j]*sq[k]
                long=2*r/d*sq[j-1]*sq[k-1]
                coefficient=arb(0)
                for u,w in angular:
                    x=1-u*(1-dif)
                    c=A(x).cos_pi()
                    scale=short if x<=Q(1,2) else long
                    coefficient+=A(w)*(scale*c).exp()
                v=(decay*coefficient).lower()
                data[j][k]=data[k][j]=v
        C.append(data)
    return edges,C


def difference_laws(a,first,second):
    E,co=common_coeffs([("v",first),("w",second)])
    res=[]
    for lo,hi,(x,y),(z,w) in zip(E[:-1],E[1:],co[0],co[1],strict=True):
        assert not any(y) and not any(w)
        p=tuple((1-a)*v+a*u for v,u in zip(x,z,strict=True))
        res.append((lo,hi,p,p))
    return res


def moments(p,q,edges):
    E,co=common_coeffs([("p",p),("q",q)]+[("panels",[(u,v,(0,0,0),(0,0,0)) for u,v in zip(edges[:-1],edges[1:],strict=True)])])
    first=[[Q(0)]*3 for _ in edges[:-1]]
    second=[[Q(0)]*3 for _ in edges[:-1]]
    j=0
    for lo,hi,(x,y),(z,w) in zip(E[:-1],E[1:],co[0],co[1],strict=True):
        assert not any(y) and not any(w)
        while edges[j+1]<=lo:
            j+=1
        assert hi<=edges[j+1]
        for i in range(3):
            delta=x[i]-z[i]
            first[j][i]+=(hi-lo)*delta
            second[j][i]+=(hi-lo)*delta*delta
    return first,second


def lower_debit(p,q,edges,C):
    m=[hi-lo for lo,hi in zip(edges[:-1],edges[1:],strict=True)]
    b,v=moments(p,q,edges)
    value=arb(0)
    for i in range(3):
        for j in range(1,SIZE):
            for k in range(j,SIZE):
                f=m[k]*v[j][i]+m[j]*v[k][i]-2*b[j][i]*b[k][i]
                assert f>=0
                value+=(1 if j==k else 2)*C[i][j][k]*A(f)
    # Bernstein conversion subtracts endpoint values, so keep both sides
    # of the enclosure for this fixed lower-kernel quadratic.
    return value


def metrics(rows):
    a,b,c,z=physical(rows)
    h=(a,a+b,c,c+z)
    trace=sum((hi-lo)*sum((x-Q(1,3))**2 for x in p) for lo,hi,p,_ in rows)
    return trace,h


def gate(trace,h,eta,lam,r0,head):
    return A(Q(lam)*(trace-Q(r0)))+sum(A(Q(x))*(c-A(b)) for x,c,b in zip(eta,h,head,strict=True))



def separation(rows,mask):
    wh=json.loads(DATA.read_text())
    laws={name:[(Q(a),Q(b),tuple(map(Q,v)),tuple(map(Q,w))) for a,b,v,w in vals]
          for name,vals in wh["anchors"].items()}
    region=next(z for z in wh["regions"] if z["name"]==mask["hull"])
    e,co=common_coeffs([("mixture",rows)]+[(k,laws[k]) for k in region["anchors"]])
    theta=[tuple(map(Q,row)) for row in mask["theta"]]
    assert len(theta)==len(e)-1 and all(len(row)==3 and max(map(abs,row))<=1 for row in theta)
    scores=[
        sum((hi-lo)*sum(z*(a+b*(lo+hi)/2) for z,a,b in zip(test,u0,u1,strict=True))
            for lo,hi,test,(u0,u1) in zip(e[:-1],e[1:],theta,col,strict=True))
        for col in co
    ]
    gap=scores[0]-max(scores[1:])
    assert gap==Q(mask["score_lower"])
    return gap


def debited_family():
    # The first case uses the same reference width law as TT1.
    case=PACKET["cases"][0]
    q=law(TT_DATA["reference"])
    reference_edges,reference_widths=step_profile(case["anchor"])
    assert q==[(lo,hi,p,p) for lo,hi,p in
               zip(reference_edges[:-1],reference_edges[1:],reference_widths,strict=True)]
    e,C=weights_from_ref(q)
    low=law(TT_DATA["attained"]["highy"]["law"],True)
    high=law(TT_DATA["high_trace"]["law"])
    start,stop=map(Q,PACKET["mixture_interval"])
    middle=(start+stop)/2
    table=[]
    for alpha in (start,middle,stop):
        p=difference_laws(alpha,low,high)
        trace,h=metrics(p)
        n=lower_debit(p,q,e,C)
        g1=gate(trace,h,TT_ETA,TT_LAMBDA,TT_GATE,TT_HEAD)
        g2=gate(trace,h,case["head_prices"],case["lambda"],case["trace_threshold"],tuple(map(Q,case["head_center"])))
        x,y,z,w=h
        assert A(Q(".208"))<x<A(Q(".229")) and A(Q(".106"))<y<A(Q(".125"))
        assert x<2*y and y<2*x
        assert z>0 and w<A(Q(".14")) and w-A(Q(5,9))*z>A(Q("-.230"))
        table.append((g1,g2,g2-n))
    # These are quadratic functions of alpha. All values on the
    # interval lie between the extrema of their Bernstein coefficients.
    for j in range(3):
        p0,pm,p1=(x[j] for x in table)
        b=(p0,2*pm-(p0+p1)/2,p1)
        if j==0:
            assert min(z.lower() for z in b)>A(Q(".0249"))
        elif j==1:
            assert min(z.lower() for z in b)>A(Q(".00254"))
        else:
            assert max(z.upper() for z in b)<A(Q(".00079"))
            print("mixture reduced gate upper",max(z.upper() for z in b),flush=True)

    E,co=common_coeffs([("lo",low),("hi",high)])
    length=sum((hi-lo)*sum(abs(a-b) for a,b in zip(v,w,strict=True))
               for lo,hi,(v,s),(w,t) in zip(E[:-1],E[1:],co[0],co[1],strict=True))
    assert (1-stop)*length>Q(".13")
    sep=min(separation(difference_laws(middle,low,high),mask)
            for mask in PACKET["mixture_separators"])
    minimum=sep-(stop-start)*length/2
    assert minimum>Q(".10")
    assert A(minimum)**2/(3*(arb.pi()/2).sqrt())>A(Q(".00033"))
    assert A(minimum)>arb(3).sqrt()*A(Q(".005"))
    print("mixture L1 separation from every old width hull",float(minimum),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("central","upper_y","upper_x","family","all"),default="all")
    args=parser.parse_args()
    ctx.prec=230
    if args.case!="family":
        for case in PACKET["cases"]:
            if args.case=="all" or args.case==case["name"]:
                compare(case)
    if args.case in ("family","all"):
        debited_family()


if __name__=="__main__":
    main()
