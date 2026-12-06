"""Directed all-profile .920 trace gate using the one-end arc Taylor row."""
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial
from flint import arb, arb_poly, arb_mat, ctx
from check_three_cell_d900_width_hulls_0920 import A, Shells, physical, aligned, simplex, common_coeffs
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_signed_two_mode_no_go_995 import gamma_half_tail

INPUT=Path(__file__).with_name("three_cell_d900_tilted_trace_0920.json")
HULL=Path(__file__).with_name("three_cell_d900_width_hulls_0920.json")
PACKET=json.loads(INPUT.read_text())
LEFT,R=map(Q,(PACKET["left_rate"],PACKET["right_rate"]))
T=Q(12)
N=340
U_STEPS=48
R_SUBDIVISIONS=100
GAIN_GATE=Q(PACKET["trace_threshold"])
H0=tuple(map(Q,PACKET["head_center"]))
LAMBDA=Q(PACKET["lambda"])
GAMMA=tuple(map(Q,PACKET["balance_prices"]))
ETA=tuple(map(Q,PACKET["head_prices"]))


def step_profile(packet, reverse=False):
    edges=list(map(Q,packet["edges"]))
    profile=[tuple(map(Q,row)) for row in packet["widths"]]
    if reverse:
        edges.reverse()
        profile.reverse()
    assert len(edges)==len(profile)+1
    assert edges[0]==0 and edges[-1]==1 and all(a<b for a,b in zip(edges[:-1],edges[1:],strict=True))
    assert all(len(v)==3 and min(v)>=0 and sum(v)==1 for v in profile)
    for i in range(3):
        assert sum((b-a)*v[i] for a,b,v in zip(edges[:-1],edges[1:],profile,strict=True))==Q(1,3)
    return edges,profile


def check_attained():
    wh=json.loads(HULL.read_text())
    laws={name:[(Q(a),Q(b),tuple(map(Q,v)),tuple(map(Q,w))) for a,b,v,w in rows]
          for name,rows in wh["anchors"].items()}
    region={g["name"]:g for g in wh["regions"]}
    points=[]
    cases=[*PACKET["attained"].items(),("high trace",PACKET["high_trace"])]
    for name,obj in cases:
        high_trace=(name=="high trace")
        e,q=step_profile(obj["law"],not high_trace)
        rows=[(lo,hi,p,p) for lo,hi,p in zip(e[:-1],e[1:],q,strict=True)]
        trace=sum((hi-lo)*sum((x-Q(1,3))**2 for x in p) for lo,hi,p,_ in rows)
        a,b,c,z=physical(rows)
        head=(a,a+b,c,c+z)
        x,y,v,w=head
        assert A(Q(".208"))<x<A(Q(".229")) and A(Q(".106"))<y<A(Q(".125"))
        assert x<2*y and y<2*x
        assert 0<v and w<A(Q(".14")) and w-A(Q(5,9))*v>A(Q("-.230"))
        gate=A(LAMBDA*(trace-GAIN_GATE))+sum(A(k)*(u-A(v0)) for k,u,v0 in zip(ETA,head,H0,strict=True))
        if high_trace:
            assert gate>A(Q(".794")), gate
            rate_curvature=Q("8.4")
            radius=Q(".13")
            deficits=[simplex(A(v))-aligned(A(v),e,q) for v in (LEFT,R)]
            assert min(deficits)-A(rate_curvature*(R-LEFT)**2/8+radius)>A(Q(".0049"))
            assert Q(".794")-LAMBDA*radius-Q(".12")>0
            print("High-trace center endpoint deficits",[x.lower() for x in deficits],flush=True)
        else:
            assert gate<A(Q("-.002")), gate
            points.append(head)
        assert sorted(rec["hull"] for rec in obj["separation"])==sorted(region)
        smallest_sep=Q(10)
        for rec in obj["separation"]:
            names=region[rec["hull"]]["anchors"]
            edges,coeff=common_coeffs([("target",rows)]+[(k,laws[k]) for k in names])
            theta=[tuple(map(Q,row)) for row in rec["theta"]]
            assert len(theta)==len(edges)-1 and all(len(row)==3 and max(map(abs,row))<=1 for row in theta)
            score=[
                sum((hi-lo)*sum(z*(a+b*(lo+hi)/2) for z,a,b in zip(test,u0,u1,strict=True))
                    for lo,hi,test,(u0,u1) in zip(edges[:-1],edges[1:],theta,col,strict=True))
                for col in coeff
            ]
            separation=score[0]-max(score[1:])
            assert separation==Q(rec["score_lower"])
            smallest_sep=min(smallest_sep,separation)
        assert smallest_sep>Q(".4" if high_trace else ".04")
        print(name,"radial trace",float(trace),"gate slack",gate.upper(),
              "L1 separation from every WH1 hull",float(smallest_sep),flush=True)
    determinant=max((abs(arb_mat([[a-b for a,b in zip(v,s[0],strict=True)] for v in s[1:]]).det())
                     for s in combinations(points,5)),key=lambda x:x.lower())
    assert determinant>A(Q("2.68e-8"))
    assert A(Q(".04"))**2/(3*(arb.pi()/2).sqrt())>A(Q(".00033"))
    assert A(Q(".04"))>arb(3).sqrt()*A(Q(".005"))
    print("gate-attained four-dimensional physical determinant",determinant.lower(),flush=True)


def score_polynomials(r,edges,profile):
    d=1-r*r
    pi=arb.pi()
    shells=Shells(edges,1/d)
    all_scores=[[[arb(0)]*(N+1) for i in range(3)] for p in profile]
    rate=arb(1)
    parity=[arb(1),pi/4]
    gamma=[arb(1),pi.sqrt()/2]
    sine=arb_mat([
       [A(x) for x in v]+[A(x*m).sin_pi()/(m*pi) for m in range(1,N+1) for x in v]
       for v in profile
    ])
    cosine=[
        arb_mat([
            [A(v[i]*m).cos_pi() for v in profile]
            for m in range(N+1)
        ]) for i in range(3)
    ]
    for n in range(N+1):
        m0=n%2
        shell=shells.next(n)
        row=arb_mat(1,len(shell),shell)*sine
        b=parity[m0]
        scale=2*rate/gamma[m0]
        data=[[arb(0)]*(N+1) for i in range(3)]
        for m in range(m0,n+1,2):
            q=scale*b*(1 if m==0 else 2)
            for i in range(3):
                data[i][m]=q*row[0,3*m+i]
            b*=arb(n-m)/(n+m+2)
        for i in range(3):
            part=arb_mat(1,N+1,data[i])*cosine[i]
            for j in range(len(profile)):
                all_scores[j][i][n]=part[0,j]
        if m0:
            parity[1]*=arb((n+2)**2)/((n+1)*(n+3))
        gamma[m0]*=1+arb(n)/2
        rate*=r

    # Uniform pointwise error: each n contributes at most n+1 angular terms.
    # For n>N its radial majorant increases up to the physical cutoff T.
    v=A(T)/d
    n0=N+1
    assert 2*r*r*v < n0
    ratio=r*r*v*(n0+3)/((n0+1)*(2+arb(n0)/2-1))
    assert ratio < A(Q(2,5))
    tail=arb(0)
    for n in (n0,n0+1):
        tail+=2*(-r*r*v).exp()*(n+1)*(r*v.sqrt())**n/(1+arb(n)/2).gamma()
    tail/=A(Q(3,5))
    assert tail<A(Q("1e-12")),tail
    return tuple(tuple(arb_poly(row) for row in label) for label in all_scores),tail.upper()


def polynomial_probes():
    out=[]
    for coeff in directions():
        poly=[Q(0)]*(len(coeff)+1)
        for n,c in enumerate(coeff,1):
            for j in range(n+1):
                poly[j]+=c*Q((-1)**j*comb(n,j),factorial(j))
        out.append(arb_poly(list(map(A,poly))))
    return out


def tail_abs_square_root(probe,t):
    coeff=(probe*probe).coeffs()
    factorial_moment=arb(1)
    power=arb(1)
    total=arb(0)
    for i,c in enumerate(coeff):
        total+=c*factorial_moment
        power*=t
        factorial_moment=(i+1)*factorial_moment+power
    # Cauchy under ordinary radial measure on [t,infty).
    return (-t).exp()*total.sqrt()


def line_bound(a,b,c,lo,hi):
    lower,upper=map(A,(lo,hi))
    result=[a*lower**2+b*lower+c,a*upper**2+b*upper+c]
    if a<0:
        t=-b/(2*a)
        if not (t<lower or t>upper):
            result.append(c-b*b/(4*a))
    else:
        assert a>=0, a
    return max(v.upper() for v in result)


def polygon_bound(a,b,lo,hi):
    result=[]
    for i in range(3):
        j,k=[v for v in range(3) if v!=i]
        for x in (lo[i],hi[i]):
            left=max(lo[j],-x-hi[k])
            right=min(hi[j],-x-lo[k])
            if left>right:
                continue
            z=A(x)
            c=a[i]*z*z+b[i]*z+a[k]*z*z-b[k]*z
            result.append(line_bound(a[j]+a[k],b[j]-b[k]+2*a[k]*z,c,left,right))
    if not result:
        return None
    h0,h1=a[0]+a[2],a[1]+a[2]
    det=h0*h1-a[2]**2
    if h0<0 and det>0:
        l0,l1=b[0]-b[2],b[1]-b[2]
        x=(a[2]*l1-h1*l0)/(2*det)
        y=(a[2]*l0-h0*l1)/(2*det)
        z=-x-y
        if all(not (v<A(c) or v>A(d)) for v,c,d in zip((x,y,z),lo,hi,strict=True)):
            result.append((l0*x+l1*y)/2)
    else:
        assert h0>=0 or det<=0, (a,det)
    return max(v.upper() for v in result)


def triangle_bound(q,curvature,slope):
    a=tuple(v-A(LAMBDA) for v in curvature)
    c=-A(LAMBDA*sum((x-Q(1,3))**2 for x in q))
    result=[]
    for mask in range(8):
        positive=[bool(mask&(1<<i)) for i in range(3)]
        lo=tuple(Q(0) if z else -v for z,v in zip(positive,q,strict=True))
        hi=tuple(1-v if z else Q(0) for z,v in zip(positive,q,strict=True))
        b=tuple((s.upper() if z else s.lower())-A(2*LAMBDA*(v-Q(1,3)))
                for s,z,v in zip(slope,positive,q,strict=True))
        v=polygon_bound(a,b,lo,hi)
        if v is not None:
            result.append(v)
    assert result
    return c+max(result)


def main():
    ctx.prec=230
    pi=arb.pi()
    r=A(R)
    d=1-r*r
    L=r/(2*pi*d).sqrt()
    edges,profile=step_profile(PACKET["reference"])
    score,score_error=score_polynomials(r,edges,profile)
    tests=polynomial_probes()
    widths=[(lo,hi,q,q) for lo,hi,q in zip(edges[:-1],edges[1:],profile,strict=True)]
    x1,t1,x2,t2=physical(widths)
    target=(x1,x1+t1,x2,x2+t2)
    p1,p2=(A(ETA[0]+ETA[1]),A(ETA[1])),(A(ETA[2]+ETA[3]),A(ETA[3]))
    cap=A(T)
    total=arb(0)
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
        costs=[
            [A(b*b-a*a) for a,b in zip(su[:-1],su[1:],strict=True)],
            [[A(min(v,1-v)*a).cos_pi() for a in su[:-1]] for v in q]
        ]
        for j in range(pieces):
            left=lo+(hi-lo)*j/pieces
            right=lo+(hi-lo)*(j+1)/pieces
            tl,tu=r*r*left/d,r*r*right/d
            baseline=(-tl).exp()
            root=tu.sqrt()
            curvature=[]
            for cosines in costs[1]:
                C=baseline
                for c,w in zip(cosines,costs[0],strict=True):
                    C+=w*c*(pi*tu).sqrt()*((1-c*c)*(-tl)).exp()*(1+(c*root).erf())
                curvature.append(C.upper())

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
            bound=triangle_bound(q,curvature,slope)
            total+=((-left).exp()-(-right).exp())*bound
        if i%48==0:
            print("processed",i,"intercept",total.upper(),flush=True)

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
    assert upper<A(Q("-.0036240531")),upper
    dl=1-r*r
    curvature=3/(2*pi*pi)*(1/dl+pi*r/(dl*dl.sqrt())
                          +pi*r/(8*(1-r*r/4)**(arb(3)/2)))
    assert curvature<A(Q("8.4"))
    full_chord=curvature*A((R-LEFT)**2/2)
    surplus=-upper-full_chord
    assert surplus>A(Q(".0003450"))
    print("interval reserve coefficient",surplus.lower(),flush=True)
    check_attained()


if __name__=="__main__":
    main()
