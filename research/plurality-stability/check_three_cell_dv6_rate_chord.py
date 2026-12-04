"""Check the directed second-order DV6 rate chord and its scalar margin."""
import argparse
import json
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
from math import comb, factorial
from flint import arb, ctx


def rat(q):
    p=Fraction(q)
    return arb(p.numerator)/p.denominator


def centered_square_moment(A,B,C,k):
    """E(A+B X+C X²)^2 for X centered Gamma(k,1)."""
    return A*A+(B*B+2*A*C+4*B*C)*k+C*C*(3*k*k+6*k)


def harmonic_cap(n,N):
    fac=arb(2)**(1-n)
    cap=arb(0)
    for m in range(1 if n%2 else 2,n+1,2):
        ab=abs((arb(m)/3).sin_pi())/(m*arb.pi())
        if n<=N:
            bound=6*ab*ab if m==1 else 6*ab*(ab+1/(m*arb.pi()))
        else:
            bound=3*ab*ab
        cap+=fac*comb(n,(n-m)//2)*bound
    return min(cap.upper(),arb(2)/3)


def evaluate(rlo,rhi,J=14,N=12,K=144,segments=16):
    ctx.prec=120
    l,u=Fraction(rlo),Fraction(rhi)
    worst_m=arb(0)
    worst_positive=arb(0)
    worst_negative=arb(0)
    caps={n:harmonic_cap(n,N) for n in range(1,K+1)}
    for j in range(segments):
        r=rat(l+(u-l)*j/segments).union(rat(l+(u-l)*(j+1)/segments))
        d=1-r*r
        b=2*r/d
        e=2*(1+3*r*r)/d**2
        radial=arb(2)/3*max((j*j*(j-1)**2*r**(2*j-4)).upper() for j in range(2,J+1))
        angular=arb(0)
        costp=arb(0)
        costn=arb(0)
        for n in range(1,K+1):
            k=1+arb(n)/2
            weight=d*(2*r)**n*k.gamma()**2/factorial(n)
            if n<=N:
                # A = (log angular probe)' and A' = c−e u, u=t/d.
                mean=arb(n)/(2*r)-r/d
                c=-arb(n)/(2*r*r)+(n+1)*(1+r*r)/d**2
                D0=mean*mean+c-e*k
                D1=-2*mean*b-e
                D2=b*b
                angular+=arb(2)/3*weight*centered_square_moment(D0,D1,D2,k)
            # L = (log diagonal coefficient)' and L' = c−e u.
            mean=arb(n)/r-2*r/d
            c=n*(3*r*r-1)/(r*r*d*d)
            D0=mean*mean+c-e*k
            D1=-2*mean*b-e
            D2=b*b
            l2=centered_square_moment(D0,D1,D2,k).sqrt()
            mquad=D0+D2*k
            # E(Y_±) = (E|Y| ± EY)/2 ≤ (L²(Y) ± EY)/2.
            costp+=weight*(l2+mquad)/2*caps[n]
            costn+=weight*(l2-mquad)/2*caps[n]
        exponent=2*J+2
        eps2=(exponent*(exponent-1)*r**(exponent-2)*(1+1/d)+
              (4*exponent+2)*r**exponent/d**2+8*r**(exponent+2)/d**3)
        worst_m=max(worst_m,(radial+angular).sqrt().upper())
        worst_positive=max(worst_positive,costp.upper())
        worst_negative=max(worst_negative,(costn+arb(2)/3*eps2).upper())
    return worst_m,worst_positive,worst_negative



def chord_upper(rlo,rhi,level_lo,level_hi,projected_norm,curvature):
    kappa=rat("7/10")
    multiplier=rat("251/250")
    V=kappa+(1-kappa)*(multiplier*projected_norm)**2
    constant=rat(level_lo)*V
    penalty=curvature*(rat(rhi)-rat(rlo))**2/2
    slope=(rat(level_hi)-rat(level_lo))*V+penalty
    if slope < 0:
        return constant.upper()
    if slope > 2*penalty:
        return (constant+slope-penalty).upper()
    return (constant+slope*slope/(4*penalty)).upper()



ANCHORS=[("197/250","193/200"),("797/1000","99/100"),
         ("4/5","39/40"),("801/1000","99/100")]
PROJECTION=Path(__file__).with_name("three_cell_dv6_projected_net_inputs.json")


def anchor_price(job):
    from check_three_cell_dv6_projected_net import run
    rate,record=job
    ctx.prec=100
    out=run(record,(rate,rate),("3/10","3/10"),144,1200,48,False)
    value=(out-arb(record['lambda_num'])/record['den']).upper()
    assert value>=0
    return rate,record['theta'],record['phi'],*map(int,value.man_exp())


def max_parabola(left,right,penalty):
    slope=right-left+penalty
    if slope<0:
        return left.upper()
    if slope>2*penalty:
        return right.upper()
    return (left+slope*slope/(4*penalty)).upper()


def replay_anchor_prices(workers=8,output=None):
    """Replay the 47 physical-price supports at all four exact-rate anchors."""
    rec=json.loads(PROJECTION.read_text())
    dirs=rec.pop("supports")
    assert (rec['J'],rec['N'],rec['den'],rec['alpha'],rec['tail_cut'])==(14,12,2**40,'3/10',6)
    assert len(rec['trivial'])==len(rec['standard'])==56
    assert all(type(v) is int for v in rec['trivial']+rec['standard'])
    expected={(0,30),(180,30)}|{(u,v) for u in range(18,180,18) for v in (30,45,60,75,90)}
    assert {(d['theta'],d['phi']) for d in dirs}==expected and len(dirs)==len(expected)
    assert all(type(d['lambda_num']) is int and d['lambda_num']>=0 and len(d['xi'])==3
               and all(type(v) is int for v in d['xi']) for d in dirs)
    rates=[r for r,l in ANCHORS]
    tasks=[(r,{**rec,**d}) for r in rates for d in dirs]
    price={}
    with Pool(workers) as pool:
        for i,(r,a,b,c,d) in enumerate(pool.imap_unordered(anchor_price,tasks),1):
            price[(r,a,b)]=c,d
            if i%len(dirs)==0:
                print("anchor price replays",i,flush=True)
    assert len(price)==len(tasks)
    if output is not None:
        output.write_text(json.dumps({r:[
            dict(theta=u,phi=v,upper=list(price[(r,u,v)])) for u,v in sorted(expected)
        ] for r in rates},indent=2)+"\n")
    return rec,dirs,price


def check_projection(workers,output=None):
    rec,dirs,price=replay_anchor_prices(workers,output)
    rates=[r for r,l in ANCHORS]
    M,Cp,_=evaluate(rates[0],rates[-1],K=48,segments=16)
    a0=arb(3)/10
    angle=arb.pi()/180
    # Meridional error <=9°, azimuth error <=7.5°, including both poles.
    cover=(9*angle).cos()+(arb(15)/2*angle).cos()-1
    std2=sum((arb(v)/rec['den'])**2 for v in rec['standard'])
    tri2=sum((arb(v)/rec['den'])**2 for v in rec['trivial'])

    out=[]
    for lo,hi in zip(rates,rates[1:]):
        cap=arb(0)
        for d in dirs:
            t,p=d['theta'],d['phi']
            lam=arb(d['lambda_num'])/rec['den']
            vl,el=price[lo,t,p]
            vr,er=price[hi,t,p]
            Il=arb(vl)*arb(2)**el
            Ir=arb(vr)*arb(2)**er
            cos=(t*angle).cos()
            sin=(t*angle).sin()
            norm=(cos*cos*tri2+sin*sin*std2).sqrt()
            curve=(norm*M/a0+lam*Cp/a0**2).upper()
            error=curve*(rat(hi)-rat(lo))**2/2
            val=max_parabola(Il,Ir,error)
            bound=max((lam*arb(a)/30+val*30/a).upper() for a in (27,33))/cover
            cap=max(cap,bound.upper())
        assert cap<rat("489/500")
        out.append(cap)
        print("rate band",lo,hi,"projected norm <",cap,flush=True)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--price-output",type=Path)
    parser.add_argument("--curvature-only",action="store_true",
                        help="Check the conditional scalar margin without redoing the anchor prices.")
    args=parser.parse_args()
    M,Cp,Cn=evaluate(ANCHORS[0][0],ANCHORS[-1][0],segments=16)
    a0=arb(3)/10
    L=(2*M/a0+Cp/a0**2).upper()
    assert M < rat("2071/10") and Cp < rat("1443/25")
    assert L < 2022
    print("moment second derivative norm <",M)
    print("cost second derivative positive and negative charges <",Cp,Cn)
    print("normalized negative support curvature <",L)

    if args.curvature_only:
        caps=[rat("489/500")]*3
    else:
        caps=check_projection(args.workers,args.price_output)
    upper=max(chord_upper(lo,hi,ll,lh,cap,2022)
              for ((lo,ll),(hi,lh)),cap in zip(zip(ANCHORS,ANCHORS[1:]),caps,strict=True))
    assert upper < rat("99/100")
    print("using verified exact-rate matrix levels, support on chord below",upper,flush=True)
