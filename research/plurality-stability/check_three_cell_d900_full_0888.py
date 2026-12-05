"""Replay the remaining common-root D900 exterior on [.884,.888]."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import ceil, factorial, floor
import json
import lzma
from pathlib import Path

from flint import arb, ctx

from check_three_cell_d900_inner_0888 import FAR, LEFT, verify_adverse_width_bounds, logarithmic_curvature, joint_logarithmic_curvature
from check_three_cell_d900_partial_0888_bridge import INPUT as BASELINE, RATE, REF, evaluate
from check_three_cell_radial_angular_price_band import energy, subdivide, SCALE
from check_three_cell_radial_angular_price_cell import gamma_strip, q
from check_three_cell_radial_angular_d875_seventh_outer import read, RECEIPT, label
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_probe_transition import probe_vector, verify_annular_gram
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import verify_quadratic_cap, verify_curvature
from check_three_cell_sharp_angular_diagonal import sharp_rows, WITNESSES

INPUT = Path(__file__).with_name("three_cell_d900_full_0888.json.xz")
CAPS = Q(769,2500), Q(2123,10000)
R2 = FAR**2
RECORDS = []
CONSTANTS = []
ctx.prec=220
edges=tuple(map(Q,read(RECEIPT)["edges"]))
cuts=tuple(-enclose(s).log() for s in edges[:-1])
E=[z for z in json.loads(WITNESSES.read_text())["point_rank_one"] if Q(z["rate"])==REF][0]
directions=[Q(j,SCALE)*REF**n for n,j in enumerate(E["direction"],1)]
N=len(directions)
PI=arb.pi()
PRICE_RATE=RATE
nmax=132
mu={}
bb={}
sharp=[]


def configure_price_rate(rate, maximum_degree):
    """Regenerate the radial and angular price-mixture data at rate."""
    global PRICE_RATE, nmax, sharp, mu, bb
    assert 0<rate<1 and maximum_degree>0
    PRICE_RATE=rate
    nmax=maximum_degree
    rr=enclose(rate)
    d=1-rr*rr
    sharp=sharp_rows(rate,True)
    mu={}
    bb={}
    for n in range(1,nmax+1):
        alpha=1+arb(n)/2
        mu[n]=[gamma_strip(alpha,a,b,d,d) for a,b in zip(cuts,(*cuts[1:],None))]
        bb[n]=d*(2*rr)**n*alpha.gamma()**2/factorial(n)


configure_price_rate(RATE, nmax)
primitives=[]
for edge,u in zip(edges[:-1],cuts,strict=True):
    a=laguerre_values(u,N)
    primitives.append([enclose(edge)*(a[j-1]-a[j]) for j in range(1,N+1)])
primitives.append([arb(0)]*N)
laguerre_masses=[[b-a for a,b in zip(lo,hi,strict=True)]
                 for lo,hi in zip(primitives[:-1],primitives[1:],strict=True)]

def radial_discount(record,j,k):
    if "radial_test" not in record:
        return arb(0)
    # g-Pg has nonzero columns g_j-g_k and its negative.
    delta=[Q(row[j])-Q(row[k]) for row in record["radial_test"]]
    if not any(delta):
        return arb(0)
    assert delta[-1]==0
    schedule=[tuple(map(Q,r)) for r in record["schedule"]]
    tail=Q(record["tail"]);tau=Q(record["tau"])
    moments=[sum(enclose(a)*b for a,b in zip(delta,col,strict=True))
             for col in zip(*laguerre_masses,strict=True)]
    q_head=sum(enclose(PRICE_RATE**(2*n))*m*m for n,m in enumerate(moments,1))
    probe=sum(enclose(v)*m for v,m in zip(directions,moments,strict=True))
    penalty=arb(0)
    for i,di in enumerate(delta[:-1]):
        if not di:
            continue
        physical=(cuts[i].upper(),cuts[i+1].lower())
        for lo,hi,row,near in sharp:
            ta=max(physical[0],enclose(lo).upper())
            tb=min(physical[1],enclose(hi).lower()) if hi is not None else physical[1]
            if not ta<tb:
                continue
            for k,(a,c) in enumerate(schedule):
                u=max(ta,enclose(a).upper())
                v=min(tb,enclose(schedule[k+1][0]).lower()) if k+1<len(schedule) else tb
                if not u<v:
                    continue
                m=u.gamma_upper(arb(3)/2)-v.gamma_upper(arb(3)/2) if near else (-u).exp()-(-v).exp()
                penalty+=(m*row*enclose((c-tail)*di*di)).lower()
    return 2*(penalty-q_head+enclose(tau)*probe*probe).lower()

def angle_discount(record,j,k):
    gram=arb(0)
    polar=record["resolution"][2]
    assert polar<=nmax
    for m,table in enumerate(record["price"]["probes"],1):
        diff=[arb(row[j]-row[k])/SCALE for row in table]
        for n in range(m,polar+1,2):
            mean=sum(x*a for x,a in zip(diff,mu[n],strict=True))
            var=sum(x*x*a for x,a in zip(diff,mu[n],strict=True))-mean*mean
            gram+=bb[n]*q(n,m)/(m*PI)**2*var
    return 2*gram.lower()

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def sq(a):
    return dot(a,a)

def dist(point,size):
    if size==0:
        return sq(point)
    proj=tuple(a-sum(point)/3 for a in point)
    if min(x/size for x in proj)>=-Q(1,3):
        return sq(point)-sq(proj)
    vertices=[tuple(size*(Q(j==k)-Q(1,3)) for j in range(3)) for k in range(3)]
    result=[]
    for a,b in combinations(vertices,2):
        v=tuple(y-x for x,y in zip(a,b,strict=True))
        w=tuple(y-x for x,y in zip(a,point,strict=True))
        t=min(max(dot(w,v)/sq(v),Q(0)),Q(1))
        result.append(sq(tuple(wi-t*vi for wi,vi in zip(w,v,strict=True))))
    return min(result)

@cache
def read_record(index):
    raw=RECORDS[index]
    eta=tuple(Q(j,SCALE) for j in raw["price"]["eta"])
    order=tuple(sorted(range(3),key=lambda j:eta[j]))
    return raw,order,tuple(eta[j] for j in order)


def oriented_record(index, swap):
    raw, order, eta = read_record(index)
    if swap is None:
        return raw, order, eta
    assert swap in ((0, 1), (1, 2))
    j, k = swap
    permutation = list(range(3))
    permutation[j], permutation[k] = k, j
    return raw, tuple(order[i] for i in permutation), tuple(eta[i] for i in permutation)


def gvals(raw,order):
    if "radial_test" not in raw:
        return [(Q(0),)*3]*(len(edges)-1)
    return [tuple(Q(row[j]) for j in order) for row in raw["radial_test"]]

@cache
def common_moments(A,B,tau,swap_a=None,swap_b=None):
    ra,oa,_=oriented_record(A,swap_a)
    rb,ob,_=oriented_record(B,swap_b)
    ga,gb=gvals(ra,oa),gvals(rb,ob)
    inf=arb(0)
    na,nb=ra["resolution"][2],rb["resolution"][2]
    psia,psib=ra["price"]["probes"],rb["price"]["probes"]
    empty=[[0]*3]*(len(edges)-1)
    for m in range(1,max(len(psia),len(psib))+1):
        for n in range(m,max(na,nb)+1,2):
            a=psia[m-1] if n<=na and m<=len(psia) else empty
            b=psib[m-1] if n<=nb and m<=len(psib) else empty
            var=arb(0)
            for i,j in zip(oa,ob,strict=True):
                delta=[arb(u[i]-v[j])/SCALE for u,v in zip(a,b,strict=True)]
                mean=sum(x*y for x,y in zip(delta,mu[n],strict=True))
                var+=sum(x*x*y for x,y in zip(delta,mu[n],strict=True))-mean*mean
            inf+=bb[n]*q(n,m)/(m*PI)**2*var
    diff_g=[[x-y for x,y in zip(a,b,strict=True)] for a,b in zip(ga,gb,strict=True)]
    q_head=arb(0)
    for delta in zip(*diff_g,strict=True):
        moments=[sum(enclose(a)*b for a,b in zip(delta,col,strict=True))
                 for col in zip(*laguerre_masses,strict=True)]
        beta=sum(enclose(a)*b for a,b in zip(directions,moments,strict=True))
        q_head+=sum(enclose(PRICE_RATE**(2*n))*m*m for n,m in enumerate(moments,1))-enclose(tau)*beta*beta
    return (inf-q_head).lower()

def schedule(raw):
    tail=Q(raw["tail"])
    return [(Q(p),1/(Q(c)-tail)) for p,c in raw["schedule"]]

def choose(row,t):
    return next(v for u,v in reversed(row) if u<=t)

def template_probe(g):
    return [sum(enclose(q)*sum(enclose(v)*f for v,f in zip(col,row,strict=True))
                for q,row in zip(directions,zip(*laguerre_masses,strict=True),strict=True))
            for col in zip(*g,strict=True)]


def pair(A,B,lam,swap_a=None,swap_b=None):
    ra,oa,ua=oriented_record(A,swap_a)
    rb,ob,ub=oriented_record(B,swap_b)
    tau_a,tau_b=Q(ra["tau"]),Q(rb["tau"])
    tau=lam*tau_a+(1-lam)*tau_b
    gamma=lam*(1-lam)
    p,q=schedule(ra),schedule(rb)
    ts=sorted({t for t,_ in p+q})
    tau_tail=lam*Q(ra["tail"])+(1-lam)*Q(rb["tail"])
    nodes=[(t,choose(p,t),choose(q,t)) for t in ts]
    mixed=[(t,1/(lam*vp+(1-lam)*vq)+tau_tail) for t,vp,vq in nodes]
    verify_annular_gram(PRICE_RATE,N,probe_vector(E["direction"],N,PRICE_RATE,REF),
                        tau,mixed,tau_tail,True)
    ga,gb=gvals(ra,oa),gvals(rb,ob)
    r=arb(0)
    for i,(a,b) in enumerate(zip(ga[:-1],gb[:-1],strict=True)):
        aa,bb=cuts[i].upper(),cuts[i+1].lower()
        for lo,hi,c,near in sharp:
            ta=max(aa,enclose(lo).upper())
            tb=min(bb,enclose(hi).lower()) if hi is not None else bb
            if ta>=tb: continue
            for k,(t,vp,vq) in enumerate(nodes):
                l=max(ta,enclose(t).upper())
                u=min(tb,enclose(nodes[k+1][0]).lower()) if k+1<len(nodes) else tb
                if l>=u: continue
                mass=l.gamma_upper(arb(3)/2)-u.gamma_upper(arb(3)/2) if near else (-l).exp()-(-u).exp()
                m=(lam*vp+(1-lam)*vq)*vp*vq
                h=tuple(vq*x-vp*y for x,y in zip(a,b,strict=True))
                r+=(mass*c*enclose(dist(h,vq-vp)/m)).lower()
    discount=common_moments(A,B,tau,swap_a,swap_b)+r
    eta=tuple(lam*x+(1-lam)*y for x,y in zip(ua,ub,strict=True))
    rounding=Q(0)
    if tau_a!=tau_b:
        # Recenter the differing probe charges at the two test moments.
        ba,bb=template_probe(ga),template_probe(gb)
        shift=enclose(tau_a-tau_b)
        discount+=shift*(sum(x*x for x in ba)-sum(x*x for x in bb))
        eta_exact=[enclose(z)+2*enclose(gamma)*shift*(a-b)
                   for z,a,b in zip(eta,ba,bb,strict=True)]
        den=2**50
        eta=tuple(Q(int((z.mid()*den).floor().unique_fmpz()),den) for z in eta_exact)
        # Each coordinate of the physical D900 moment has absolute value < .31.
        error=enclose(Q(".31"))*sum(abs(enclose(x)-v).upper()
                                    for x,v in zip(eta,eta_exact,strict=True))
        mantissa,exponent=error.upper().man_exp()
        rounding=Q(int(mantissa))*Q(2)**int(exponent)
    delta=Q(int((discount.lower()*10**13).floor().unique_fmpz()),10**13)
    upper=lam*CONSTANTS[A]+(1-lam)*CONSTANTS[B]-gamma*delta+rounding
    return upper,tau,tuple(sorted(eta))


BANK=[]
left,right=LEFT,RATE
ld=(enclose(right)/enclose(left)).log()

thresholds={}
budgets={}
grids=tuple(Q(j,2000) for j in range(51,78))+tuple(map(Q,(".045",".055",".075",".1")))
for r in grids:
    budget=logarithmic_curvature(left,right,r)*ld**2/2
    joint=joint_logarithmic_curvature(left,right,r)*ld**2/2
    budgets[r]=joint
    for lm in map(Q,("0",".0000018",".0000079",".0000084",".0000175")):
        short=max(arb(0),(budget.sqrt()-enclose(lm/left**5).sqrt()).upper())
        margin=(short*short*enclose(right**5)).upper()
        short2=max(arb(0),(joint.sqrt()-enclose(lm/left**4).sqrt()).upper())
        margin2=(short2*short2*enclose(right**4)).upper()
        best=min(margin,margin2)
        thresholds[r,lm]=Q(int((best*10**10).ceil().unique_fmpz())+1,10**10)
radius=FAR
R2=radius**2
bounds={}


def left_gate(T):
    # T is a dyadic descendant away from the zero radius.
    vals=list(map(energy,T))
    for a,b in zip(T,T[1:]+T[:1],strict=True):
        z=energy(tuple(y-x for x,y in zip(a,b,strict=True)))
        if z:
            m=energy(b)-energy(a)-z
            t=-m/(2*z)
            if 0<t<1:
                vals.append(energy(a)+t*m+t*t*z)
    floor=max(min(vals),R2)*Q(".787")**2
    ceil=max(map(energy,T))*Q("1.16165")**2
    if floor>Q(".035")**2 and ceil<Q(".08")**2:
        margin,gate=Q(".0000084"),Q(".00000447")
    elif floor>Q(".022")**2:
        margin,gate=Q(".0000018"),Q(".000016")
    else:
        margin,gate=Q(0),Q(".000025")

    low=max(min(vals),R2)
    high=max(map(energy,T))
    absolute=margin
    for A,B,H in ((Q(".025"),Q(".0285"),Q(".02695")),
                  (Q(".0283"),Q(".0312"),Q(".00974"))):
        if A*A<=low and high<=B*B:
            absolute=max(absolute,H*low)
    for r in grids:
        if high<=r*r:
            delta=max(arb(0),(budgets[r].sqrt()-enclose(absolute/left**4).sqrt()).upper())
            pre=(delta**2*enclose(right**4)).upper()
            gate=min(gate,thresholds[r,margin],Q(int((pre*10**10).ceil().unique_fmpz())+1,10**10))
            break

    return gate

@cache
def at(vertex):
    x=label(vertex)
    e=energy(vertex)
    return tuple(c+t*e+sum(a*b for a,b in zip(w,x,strict=True)) for c,t,w,*_ in BANK)


@cache
def at_circle(v):
    xs,ys=(v[0],v[2]),(v[1],v[3])
    # Rational outward rectangle around the exact circle intersection.
    return tuple(c+t*R2+max(sum(a*b for a,b in zip(w,label((u,v)),strict=True))
                           for u in xs for v in ys)
                 for c,t,w,*_ in BANK)

def circle_roots(a,b):
    if a==b:
        return []
    x,y=(v-u for u,v in zip(a,b,strict=True))
    d=energy((x,y))
    c=energy(a)-R2
    m=energy(b)-energy(a)-d
    D=m*m-4*d*c
    if D<0:
        return []
    roots=[]
    for sign in (-1,1):
        t=(-enclose(m)+sign*enclose(D).sqrt())/enclose(2*d)
        if t<0 or t>1:
            continue
        u=enclose(a[0])+t*enclose(x)
        v=enclose(a[1])+t*enclose(y)
        sq=10**14
        low=[Q(floor(float(w.lower())*sq)-2,sq) for w in (u,v)]
        high=[Q(ceil(float(w.upper())*sq)+2,sq) for w in (u,v)]
        assert all(enclose(l)<w.lower()<w.upper()<enclose(h) or (enclose(l)<w.lower() and w.upper()<enclose(h)) for l,w,h in zip(low,(u,v),high,strict=True))
        roots.append(tuple(low+high))
    return roots

def selected(T):
    if all(energy(v)>=R2 for v in T):
        yield from map(at,T)
        return
    yield from (at(v) for v in T if energy(v)>=R2)
    for a,b in zip(T,T[1:]+T[:1],strict=True):
        yield from map(at_circle,circle_roots(a,b))

def reconstruct(path):
    u,v=Q(769,2500),Q(2123,10000)
    zero=(Q(0),Q(0))
    T=(zero,(u,u/2),(u,v)) if path[0]=="0" else (zero,(u,v),(v/2,v))
    for k in path[1:]:
        T=subdivide(T)[int(k)]
    return T



def build_price(recipe):
    method,index,*args=recipe
    record,order,eta=read_record(index)
    tau=Q(record["tau"])
    C=CONSTANTS[index]
    if method=="raw":
        assert not args
        return C,tau,eta
    if method in ("mix","mix_tau","mix_tau_perm"):
        second,weight,*swaps=args
        lam=Q(weight)
        assert 0<lam<1
        if method=="mix":
            assert Q(RECORDS[second]["tau"])==tau and not swaps
        if method=="mix_tau_perm":
            assert len(swaps)==2
            return pair(index,second,lam,*(tuple(s) if s else None for s in swaps))
        assert not swaps
        return pair(index,second,lam)
    assert method=="swap"
    placement,weight=args
    lam=Q(weight)
    if placement=="none":
        assert lam==0
        return C,tau,eta
    j,k=placement
    assert (j,k) in [(0,1),(1,2)] and 0<lam<=Q(1,2)
    a,b=order[j],order[k]
    lower=max(arb(0),(radial_discount(record,a,b)+angle_discount(record,a,b)).lower())
    discount=Q(int((lower*10**13).floor().unique_fmpz()),10**13)
    eta=list(eta)
    eta[j],eta[k]=(1-lam)*eta[j]+lam*eta[k],(1-lam)*eta[k]+lam*eta[j]
    assert eta==sorted(eta)
    return C-lam*(1-lam)*discount,tau,tuple(eta)



def make_price_bank(rate, records, constants, recipes):
    """Replay the same exact price-mixture algebra for a new endpoint."""
    global RECORDS, CONSTANTS
    RECORDS=list(records)
    CONSTANTS=list(constants)
    assert len(RECORDS)==len(CONSTANTS)
    read_record.cache_clear()
    common_moments.cache_clear()
    configure_price_rate(rate, max(record["resolution"][2] for record in RECORDS))
    return [build_price(recipe) for recipe in recipes]


def verify_cover(data,baseline):
    assert Q(data["inner_radius"])==FAR and tuple(map(Q,data["scope"]))==(LEFT,RATE)
    assert Q(baseline["inner_radius"])<=FAR
    missing=set(baseline["uncovered"])
    inner=set(data["inner"])
    outer={tag:index for tag,index,_ in data["outer"]}
    assert len(missing)==len(baseline["uncovered"])==704
    assert len(inner)==len(data["inner"])==38
    assert len(outer)==len(data["outer"])==672
    assert set(outer.values())==set(range(len(BANK)))
    leaves=inner|outer.keys()
    ancestors={tag[:j] for tag in leaves for j in range(1,len(tag))}
    assert not inner&outer.keys() and not leaves&ancestors
    assert all(sum(tag.startswith(root) for root in missing)==1 for tag in leaves)
    counter=Counter()
    seen=set()
    smallest=Q(1)

    def visit(tag,T):
        nonlocal smallest
        if tag in ancestors:
            for j,child in enumerate(subdivide(T)):
                visit(tag+str(j),child)
            return
        assert tag not in seen and tag in leaves
        seen.add(tag)
        if tag in inner:
            assert max(map(energy,T))<=R2
            return
        index=outer[tag]
        value=max(values[index] for values in selected(T))
        gate=left_gate(T)
        assert value<-gate,(tag,value,gate)
        counter[data["recipes"][index][0]]+=1
        smallest=min(smallest,-value-gate)

    for tag in sorted(missing):
        visit(tag,reconstruct(tag))
    assert seen==leaves
    print("D900 complete overlay",LEFT,RATE,"outer",len(outer),"inner",len(inner),
          "uncovered",0,"minimum right reserve surplus",float(smallest),flush=True)
    for method,count in sorted(counter.items()):
        print(method,count,flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    with lzma.open(INPUT,"rt") as source:
        data=json.load(source)
    with lzma.open(BASELINE,"rt") as source:
        baseline=json.load(source)
    RECORDS.extend(data["raw"])
    assert len(RECORDS)==21 and len(data["recipes"])==42
    assert tuple(map(Q,E["caps"]))==CAPS and len(E["direction"])==48
    jobs=[(record,edges,tuple(E["direction"])) for record in RECORDS]
    if args.workers==1:
        replayed=list(map(evaluate,jobs))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            replayed=list(pool.map(evaluate,jobs))
    for index,(record,C) in enumerate(zip(RECORDS,replayed,strict=True)):
        upper=Q(record["intercept"])
        assert C<=upper,(index,C,upper)
        CONSTANTS.append(upper)
    print("Directed raw replays:",len(replayed),flush=True)
    ctx.prec=220
    verify_quadratic_cap()
    verify_curvature(LEFT,RATE,Q("1.11"))
    verify_adverse_width_bounds(tuple(E["direction"]))
    from check_three_cell_scaled_hermite_chord import verify_scaled_chord
    for lm,rm in (("0",".000025"),(".0000018",".000016"),(".0000084",".00000447")):
        verify_scaled_chord(LEFT,RATE,Q(lm),Q(rm),Q("1.11"))
    BANK.extend(build_price(r) for r in data["recipes"])
    verify_cover(data,baseline)


if __name__=="__main__":
    main()
