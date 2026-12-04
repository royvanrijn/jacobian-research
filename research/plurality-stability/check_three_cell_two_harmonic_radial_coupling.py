"""Directed conditional compression using radial and second angular modes."""
from fractions import Fraction as Q
import json
from bisect import bisect_right
from math import comb,factorial
from pathlib import Path
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows
from check_three_cell_radial_angular_prices import enclose,moments,positive_pivots

RECEIPT=Path(__file__).with_name("three_cell_two_harmonic_radial_coupling.json")
REF=Q(19,20)
DEGREE=96


def floor(z,scale):
    return Q(int((z*scale).lower().floor().unique_fmpz()),scale)


def min_ratio(M,mesh=1024):
    pi=arb.pi()
    y=[]
    for j in range(mesh):
        a,b=M*Q(j,mesh), M*Q(j+1,mesh)
        end=enclose(b)
        s1=floor((2*(pi*end/2).sin()/(pi*end))**2,10**10)
        s2=floor(((pi*end).sin()/(pi*end))**2,10**10)
        X=Q(0) if 2*M-a>=1 else floor((pi*enclose(M-a/2)).cos()**2,10**10)
        v=max(X,min(Q(1),Q(1,2)-s1/(8*s2)))
        assert s1>0 and s2>0 and X>=0
        y.append((s1*v+s2*(2*v-1)**2,j))
    return min(y)


def weight_rows(lower,B):
    scale=lower**2/(1-lower**2)
    rows=[]
    for a,b,v,origin in sharp_rows(lower,True):
        if origin:
            rows.append((a,b,v,origin))
            continue
        x=enclose(scale*a)
        row2=2*(1-(1-(-x).exp())/x)
        assert row2>0
        row=(v+B*row2).lower()
        rows.append((a,b,row,False))
    return rows


def head(j,rate,B):
    r=enclose(rate)
    # A^{T}A here retains only the positive m=2 pairing, using the
    # radial mean-zero constraint to remove the L_0 coefficient.
    A=arb_mat([[r**(n-q) if q<n else arb(-n) if q==n else arb(0)
                for q in range(1,j+1)] for n in range(1,j+1)])
    weights=arb_mat([[2*B/(n*(n+1)) if n==k else arb(0) for k in range(1,j+1)]
                     for n in range(1,j+1)])
    return arb_mat([[int(i==k) for k in range(j)] for i in range(j)])+A.transpose()*weights*A


def cap_row(lo,hi,S,T,B,cut=128):
    d0=1-lo**2
    k0=lo**2/d0
    k1=hi**2/(1-hi**2)
    d1=1-hi**2
    tail_mu=[max(arb(0),
                 ((enclose(T/d0)).gamma_lower(arb(1+j),1)
                 -(enclose(S/d1)).gamma_lower(arb(1+j),1)).lower())
             for j in range(1,cut//2+1)]
    weights=[enclose(Q(comb(2*j,j-1),2**(2*j-1)))*m
             for j,m in enumerate(tail_mu,1)]
    def polars(x):
        vv=[(-x).exp()*2*x]
        for j in range(1,cut//2):
            vv.append(vv[-1]*2*x/(2*j+1))
        return vv
    # Extra refinement on the active interval is useful because the pair
    # row no longer inherits monotonicity of the full angular row.
    fine=[Q(j,20)/k0 for j in range(1,int(20*T*k0)+1)]
    rules=[]
    for a,b,v,origin in sharp_rows(lo,True):
        cs=[a,*[s for s in fine if s<T and a<s and (b is None or s<b)]]
        cs.extend(t for t in (S,T) if a<t and (b is None or t<b))
        cs.sort()
        cs.append(b)
        for l,h in zip(cs,cs[1:]):
            inside=S<=l<T
            if origin or not inside:
                rules.append((l,h,v,origin,inside))
                continue
            assert h is not None and h<=T
            x0,x1=polars(enclose(k0*l)),polars(enclose(k1*h))
            low=sum(w*min(i.lower(),j.lower()) for w,i,j in zip(weights,x0,x1,strict=True))
            assert low>0
            rules.append((l,h,(v+B*low).lower(),False,True))
    return rules


def gram(lo,hi,S,T,B,N):
    A=[arb(0) for _ in range(2*N+1)]
    C=[arb(0) for _ in range(2*N+1)]
    tail_ratio=arb(0)
    for l,h,v,origin,on in cap_row(lo,hi,S,T,B):
        a,b=enclose(l).sqrt(),None if h is None else enclose(h).sqrt()
        mm=moments(arb(1),a,b,4*N+1)
        shift=int(not origin)
        for j in range(2*N+1):
            t=mm[2*j+shift]/v
            A[j]+=t
            if on:
                C[j]+=t
        d=b if not origin and h is not None and h<1 else arb(1)
        tail_ratio=max(tail_ratio,(d/v).upper())
    r=enclose(hi)
    X=arb_mat([[r**j*arb((-1)**k*comb(j,k))/factorial(k) if k<=j else arb(0)
                for k in range(N+1)] for j in range(1,N+1)])
    V=arb_mat([[r**j*(2*B/(j*(j+1))).sqrt()*arb((-1)**(k-1)*comb(j+1,j-k))/factorial(k-1)
                if 1<=k<=j else arb(0) for k in range(N+1)] for j in range(1,N+1)])
    def tab(z):
        return arb_mat([[z[i+j] for j in range(N+1)] for i in range(N+1)])
    def avg(z):
        return arb_mat([[w] for w in z[:N+1]])
    AZ,CZ=map(tab,(A,C))
    x=X*avg(A)
    v=V*avg(C)
    G0=X*AZ*X.transpose()-x*x.transpose()/A[0]
    G1=X*CZ*V.transpose()-x*v.transpose()/A[0]
    G2=V*CZ*V.transpose()-v*v.transpose()/A[0]
    H=arb_mat([[G0[i,j] if i<N and j<N else G1[i,j-N] if i<N else G1[j,i-N] if j<N else G2[i-N,j-N]
                for j in range(2*N)] for i in range(2*N)])
    tail=tail_ratio*r**(2*N+2)*(1+1/(1-r*r))*(1+2*B)
    return H,tail


def matrix_probe(values,rate,ref,masked):
    degree=2*DEGREE if masked else DEGREE
    assert len(values)==degree and all(type(z) is int for z in values)
    return arb_mat([[enclose(Q(z,2**24)*((ref/rate)**i if not masked else Q(1)))]
                    for i,z in enumerate(values,1)])


def verify_entry(data,direction,cap_cache):
    lo,hi,M,B=map(Q,(data["lower"],data["upper"],data["width"],data["factor"]))
    assert 0<lo<=hi<=REF and Q(1,2)<M<1 and B>0
    if M not in cap_cache:
        cap_cache[M]=min_ratio(M,mesh=800)[0]
    assert cap_cache[M]>B
    k,tail_cap,tau,c=map(Q,(data["finite"],data["tail"],data["tau"],data["c"]))
    assert 0<k and 0<tail_cap and k+tail_cap==c<1 and tau>0
    if "inner" in data:
        S,T=map(Q,(data["inner"],data["outer"]))
        assert 0<=S<T
        G,tail=gram(lo,hi,S,T,enclose(B),DEGREE)
        diagonal=arb_mat([[int(i==j) for j in range(2*DEGREE)] for i in range(2*DEGREE)])
        v=matrix_probe(data["direction"],hi,hi,True)
        scope=(str(S),str(T))
    else:
        G,tail=sharp_gram(weight_rows(lo,enclose(B)),hi,DEGREE)
        tail=tail*(1+2*enclose(B))
        diagonal=head(DEGREE,hi,enclose(B))
        v=matrix_probe(data.get("direction",direction),hi,REF,False)
        scope="all radii"
    P=diagonal-enclose(tau)*v*v.transpose()
    p=positive_pivots(P)
    q=positive_pivots(enclose(k)*P.inv()-G)
    assert tail<enclose(tail_cap)
    print("conditional one probe",lo,hi,"width cap",M,"on",scope,"c",float(c),
          "precision pivot",float(p),"Gram pivot",float(q),flush=True)


def verify_soft_cap_obstruction():
    ctx.prec=300
    r=Q(19,20)
    t=Q(3)
    I=(Q(1,5),Q(4))
    B=Q(67,500)
    d=1-r*r
    x=enclose(r*r*t/d)
    a=[(-x).exp()*v for v in ((arb.pi()*x).sqrt(),2*x)]
    N=220
    for j in range(1,N+1):
        a.append(a[j-1]*2*x/(j+1))
    ratio=2*x/(N+2)
    assert ratio<1
    tail=(a[-2]+a[-1])/(1-ratio)
    rows=[]
    for n in range(1,N+1):
        rows.append(sum(Q(comb(n,(n-m)//2),2**(n-1)*m*m)*
                        (8*(m%2!=0)-Q(27,4)*(m%3!=0))
                        for m in range(1+(n%2==0),n+1,2)))
    # Uniform absolute coefficient bound before pi^{-2}.
    max_tail=Q(59,4)
    gap=(sum(v*enclose(q) for v,q in zip(a,rows))+enclose(max_tail)*tail)/arb.pi()**2
    R=arb(0)
    for n in range(2,N+1,2):
        alpha=arb(1+n//2)
        mass=(enclose(I[1]/d)).gamma_lower(alpha,1)-(enclose(I[0]/d)).gamma_lower(alpha,1)
        assert mass>=0
        R+=a[n-1]*enclose(Q(comb(n,(n-2)//2),2**(n-1)))*mass
    assert gap<enclose(B)*R
    print("pure local slack <=",float(gap.upper()),"soft cap charge >=",float((enclose(B)*R).lower()),flush=True)


CUT=Q(21,50)
LARGE=Q(2,3)
B=Q(213,1000)

PAIR_QUARTIC = Q(3,2)


def pair_deficit(p, q, gradient=False, dominants=(2,0), quartic=Q(0)):
    pi=arb.pi()
    center=arb(1)/3
    coefficient=enclose(quartic)
    ep=sum((a-center)**2 for a in p)
    eq=sum((a-center)**2 for a in q)
    value=coefficient*ep*eq
    dp=[]
    dq=[]
    for a,b in zip(p,q,strict=True):
        F=[((m*a).sin_pi()-(m*b).sin_pi())/(m*pi) for m in (1,2)]
        value+=sum(v*v for v in F)-enclose(B)*(a-b)**2
        if gradient:
            dp.append(2*(sum(vec*(m*a).cos_pi() for m,vec in enumerate(F,1))
                         -enclose(B)*(a-b)+coefficient*(a-center)*eq))
            dq.append(2*(-sum(vec*(m*b).cos_pi() for m,vec in enumerate(F,1))
                         +enclose(B)*(a-b)+coefficient*(b-center)*ep))
    if not gradient:
        return value, []
    return value, [row[i]-row[k] for row,k in zip((dp,dq),dominants,strict=True)
                   for i in range(3) if i!=k]

def pair_args(t):
    x,y,a,b=t
    return (x,y,1-x-y),(1-a-b,a,b)

def box_cut(lo,hi):
    if lo[0]+lo[1]>1- (1-2*CUT) or hi[0]+hi[1]<1-CUT:
        return True
    if lo[2]+lo[3]>1-LARGE or hi[2]<lo[3]:
        return True
    return False

def verify_one_sided_pair():
    assert min_ratio(LARGE,800)[0]>B
    lo=(1-2*CUT,1-2*CUT,Q(0),Q(0))
    hi=(CUT,CUT,1-LARGE,(1-LARGE)/2)
    stack=[(lo,hi)]
    checked=0
    before=0
    margin=arb(2)
    while stack:
        lo,hi=stack.pop()
        if box_cut(lo,hi):
            continue
        x=tuple(enclose(a).union(enclose(b)) for a,b in zip(lo,hi,strict=True))
        val, grad=pair_deficit(*pair_args(x),gradient=True)
        if val>0:
            checked+=1
            margin=min(margin,val.lower())
            continue
        mid=tuple((a+b)/2 for a,b in zip(lo,hi,strict=True))
        mid_arb=tuple(map(enclose,mid))
        mid_val,_=pair_deficit(*pair_args(mid_arb))
        budget=[abs(g)*enclose(b-a)/2 for a,b,g in zip(lo,hi,grad,strict=True)]
        lower=mid_val-sum(budget)
        if lower>0:
            checked+=1
            margin=min(margin,lower.lower())
            continue
        # The split is only a choice of cover. Correctness is checked
        # entirely by the directed direct and mean-value bounds.
        k=max(range(len(lo)),key=lambda i:float(budget[i].upper()))
        if hi[k]-lo[k]<Q(1,2**15):
            raise RuntimeError(("unresolved pair box",lo,hi,val,lower))
        next_hi=hi[:k]+(mid[k],)+hi[k+1:]
        next_lo=lo[:k]+(mid[k],)+lo[k+1:]
        stack += [(lo,next_hi),(next_lo,hi)]
        before+=1
        if before%10000==0:
            print("pair split",before,"good",checked,"stack",len(stack),flush=True)
    print("verified one-side",CUT,LARGE,B,"split boxes",before,"positive boxes",checked,"least margin",margin,flush=True)


def verify_pair_quartic():
    # The preceding pair check and the two-thirds cap handle pairs with
    # either maximum at most CUT or both maxima at most LARGE.
    # Otherwise p has the larger maximum, at label zero. Let q have
    # its maximum at label zero or at label one by permuting labels.
    for q_dominant in (0,1):
        stack=[((Q(0),)*4,(1-LARGE,1-LARGE,1-CUT,1-CUT))]
        checked=splits=0
        margin=arb(2)

        def evaluate(z, gradient=False):
            x,y,a,b=z
            p=(1-x-y,x,y)
            q=(a,1-a-b,b) if q_dominant else (1-a-b,a,b)
            return pair_deficit(p,q,gradient,(0,q_dominant),PAIR_QUARTIC)

        while stack:
            lo,hi=stack.pop()
            if lo[0]+lo[1]>1-LARGE or lo[2]+lo[3]>1-CUT:
                continue
            if hi[2]+hi[3]<lo[0]+lo[1]:
                continue
            if 1-lo[2]-lo[3]<max(lo[2],lo[3]):
                continue
            if q_dominant==0 and hi[0]<lo[1]:
                continue
            box=tuple(enclose(a).union(enclose(b)) for a,b in zip(lo,hi,strict=True))
            value,gradient=evaluate(box,gradient=True)
            if value>0:
                checked+=1
                margin=min(margin,value.lower())
                continue
            mid=tuple((a+b)/2 for a,b in zip(lo,hi,strict=True))
            mid_value,_=evaluate(tuple(map(enclose,mid)))
            budget=[abs(g)*enclose(b-a)/2 for a,b,g in zip(lo,hi,gradient,strict=True)]
            lower=mid_value-sum(budget)
            if lower>0:
                checked+=1
                margin=min(margin,lower.lower())
                continue
            k=max(range(len(lo)),key=lambda i:float(budget[i].upper()))
            assert hi[k]-lo[k]>=Q(1,2**15),(q_dominant,lo,hi,value,lower)
            next_hi=hi[:k]+(mid[k],)+hi[k+1:]
            next_lo=lo[:k]+(mid[k],)+lo[k+1:]
            stack.extend(((lo,next_hi),(next_lo,hi)))
            splits+=1
        print("quartic correction",PAIR_QUARTIC,"second dominant",q_dominant,
              "split boxes",splits,"positive boxes",checked,
              "least margin",float(margin.lower()),flush=True)


def verify_bounded_window_kernel():
    """Check the exceptional-pair interaction in the central band."""
    lo, hi, start, end = Q(949,1000), Q(19,20), Q(1,5), Q(4)
    low_rate, high_rate = map(enclose, (lo, hi))
    high_d = 1 - low_rate**2
    low_d = 1 - high_rate**2
    assert 2*low_rate/high_d > 1/enclose(2*start)
    assert 3*low_rate**2>1
    prefactor = arb.pi().sqrt()/(2*(low_d*high_rate).sqrt())
    slope = high_rate/(1+high_rate)

    def shape(radius_sum):
        s = enclose(radius_sum)
        return (slope*s).exp()/(s/2).sqrt()

    assert prefactor*max(shape(2*start).upper(),shape(2*end).upper()) < arb(74)
    rows = sharp_rows(lo, True)
    edges = [row[0] for row in rows]
    assert all(x[2] < y[2] for x,y in zip(rows[1:],rows[2:]))

    def weight(t):
        j = bisect_right(edges,t)-1
        assert j > 0
        return rows[j][2]

    breaks = sorted({2*start,2*end} |
                    {2*t for t in edges if start < t < end} |
                    {end+t for t in edges if start < t < end})
    kernel = arb(0)
    for lower,upper in zip(breaks,breaks[1:]):
        denominator = weight(max(start,lower-end))*weight(lower/2)
        value = prefactor*max(shape(lower).upper(),shape(upper).upper())/denominator
        kernel = max(kernel,value.upper())
    displacement_floor = Q(3,2)*(CUT-Q(1,3))**2
    charge = enclose(B)*kernel/enclose(displacement_floor)
    assert charge < arb(1661)
    quartic_charge = enclose(PAIR_QUARTIC)*kernel/2
    assert quartic_charge < arb(66)
    print("band weighted window kernel upper",float(kernel.upper()),
          "quadratic cap-charge constant",float(charge.upper()),
          "quartic pair-charge constant",float(quartic_charge.upper()),flush=True)


def main():
    ctx.prec=768
    data=json.loads(RECEIPT.read_text())
    assert Q(data["reference"])==REF and data["degree"]==DEGREE
    direction=data["fixed_direction"]
    assert len(direction)==DEGREE and all(type(z) is int for z in direction)
    full=data["full"]
    assert Q(full[0]["lower"])==Q(".915") and Q(full[-1]["upper"])==REF
    assert all(Q(a["upper"])==Q(b["lower"]) for a,b in zip(full,full[1:]))
    assert all(Q(p["width"])==Q(3,4) and "direction" not in p for p in full)
    caps={}
    for entry in full+[data["point"]]+data["windows"]:
        verify_entry(entry,direction,caps)
    verify_soft_cap_obstruction()
    verify_one_sided_pair()
    verify_pair_quartic()
    verify_bounded_window_kernel()


if __name__=="__main__":
    main()
