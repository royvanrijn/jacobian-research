"""Directed .95 width comparison with sparse core deviations and arbitrary tails."""

from fractions import Fraction as Q
from math import comb, factorial
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_aligned_pair import lower_rows, width_coef, energy, tail
from check_three_cell_radial_angular_prices import enclose, moments, positive_pivots


from check_three_cell_signed_taylor_width_basin import fixed_mixture as width_constants


def polar_coefficients(delta, order):
    pi=arb.pi()
    c,signed=width_constants(delta)
    A=[]; C=[]; P=[]
    for n,raw in enumerate(width_coef(order),1):
        ap_diag=enclose(raw)/pi**2
        reflected=sum(w*(-b)**n for w,b in signed)
        mixed_diag=(c**n-reflected)/2
        mixed_positive=(c**n+reflected)/2
        w=Q(comb(n,n//2),2**n) if n%2==0 else Q(0)
        ap_positive=enclose(w)+sum(
            enclose(Q(comb(n,(n-m)//2),2**(n-1)*m*m)*
                    (8*(m%2==1)-Q(27,4)*(m%3!=0)))
                for m in range(1+(n%2==0),n+1,2))/pi**2
        A.append(ap_diag)
        C.append(mixed_diag)
        P.append(mixed_positive-ap_positive)
    assert all(v>0 for v in A+C)
    return A,C,P


def row_point(low, hi, L, T, mesh, ap, mixed):
    rates=tuple(map(enclose,(low,hi)))
    losses=[1-r*r for r in rates]
    kappa=[r*r/d for r,d in zip(rates,losses)]
    xT=enclose(T).sqrt()
    assert xT==2
    edges=[L]+[Q(j*j,mesh*mesh) for j in range(2*mesh+1) if L<Q(j*j,mesh*mesh)<T]+[T]
    amplitudes=[]
    for n,(a,b) in enumerate(zip(ap,mixed,strict=True),1):
        shape=1+arb(n)/2
        lt,ut=enclose(L),enclose(T)
        def occupancy(inverse_d):
            return (lt*inverse_d).gamma_upper(shape,1)-(ut*inverse_d).gamma_upper(shape,1)
        inverse=[1/d for d in losses]
        values=[occupancy(y) for y in inverse]
        critical=shape*(ut/lt).log()/(ut-lt)
        min_good=min(v.lower() for v in values)
        if not (critical<inverse[0] or critical>inverse[1]):
            values.append(occupancy(critical))
        max_good=max(v.upper() for v in values)
        assert 0<min_good<=max_good<1
        factor=min((a+(b-a)*g).lower() for g in (min_good,max_good))
        scales=[(2*r/d.sqrt())**n/factorial(n)*shape.gamma()*factor for r,d in zip(rates,losses)]
        amplitudes.append(scales)
    for lo,hi in zip(edges,edges[1:]):
        x0,x1=enclose(lo).sqrt(),enclose(hi).sqrt()
        shifted=hi<=1
        v0,v1,curvature=arb(0),arb(0),arb(0)
        for n,scales in enumerate(amplitudes,1):
            p=n-int(shifted)
            endpoint0,endpoint1,second=[],[],[]
            for a,k in zip(scales,kappa):
                e0,e1=(-k*x0*x0).exp(),(-k*x1*x1).exp()
                endpoint0.append(e0*a*x0**p if p else e0*a)
                endpoint1.append(e1*a*x1**p if p else e1*a)
                slope=max(abs(p/x0-2*k*x0).upper(),abs(p/x1-2*k*x1).upper())
                second.append(e0*a*x1**p*slope**2)
            v0+=min(v.lower() for v in endpoint0)
            v1+=min(v.lower() for v in endpoint1)
            curvature+=max(v.upper() for v in second)
        v=(min(v0.lower(),v1.lower())-(x1-x0)**2*curvature/8).lower()
        assert v>0
        yield lo,hi,v,shifted,True
    for lo,hi,c,origin in lower_rows(low,4):
        if lo<L:
            yield lo,min(L,hi) if hi is not None else L,c,origin,False
        if hi is None or hi>T:
            assert not origin
            yield max(lo,T),hi,c,False,False


def transport_bound(low, high, L, T, delta, rows, mesh=96):
    r=enclose(low).union(enclose(high))
    d=1-r*r
    c, reflected=width_constants(delta)
    cosines=[(arb(1)/2,c), *((w/2,-b) for w,b in reflected)]
    core_row_floor=min((w*(enclose(a).sqrt() if shift else 1)).lower()
                       for a,b,w,shift,core in rows if core)
    assert core_row_floor>0
    assert L==Q(1,4) and T==4
    cuts=[Q(1,2)+Q(3*j,2*mesh) for j in range(mesh+1)]
    xcells=[enclose(a).union(enclose(b)) for a,b in zip(cuts[:-1],cuts[1:])]
    masses=[(-enclose(a*a)).exp()-(-enclose(b*b)).exp() for a,b in zip(cuts[:-1],cuts[1:])]
    upper=arb(0)
    for x in xcells:
        value=arb(0)
        for y,mass in zip(xcells,masses):
            xy=x*y
            distance=x-y
            separation=(distance*distance).nonnegative_part()
            for weight,v in cosines:
                S=(-r*r*separation+2*r*(v-r)*xy)/d
                derivative=2*r/d+2*(((1+r*r)*v-2*r)*xy-r*separation)/d**2
                value+=mass*weight*S.exp()*abs(derivative).upper()/d
        ap_der=(arb(4)/3)*(2*x*x/d+4*r*r/d**2).sqrt()
        assert value.is_finite() and ap_der.is_finite(), (r,d,x,value,ap_der)
        upper=max(upper,(value+ap_der).upper())
    assert upper>0
    return ((enclose(high-low)*upper)/core_row_floor).upper()


def matrix_check(low,rate,L,T,delta,N,M,J,mesh,cap,prec,anchor,penalty):
    ctx.prec=prec
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    degree=J
    ap,mixed,correction=polar_coefficients(delta,degree)
    rows=list(row_point(low,rate,L,T,mesh,ap,mixed))
    Apow=[arb(0) for _ in range(4*N+1)]
    Bpow=[arb(0) for _ in range(2*N+J+1)]
    Cpow=[arb(0) for _ in range(2*J+1)]
    AT=[arb(0) for _ in range(2*N+1)]
    BT=[arb(0) for _ in range(J+1)]
    TT=arb(0)
    r_anchor=enclose(anchor)
    d_anchor=1-r_anchor*r_anchor
    k_anchor=r_anchor*r_anchor/d_anchor
    tilt_weight=(enclose(penalty)/d_anchor).sqrt()
    excess=arb(0)
    inv_weight_max=arb(0)
    for lo,hi,c,origin,core in rows:
        a,b=enclose(lo).sqrt(),None if hi is None else enclose(hi).sqrt()
        shift=int(not origin)
        m1=moments(arb(1),a,b,len(Apow)-1+shift)
        for j in range(len(Apow)):
            Apow[j]+=m1[j+shift]/c
        tilt=moments(1+k_anchor,a,b,2*N+shift)
        for j in range(len(AT)):
            AT[j]+=tilt[j+shift]*tilt_weight/c
        tilt2=moments(1+2*k_anchor,a,b,shift)
        TT+=tilt2[shift]*tilt_weight**2/c
        if core:
            cross=moments(1+k+k_anchor,a,b,J+shift)
            for j in range(len(BT)):
                BT[j]+=cross[j+shift]*tilt_weight/c
        w_max=b if (not origin and hi is not None and hi<=1) else arb(1)
        inv_weight_max=max(inv_weight_max,(w_max/c).upper())
        if origin:
            excess+=2*(b-a)/c
        elif hi is None:
            assert 1/c<=2
        else:
            excess+=(1/c-2).nonnegative_part()*enclose(hi-lo)
        if core:
            # Cross and local-local moments carry one and two exponentials.
            mb=moments(1+k,a,b,len(Bpow)-1+shift)
            mc=moments(1+2*k,a,b,len(Cpow)-1+shift)
            for pp,src in [(Bpow,mb),(Cpow,mc)]:
                for j in range(len(pp)):
                    pp[j]+=src[j+shift]/c
    AP0=arb_mat([[r**j*arb((-1)**a*comb(j,a))/factorial(a) if a<=j else arb(0)
                 for a in range(N+1)] for j in range(1,N+1)])
    AP1=arb_mat([[r**j*r.sqrt()*arb((-1)**a*comb(j+1,a+1))/factorial(a) if a<=j else arb(0)
                 for a in range(N)] for j in range(N)])
    bases=[AP0,AP1]
    aa=Apow[0]
    means=[B*arb_mat([[Apow[2*j+b]] for j in range(B.ncols())]) for b,B in enumerate(bases)]
    # The local correction must be positive to permit arbitrary masks.
    assert all(val>0 for val in correction)
    scales=[(v*(2*r/d)**n/(d*factorial(n))).sqrt()
            for n,v in enumerate(correction,1)]
    means.append(arb_mat([[scale*Bpow[n]] for n,scale in enumerate(scales,1)]))
    blocks={}
    for i,B in enumerate(bases):
        for j,C in enumerate(bases[:i+1]):
            block=B*arb_mat([[Apow[2*(a+b)+i+j] for b in range(C.ncols())]
                             for a in range(B.ncols())])*C.transpose()
            block-=means[i]*means[j].transpose()/aa
            blocks[i,j]=block
            blocks[j,i]=block.transpose()
    for i,B in enumerate(bases):
        block=B*arb_mat([[s*Bpow[2*a+n+i] for n,s in enumerate(scales,1)]
                         for a in range(B.ncols())])
        block-=means[i]*means[2].transpose()/aa
        blocks[i,2]=block
        blocks[2,i]=block.transpose()
    block=arb_mat([[s1*s2*Cpow[i+j] for j,s2 in enumerate(scales,1)]
                   for i,s1 in enumerate(scales,1)])
    blocks[2,2]=block-means[2]*means[2].transpose()/aa
    tilt_cross=[]
    for i,B in enumerate(bases):
        tilt_cross.append(B*arb_mat([[AT[2*k+i]] for k in range(B.ncols())]))
    tilt_cross.append(arb_mat([[s*BT[j]] for j,s in enumerate(scales,1)]))
    for j in range(3):
        blocks[j,3]=tilt_cross[j]-means[j]*(AT[0]/aa)
        blocks[3,j]=blocks[j,3].transpose()
    blocks[3,3]=arb_mat([[TT-AT[0]**2/aa]])
    indexing=[(i,j) for i in range(4) for j in range(N if i<2 else J if i==2 else 1)]
    G=arb_mat([[blocks[i,j][a,b] for j,b in indexing] for i,a in indexing])
    H=energy(low,rate,N,M)
    P=arb_mat([[H[a+b0*N,b+b1*N] if b0<2 and b1<2 else
                (arb(1) if b0==b1==2 and a==b else arb(-1) if b0==b1==3 else arb(0))
                for b1,b in indexing] for b0,a in indexing])
    gap=1-r*r
    ap_tail=tail(rate,N,M,2+excess/gap)

    # On a compact mask the upper Taylor-correction tail may retain only its
    # positive part. Each coefficient of k_T is at most 1; k_AP coefficients
    # are nonnegative. Enlarge the Poisson estimate by two harmlessly.
    xmax=2*r*enclose(T)/d
    j=J+1
    assert xmax<j+1
    Ltail=2/d*(2*r*enclose(T)/(1+r)).exp()*(-xmax).exp()*xmax**j/factorial(j)/(1-xmax/(j+1))
    norm_const=Apow[0]
    transport=transport_bound(low,rate,L,T,delta,rows) if low<rate else arb(0)
    tail_total=(ap_tail+Ltail*norm_const+transport).upper()
    print('transport and total tail',float(transport),float(tail_total),flush=True)
    k=enclose(cap)-tail_total
    assert k>0
    pos_size=G.nrows()-1
    lower=arb_mat(2*N,2*N)
    for i in range(2*N):
        for j in range(i+1):
            value=H[i,j]-sum(lower[i,a]*lower[j,a] for a in range(j))
            if i==j:
                assert value>0, (i,value)
                lower[i,j]=value.sqrt()
            else:
                lower[i,j]=value/lower[j,j]
    transform=arb_mat([[lower[i,j] if i<2*N and j<2*N else int(i==j)
                        for j in range(pos_size)] for i in range(pos_size)])
    gram_plus=arb_mat([[G[i,j] for j in range(pos_size)] for i in range(pos_size)])
    gram_cross=arb_mat([[G[i,pos_size]] for i in range(pos_size)])
    projected=transform.transpose()*gram_plus*transform
    bridge=transform.transpose()*gram_cross
    negative=G[pos_size,pos_size]+k
    assert negative>0
    check=(arb_mat([[int(i==j)*k for j in range(pos_size)] for i in range(pos_size)])
           -projected+bridge*bridge.transpose()/negative)
    print("rates",low,rate,"core/exterior width box",L,T,delta,"operator cap",cap,
          "transport",float(transport),"tail",float(tail_total),"positive pivot",float(positive_pivots(check)),
          "reciprocal row mass",float(norm_const),flush=True)

def replay_slab(job):
    try:
        matrix_check(*job)
    except AssertionError as failed:
        raise AssertionError(str((job,str(failed)))) from None


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rate",type=Q,default=Q(".92"))
    parser.add_argument("--band",action="store_true")
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--step",type=Q,default=Q(".002"))
    parser.add_argument("--low",type=Q,default=None)
    parser.add_argument("--anchor",type=Q,default=None)
    parser.add_argument("--penalty",type=Q,default=Q("1.25"))
    parser.add_argument("--core",type=Q,default=Q(".25"))
    parser.add_argument("--outer",type=Q,default=Q("4"))
    parser.add_argument("--width",type=Q,default=Q(".08"))
    parser.add_argument("--cap",type=Q,default=Q(".93"))
    parser.add_argument("--N",type=int,default=76)
    parser.add_argument("--M",type=int,default=80)
    parser.add_argument("--J",type=int,default=110)
    parser.add_argument("--mesh",type=int,default=240)
    parser.add_argument("--precision",type=int,default=2000)
    args=parser.parse_args()
    if args.band:
        from concurrent.futures import ProcessPoolExecutor
        low,hi=Q(".892"),Q(".92")
        count=(hi-low)/args.step
        assert count.denominator==1 and count>0
        anchor=args.anchor or Q(".906")
        common=(args.core,args.outer,args.width,args.N,args.M,args.J,args.mesh,
                args.cap,args.precision,anchor,args.penalty)
        jobs=[(low+i*args.step,low+(i+1)*args.step,*common) for i in range(count.numerator)]
        if args.workers==1:
            list(map(replay_slab,jobs))
        else:
            with ProcessPoolExecutor(args.workers) as pool:
                list(pool.map(replay_slab,jobs))
        print("COMPLETE COVER",low,hi,"slabs",len(jobs),"anchor",anchor,
              "penalty",args.penalty,"cap",args.cap,flush=True)
    else:
        matrix_check(args.low or args.rate,args.rate,args.core,args.outer,args.width,
                     args.N,args.M,args.J,args.mesh,args.cap,args.precision,
                     args.anchor or args.rate,args.penalty)
