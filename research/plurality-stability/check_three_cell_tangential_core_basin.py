"""Directed location-sensitive radial entry criterion at correlation 97/100."""
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_mat, ctx

from check_three_cell_high_rate_compatible_core_basin import cap_cosines, width_constants
from check_three_cell_sharp_aligned_pair import lower_rows, width_coef, tail
from check_three_cell_radial_angular_prices import enclose, moments


from check_three_cell_combined_phase_cap_core_basin import fast_energy, positive_pivots, row_point


def harmonic_guard(delta):
    pi=arb.pi()
    diff=enclose(delta)
    b=arb(1)/3
    assert 0<diff<=enclose(Q(1,50))
    lower=(pi*(b-diff)).sin()/pi
    upper=(pi*(b+diff)).sin()/pi
    cosine_hi=(pi*(b-diff)).cos()
    cosine_lo=(pi*(b+diff)).cos()
    beta={Q(1,100):Q(217,1000),Q(1,200):Q(202,1000),Q(1,50):Q(1,4)}[delta]
    assert cosine_hi/cosine_lo*(1-cosine_lo*cosine_lo)<4*enclose(beta)
    base=arb(3).sqrt()/(2*pi)
    scale=3*base*base/2
    gram_error=4*max((base*base-lower*lower).upper(),(upper*upper-base*base).upper())
    assert gram_error<scale
    assert ((scale+gram_error)/(scale-gram_error)).sqrt()<arb(4)/3
    factor=upper/lower
    offdiag=factor*(factor-1)
    cosine_delta=max((cosine_hi-arb(1)/2).upper(),(arb(1)/2-cosine_lo).upper())
    edge=(arb(3)/2-2*offdiag).sqrt()/2-cosine_delta*(arb(3)/2+2*offdiag).sqrt()
    assert edge>0
    gamma={Q(1,100):Q(91,1000),Q(1,200):Q(107,1000),Q(1,50):Q(65,1000)}[delta]
    difference=arb.pi()*factor*(arb(8)/3).sqrt()*diff
    assert difference<1
    frame=arb(3)/2+2*offdiag+arb(3)/2*difference
    assert edge**2/(2*factor*frame)>enclose(gamma)
    return enclose(gamma),enclose(beta)



def polar_coefficients(delta, order):
    pi=arb.pi()
    c,signed=width_constants(delta)
    gamma,beta=harmonic_guard(delta)
    if delta<=Q(1,200):
        cfirst,clast=cap_cosines(delta)
    else:
        cfirst=clast=arb(0)
    linear=2*gamma-(cfirst-clast)/6
    quad=-(beta*(cfirst-clast)+(cfirst*cfirst-clast*clast)/2)/6
    assert 0<linear<enclose(Q(11,50)) and -enclose(Q(1,80))<quad<=0
    assert c>enclose(Q(99,100))
    bmax=max(b.upper() for w,b in signed)
    assert bmax<enclose(Q(3,5))
    assert 2*linear*beta+2*abs(quad)<(c*c-bmax*bmax)/2
    A=[]; C=[]; P=[]
    for n,raw in enumerate(width_coef(order),1):
        ap_diag=enclose(raw)/pi**2
        reflected=sum(w*(-b)**n for w,b in signed)
        penalty=(cfirst**n-clast**n)/6+linear*n*(-beta)**(n-1)
        if n>=2:
            penalty+=quad*n*(n-1)*(-beta)**(n-2)
        mixed_diag=(c**n-reflected)/2+penalty
        mixed_positive=(c**n+reflected)/2+penalty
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


def recip_excess(a,b,c,origin):
    if origin:
        inv=(1/c).upper()
        left=a.lower()
        right=min(b.upper(),inv/2)
        return (2*inv*(right-left)-2*(right*right-left*left)).upper() if right>left else arb(0)
    if b is None:
        assert 1/c<=2
        return arb(0)
    return (1/c-2).nonnegative_part()*(b*b-a*a).upper()



def matrix_check(rate,T,delta,N,M,J,mesh,cap,prec,occupancy):
    ctx.prec=prec
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    degree=J
    ap,mixed,correction=polar_coefficients(delta,degree)
    rows=list(row_point(rate,T,mesh,ap,mixed))
    print('integrating rows',len(rows),flush=True)
    Apow=[arb(0) for _ in range(4*N+1)]
    Bpow=[arb(0) for _ in range(2*N+degree+1)]
    Cpow=[arb(0) for _ in range(max(2*degree,2*(J+4))+1)]
    excess=arb(0)
    for lo,hi,c,origin,core in rows:
        a,b=enclose(lo).sqrt(),None if hi is None else enclose(hi).sqrt()
        shift=int(not origin)
        m1=moments(arb(1),a,b,len(Apow)-1+shift)
        for j in range(len(Apow)):
            Apow[j]+=m1[j+shift]/c
        excess+=recip_excess(a,b,c,origin)
        if core:
            mb=moments(1+k,a,b,len(Bpow)-1+shift)
            mc=moments(1+2*k,a,b,len(Cpow)-1+shift)
            for pp,src in [(Bpow,mb),(Cpow,mc)]:
                for j in range(len(pp)):
                    pp[j]+=src[j+shift]/c
    print('building Gram matrix',flush=True)
    AP0=arb_mat([[r**j*arb((-1)**a*comb(j,a))/factorial(a) if a<=j else arb(0)
                 for a in range(N+1)] for j in range(1,N+1)])
    AP1=arb_mat([[r**j*r.sqrt()*arb((-1)**a*comb(j+1,a+1))/factorial(a) if a<=j else arb(0)
                 for a in range(N)] for j in range(N)])
    bases=[AP0,AP1]
    aa=Apow[0]
    means=[B*arb_mat([[Apow[2*j+b]] for j in range(B.ncols())]) for b,B in enumerate(bases)]
    # Include the exact sign before taking the square root of each correction.
    signs=[1 if val>0 else -1 for val in correction]
    assert all(val>0 or val<0 for val in correction)
    scales=[(abs(v)*(2*r/d)**n/(d*factorial(n))).sqrt()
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
    indexing=[(i,j) for i in range(3) for j in range(N if i<2 else degree)]
    G=arb_mat([[blocks[i,j][a,b] for j,b in indexing] for i,a in indexing])
    print('building AP energy',flush=True)
    H=fast_energy(rate,rate,N,M)
    head_ap=arb_mat([[H[a+b0*N,b+b1*N] if b0<2 and b1<2 else 0
                      for b1,b in indexing] for b0,a in indexing])
    gap=1-r*r
    ap_tail=tail(rate,N,M,2+excess/gap)
    xmax=2*r*enclose(T)/d
    j=J+1
    assert xmax<j+1
    rel=(-xmax).exp()*xmax**j/factorial(j)/(1-xmax/(j+1))
    core_tail=3*rel/d*(2*r*enclose(T)/(1+r)).exp()*aa
    target=enclose(cap)-(ap_tail+core_tail).upper()
    print('rows',len(rows),'dimension',len(indexing),'AP tail',float(ap_tail),
          'core tail',float(core_tail), 'target',float(target),flush=True)
    assert target>0
    assert all(v>0 for v in correction)
    radial_mean=means[0]/aa
    core_mean=means[2]/aa
    radial_tail=(2+excess/gap)*r**(2*N+2)/aa
    mean_energy=(arb(4)/3*(1+(radial_mean.transpose()*radial_mean)[0,0]
                           +radial_tail)
                 +(core_mean.transpose()*core_mean)[0,0]).upper()
    assert mean_energy>0
    origin=Q(1,100)
    ap_rows=list(lower_rows(rate,4))
    ap_floor=arb(10)
    ap_origin=arb(10)
    ap_regular=arb(10)
    for a,b,w,near in ap_rows:
        floor=w if near or (b is None or b>=1) else w/enclose(b).sqrt()
        ap_floor=min(ap_floor,floor.lower())
        if a<origin:
            cut=origin if b is None or b>origin else b
            ap_origin=min(ap_origin,(w if near else w/enclose(cut).sqrt()).lower())
        if b is None or b>origin:
            ap_regular=min(ap_regular,(w*enclose(origin).sqrt() if near else w).lower())
    core_floor=min((w if near else w/enclose(b).sqrt()).lower()
                   for a,b,w,near,core in rows if core)
    assert min(ap_floor,ap_origin,ap_regular,core_floor)>0
    rate_exponent=2*r/(1+r)
    pre=4/(3*d)
    diag_origin=pre*(rate_exponent*enclose(origin)).exp()
    factor=(arb.pi()*d/(8*2*r)).sqrt()
    diag_regular=pre*factor*max(
        ((rate_exponent*enclose(x)).exp()/enclose(x).sqrt()).upper()
        for x in (origin,T))
    smallset=2*enclose(occupancy).sqrt()*(diag_origin+mean_energy)/ap_origin
    smallset+=enclose(occupancy)*(diag_regular+mean_energy)/ap_regular
    diag_loss=5*r*enclose(T).sqrt()/d**2*(rate_exponent*enclose(T)).exp()
    rel_loss=enclose(occupancy)*diag_loss/core_floor
    assert rel_loss<1
    # Either the good row or the AP bad row dominates this universal floor.
    uniform=min(ap_floor,(1-rel_loss).lower()*min(core_floor,ap_floor))
    x_cap=enclose(T)
    reciprocal_cap=(1+arb.pi().sqrt())/uniform
    rem_tail=3*rel/d*(rate_exponent*x_cap).exp()*reciprocal_cap
    total_upper=enclose(cap)/(1-rel_loss)+smallset+rem_tail
    assert total_upper<1
    print('occupancy',occupancy,'unconditional width energy',
          Q(3,2)*occupancy*delta**2,'mean',float(mean_energy),
          'sparse loss',float(smallset),'row loss',float(rel_loss),
          'tail',float(rem_tail),'upper',float(total_upper),flush=True)

    first=positive_pivots(G)
    print("first pivot",float(first),flush=True)
    baseline=target*G-G*head_ap*G
    transfer=arb_mat(len(indexing),J)
    for n in range(J):
        # Keep the original vertex normalization enclosure at l=r.
        transfer[2*N+n,n]=(((2*r/d)/(2*r/d))**(n+1)*(d/d)).sqrt()
    block=G*transfer
    second=positive_pivots(baseline-block*block.transpose())
    print('directed point',rate,T,delta,cap,
          'Gram',float(first),'test',float(second),flush=True)


    max_loss=1-enclose(cap)
    regional_uniform=min(ap_floor,(1-max_loss).lower()*min(core_floor,ap_floor))
    regional_tail=3*rel/d*(rate_exponent*x_cap).exp()*(1+arb.pi().sqrt())/regional_uniform
    regional_mask_allowance(rate,T,rows,mean_energy,cap,regional_tail)


def regional_mask_allowance(rate,T,rows,mean_energy,cap,masked_tail_guard):
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    q=2*r/d
    rg=2*r/(1+r)
    rows=[row for row in rows if row[-1]]
    assert mean_energy<enclose(Q(4403,1000))
    assert masked_tail_guard<enclose(Q(1,10**6))
    # d_T <= min(3/5,6a/5) exp(a). The 3/5 follows from
    # e^(ac)/2 + A a exp(-beta a) with A=.182. Its derivative
    # has absolute value < 6 exp(a)/5.
    A=enclose(Q(182,1000))
    beta=enclose(Q(217,1000))
    assert arb(1)/2+A/((1+beta)*arb(1).exp())<enclose(Q(3,5))
    assert 1+A*(1+beta/((1+beta)*arb(1).exp()))<enclose(Q(6,5))
    # The row and mean have already been enclosed at full precision.
    # Outward rounding to a shorter ball suffices for this grid scan.
    ctx.prec=300
    floor_rows=list(lower_rows(rate,4))
    bands=(Q(0),Q(1,100),Q(1,4),Q(1),Q(2),Q(4))
    print('band endpoints',bands)
    losses=[]
    traces=[]
    for a,b in zip(bands,bands[1:]):
        iy0=enclose(a).sqrt()
        iy1=enclose(b).sqrt()
        n=100
        upper=arb(0)
        trace=arb(0)
        for j in range(n):
            y0=iy0+(iy1-iy0)*j/n
            y1=iy0+(iy1-iy0)*(j+1)/n
            for lo,hi,c,near,_ in rows:
                x0=enclose(lo).sqrt()
                x1=enclose(hi).sqrt()
                dd=max(arb(0),(x0-y1).lower(),(y0-x1).lower())
                kernel=(-k*dd**2+rg*x1*y1).exp()/d
                if near:
                    factor=(enclose(Q(6,5))*q*y1).upper()
                    if lo>0:factor=min(factor,(enclose(Q(3,5))/x0).upper())
                else:
                    factor=min(enclose(Q(3,5)).upper(),(enclose(Q(6,5))*q*x1*y1).upper())
                upper=max(upper,(kernel*factor/c).upper())
            for lo,hi,c,near in floor_rows:
                left=max(y0.lower(),enclose(lo).sqrt().lower())
                right=y1.upper() if hi is None else min(y1.upper(),enclose(hi).sqrt().upper())
                if right<left:continue
                M=enclose(Q(4,3))/d*(rg*right**2).exp()
                if left>0:M*=min(arb(1),(arb.pi()/(8*q*left**2)).sqrt().upper())
                M+=enclose(Q(4403,1000))
                if a==0:
                    # Integrate M/(c*y) using the reciprocal square-root bound.
                    factor=c if near else c/right
                else:
                    factor=c*left if near else c
                trace=max(trace,(M/factor).upper())
        di=int(float(upper))+1
        tr=int(float(trace))+1
        assert enclose(Q(di))>upper and enclose(Q(tr))>trace
        losses.append(di);traces.append(tr)
        print(a,b,'diag',di,'trace',tr,flush=True)
    assert all(x<=y for x,y in zip(losses,(10,16,4,8,61),strict=True))
    assert all(x<=y for x,y in zip(traces,(16,128,15,19,73),strict=True))
    print('regional Taylor tail',float(masked_tail_guard),flush=True)
    for diag,trace,mass in [(8,19,Q(1,5000)),(61,73,Q(1,25000))]:
        coeff=cap/(1-diag*mass)+trace*mass+Q(1,10**6)
        assert coeff<1
        print('regional occupancy',mass,'relative upper',float(coeff),flush=True)



if __name__=='__main__':
    matrix_check(Q(97,100),Q(4),Q(1,100),
                 N=153,M=111,J=210,mesh=160,cap=Q('.9945'),prec=7100,
                 occupancy=Q(1,50_000_000))
