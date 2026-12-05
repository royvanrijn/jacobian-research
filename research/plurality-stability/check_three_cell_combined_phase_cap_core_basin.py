"""Replay the combined angular cap and two-mode basin at correlation 97/100."""
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_mat, ctx

from check_three_cell_high_rate_compatible_core_basin import cap_cosines, width_constants
from check_three_cell_sharp_aligned_pair import lower_rows, width_coef, tail
from check_three_cell_radial_angular_prices import enclose, moments


def positive_pivots(matrix):
    work=arb_mat(matrix)
    least=arb(100)
    n=work.nrows()
    for i in range(n):
        diag=work[i,i]
        assert diag>0,(i,float(diag.mid()),float(diag.rad()))
        least=min(least,diag.lower())
        factors=[work[j,i]/diag for j in range(i+1,n)]
        tails=[work[k,i] for k in range(i+1,n)]
        for j,phi in enumerate(factors,i+1):
            for k in range(j,n):
                work[k,j]-=tails[k-i-1]*phi
    return least


def radial_multiply(polys,alpha):
    # t L_j^alpha=(2j+alpha+1)L_j^alpha-(j+1)L_{j+1}^alpha
    #              -(j+alpha)L_{j-1}^alpha.
    out=[0]*(len(polys)+1)
    for j,c in enumerate(polys):
        out[j]+=(2*j+alpha+1)*c
        out[j+1]-=(j+1)*c
        if j:out[j-1]-=(j+alpha)*c
    return out


def fast_energy(lo,hi,N,M):
    r=enclose(hi)
    ratio=enclose(lo/hi)
    rp=[arb(1)]
    lp=[arb(1)]
    for j in range(N+1):
        rp.append(rp[-1]*r)
        lp.append(lp[-1]*ratio)
    terms={0:[],1:[]}
    fl=[factorial(k) for k in range(2*N+1)]
    rr=arb.pi()
    powers={0:[[1]],1:[[1]]}
    for alpha in (0,1):
        for j in range(N+1):
            powers[alpha].append(radial_multiply(powers[alpha][-1],alpha))
    zero=arb(0)
    for m in range(1,M+1):
        parity=m%2
        w=8*parity-Q(27,4)*(m%3!=0)
        if not w:continue
        if parity==0:assert w<0
        if parity==1:assert w>0
        old=[]
        vec=powers[parity][m//2]
        for p in range(max(0,(2*N-m)//2+1)):
            if p>0:
                tv=radial_multiply(vec,parity)
                for k,v in enumerate(vec):
                    tv[k]=(2*p+m-1)*v-tv[k]
                tv[-1]=-tv[-1]
                for k,v in enumerate(old):
                    tv[k]-=(p+m-1)*v
                assert all(x%p==0 for x in tv)
                old,vec=vec,[x//p for x in tv]
            wt=(enclose(Q(fl[p],fl[p+m])*2*abs(w))).sqrt()/(rr*m)
            h=p+m//2
            if parity==0:wt*=lp[h]
            coefficients=[wt*rp[h-j]*val for j,val in enumerate(vec) if j or parity]
            coefficients.extend([zero]*(N-len(coefficients)))
            terms[parity].append(coefficients)
    C0=arb_mat(terms[0])
    C1=arb_mat(terms[1])
    A=arb_mat([[int(i==j) for j in range(N)] for i in range(N)])-C0.transpose()*C0
    B=C1.transpose()*C1
    return arb_mat([[A[i,j] if i<N and j<N else B[i-N,j-N] if i>=N and j>=N else 0
                    for j in range(2*N)] for i in range(2*N)])


def harmonic_guard(delta):
    pi=arb.pi()
    diff=enclose(delta)
    b=arb(1)/3
    assert 0<diff<=enclose(Q(1,50))
    lower=(pi*(b-diff)).sin()/pi
    upper=(pi*(b+diff)).sin()/pi
    cosine_hi=(pi*(b-diff)).cos()
    cosine_lo=(pi*(b+diff)).cos()
    assert cosine_hi/cosine_lo*(1-cosine_lo*cosine_lo)<1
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
    gamma=Q(1,25) if delta<=Q(1,100) else Q(7,200)
    assert edge**2/(6*factor)>enclose(gamma)
    return enclose(gamma)


def polar_coefficients(delta, order):
    pi=arb.pi()
    c,signed=width_constants(delta)
    gamma=harmonic_guard(delta)
    beta=arb(1)/4
    if delta<=Q(1,200):
        cfirst,clast=cap_cosines(delta)
    else:
        cfirst=clast=arb(0)
    linear=2*gamma-(cfirst-clast)/6
    quad=-(beta*(cfirst-clast)+(cfirst*cfirst-clast*clast)/2)/6
    assert 0<linear<=enclose(Q(2,25)) and -enclose(Q(1,80))<quad<=0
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


def row_point(rate,T,mesh,ap,mixed):
    l=r=enclose(rate)
    k0,k1=l*l/(1-l*l),r*r/(1-r*r)
    d0=1-l*l
    xT=enclose(T).sqrt()
    n_pan=mesh*int(float(xT)+.99999)
    edges=[Q(j*j,mesh*mesh) for j in range(n_pan+1)
           if Q(j*j,mesh*mesh)<T]+[T]
    def powers(value,num):
        out=[arb(1)]
        for j in range(num):
            out.append(out[-1]*value)
        return out
    def gamma_table(num):
        # Entry n is Gamma(1+n/2).
        values=[arb(1),arb.pi().sqrt()/2]
        for j in range(num-1):
            values.append((1+arb(j)/2)*values[j])
        return values
    upto=len(ap)
    gamma=gamma_table(upto)
    ratio=enclose(T)/d0
    dist=(-ratio).exp()
    sqratio=powers(ratio.sqrt(),upto+2)
    upper=[dist,ratio.sqrt().erfc()+sqratio[1]*dist/gamma[1]]
    for n in range(2,upto+1):
        upper.append(upper[n-2]+sqratio[n]*dist/gamma[n])
    dk=powers((k0.sqrt()),upto),powers((k1.sqrt()),upto)
    amplitudes=[]
    for n,(a,b) in enumerate(zip(ap,mixed,strict=True),1):
        assert b>a
        amplitudes.append(arb(2)**n/factorial(n)*gamma[n]*(a*upper[n]+b*(1-upper[n])))
    for lo,hi in zip(edges,edges[1:]):
        x0,x1=enclose(lo).sqrt(),enclose(hi).sqrt()
        shifted=hi<=1
        exponent=[[(-k*x*x).exp() for x in (x0,x1)] for k in (k0,k1)]
        e0,e1=exponent[0][0],exponent[1][1]
        xs=powers(x0,upto+2),powers(x1,upto+2)
        corners=[[arb(0),arb(0)],[arb(0),arb(0)]]
        curvx,curvk=arb(0),arb(0)
        for n,a in enumerate(amplitudes,1):
            p=n-int(shifted)
            power=arb(n)/2
            factormax=e0*a*dk[1][n]
            for i,k in enumerate((k0,k1)):
                for j,x in enumerate((x0,x1)):
                    corners[i][j]+=exponent[i][j]*a*dk[i][n]*xs[j][p]
            if lo>0:
                slope=max(abs(p/x0-2*k0*x0).upper(),abs(p/x1-2*k1*x1).upper())
                curvx+=factormax*xs[1][p]*slope**2
            else:
                curvx+=factormax*4*k1*k1*xs[1][p+2]
                if p>=2:
                    curvx+=factormax*p*(p-1)*xs[1][p-2]
            slopek=max(abs(power/k0-x0*x0).upper(),abs(power/k1-x1*x1).upper())
            curvk+=factormax*xs[1][p]*slopek**2
        v=min(x.lower() for row in corners for x in row)-((x1-x0)**2*curvx+abs(k1-k0).upper()**2*curvk)/8
        assert v>0,(lo,hi,float(v))
        yield lo,hi,v,shifted,True
    for lo,hi,c,origin in lower_rows(rate,4):
        if hi is not None and hi<=T:
            continue
        assert not origin
        yield max(lo,T),hi,c,False,False


def matrix_check(rate,T,delta,N,M,J,mesh,cap,prec):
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
        if origin:
            excess+=2*(b-a)/c
        elif hi is None:
            assert 1/c<=2
        else:
            excess+=(1/c-2).nonnegative_part()*enclose(hi-lo)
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
    occupancy=Q(1,10**10)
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
          occupancy*delta**2,'mean',float(mean_energy),
          'sparse loss',float(smallset),'row loss',float(rel_loss),
          'tail',float(rem_tail),'upper',float(total_upper),flush=True)

    first=positive_pivots(G)
    baseline=target*G-G*head_ap*G
    transfer=arb_mat(len(indexing),J)
    for n in range(J):
        # Keep the original vertex normalization enclosure at l=r.
        transfer[2*N+n,n]=(((2*r/d)/(2*r/d))**(n+1)*(d/d)).sqrt()
    block=G*transfer
    second=positive_pivots(baseline-block*block.transpose())
    print('directed point',rate,T,delta,cap,
          'Gram',float(first),'test',float(second),flush=True)


if __name__=='__main__':
    matrix_check(Q(97,100),Q(4),Q(1,200),
                 N=153,M=111,J=210,mesh=160,cap=Q('.99965'),prec=7100)
