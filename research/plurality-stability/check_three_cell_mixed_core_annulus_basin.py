"""Directed arbitrary-inner-disk comparison at correlation 97/100."""
from fractions import Fraction as Q
from math import comb, factorial
from flint import arb, arb_mat, ctx

from check_three_cell_high_rate_compatible_core_basin import cap_cosines, width_constants
from check_three_cell_sharp_aligned_pair import lower_rows, width_coef, tail
from check_three_cell_radial_angular_prices import enclose, moments


from check_three_cell_combined_phase_cap_core_basin import fast_energy, positive_pivots


def harmonic_guard(delta):
    pi=arb.pi()
    diff=enclose(delta)
    b=arb(1)/3
    assert 0<diff<=enclose(Q(1,50))
    lower=(pi*(b-diff)).sin()/pi
    upper=(pi*(b+diff)).sin()/pi
    cosine_hi=(pi*(b-diff)).cos()
    cosine_lo=(pi*(b+diff)).cos()
    assert delta==Q(1,200)
    beta=Q(101,500)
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
    gamma=Q(107,1000)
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



def cross_coefficients(delta, order):
    """The width Taylor comparison with exactly one unrestricted slice."""
    pi=arb.pi()
    width=enclose(delta)
    b=arb(1)/3
    x=pi*(2*b+width)
    c=2*(1-x.cos())/x**2
    cp=(pi*(4*b+width)).cos()
    pos=[(arb(1)/3,cp)]
    for j in range(1,33):
        w=Q((33-j)**2-(32-j)**2,32**2)
        pos.append((enclose(w*Q(2,3)),(pi*(2*b-(b+width)*j/32)).cos()))
    assert sum(w*v for w,v in pos)>cp
    assert c>max(abs(v).upper() for w,v in pos)
    A=[]; C=[]
    for n in range(1,order+1):
        pp=sum(w*v**n for w,v in pos)
        A.append((c**n+pp)/2)
        C.append((c**n-pp)/2)
    assert all(v>0 for v in C)
    return A,C


def row_point(rate,T,U,mesh,ap,mixed,cross):
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    xT=enclose(T).sqrt()
    n_pan=mesh*int(float(xT)+.99999)
    edges=sorted({Q(j*j,mesh*mesh) for j in range(n_pan+1)
                  if Q(j*j,mesh*mesh)<T}|{T,U})
    amps=[[],[]]
    t_hi=enclose(T)/d
    t_lo=enclose(U)/d
    for n,(a,b,c) in enumerate(zip(ap,mixed,cross,strict=True),1):
        shape=1+arb(n)/2
        upper=t_hi.gamma_upper(shape,1)
        whole=t_hi.gamma_lower(shape,1)
        inner=t_lo.gamma_lower(shape,1)
        annular=whole-inner
        factor=(2*r/d.sqrt())**n/factorial(n)*shape.gamma()
        amps[0].append(factor*(a*(upper+inner)+c*annular))
        amps[1].append(factor*(a*upper+c*inner+b*annular))
    for lo,hi in zip(edges,edges[1:]):
        x0,x1=enclose(lo).sqrt(),enclose(hi).sqrt()
        shifted=hi<=1
        e0,e1=(-k*x0*x0).exp(),(-k*x1*x1).exp()
        v0,v1,curvature=arb(0),arb(0),arb(0)
        s=int(lo>=U)
        for n,a in enumerate(amps[s],1):
            p=n-int(shifted)
            y0=e0*a*x0**p if p else e0*a
            y1=e1*a*x1**p if p else e1*a
            v0+=y0
            v1+=y1
            if lo>0:
                slope=max(abs(p/x0-2*k*x0).upper(),abs(p/x1-2*k*x1).upper())
                curvature+=e0*a*x1**p*slope**2
            else:
                curvature+=e0*a*4*k*k*x1**(p+2)
                if p>=2:
                    curvature+=e0*a*p*(p-1)*x1**(p-2)
        v=(min(v0.lower(),v1.lower())-(x1-x0)**2*curvature/8).lower()
        assert v>0
        yield lo,hi,v,shifted,s
    for lo,hi,c,origin in lower_rows(rate,4):
        if hi is not None and hi<=T:
            continue
        assert not origin
        yield max(lo,T),hi,c,False,None


def matrix_check(rate,T,U,delta,N,M,J,Jcross,mesh,cap,prec):
    ctx.prec=prec
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    ap,mixed,local=polar_coefficients(delta,J)
    cross,dcross=cross_coefficients(delta,J)
    # The AP positive pair coefficients are the difference between
    # the compatible kernel and its canonical correction.
    def ap_coef(n):
        pi=arb.pi()
        w=Q(comb(n,n//2),2**n) if n%2==0 else Q(0)
        return enclose(w)+sum(
            enclose(Q(comb(n,(n-m)//2),2**(n-1)*m*m)*
                    (8*(m%2==1)-Q(27,4)*(m%3!=0)))
                for m in range(1+(n%2==0),n+1,2))/pi**2
    cc=[v-ap_coef(n) for n,v in enumerate(cross[:Jcross],1)]
    signs=[1 if a>0 else -1 for a in cc]
    assert all(a<0 or a>0 for a in cc)
    rows=list(row_point(rate,T,U,mesh,ap,mixed,dcross))
    print('integrating rows',len(rows),flush=True)
    Apow=[arb(0) for _ in range(4*N+1)]
    Bpow=[[arb(0) for _ in range(2*N+j+1)] for j in (Jcross,J)]
    Cpow=[[arb(0) for _ in range(2*j+1)] for j in (Jcross,J)]
    excess=arb(0)
    for lo,hi,c,origin,s in rows:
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
        if s is not None:
            mb=moments(1+k,a,b,len(Bpow[s])-1+shift)
            mc=moments(1+2*k,a,b,len(Cpow[s])-1+shift)
            for pp,src in [(Bpow[s],mb),(Cpow[s],mc)]:
                for j in range(len(pp)):
                    pp[j]+=src[j+shift]/c
    AP0=arb_mat([[r**j*arb((-1)**a*comb(j,a))/factorial(a) if a<=j else arb(0)
                 for a in range(N+1)] for j in range(1,N+1)])
    AP1=arb_mat([[r**j*r.sqrt()*arb((-1)**a*comb(j+1,a+1))/factorial(a) if a<=j else arb(0)
                 for a in range(N)] for j in range(N)])
    bases=[AP0,AP1]
    aa=Apow[0]
    means=[B*arb_mat([[Apow[2*j+b]] for j in range(B.ncols())]) for b,B in enumerate(bases)]
    # Core features use their natural weights. Scale inner-disk
    # features by the remaining cross coefficient magnitude.
    assert all(v>0 for v in local)
    scales1=[(v*(2*r/d)**n/(d*factorial(n))).sqrt()
             for n,v in enumerate(local,1)]
    scales0=[abs(v)*(2*r/d)**n/(d*factorial(n))/scales1[n-1]
             for n,v in enumerate(cc,1)]
    scales=[scales0,scales1]
    for s,values in enumerate(scales):
        means.append(arb_mat([[scale*Bpow[s][n]]
                               for n,scale in enumerate(values,1)]))
    blocks={}
    for i,B in enumerate(bases):
        for j,C in enumerate(bases[:i+1]):
            block=B*arb_mat([[Apow[2*(a+b)+i+j] for b in range(C.ncols())]
                             for a in range(B.ncols())])*C.transpose()
            block-=means[i]*means[j].transpose()/aa
            blocks[i,j]=block
            blocks[j,i]=block.transpose()
    for s,values in enumerate(scales):
        for i,B in enumerate(bases):
            block=B*arb_mat([[v*Bpow[s][2*a+n+i] for n,v in enumerate(values,1)]
                               for a in range(B.ncols())])
            block-=means[i]*means[s+2].transpose()/aa
            blocks[i,s+2]=block
            blocks[s+2,i]=block.transpose()
        block=arb_mat([[v1*v2*Cpow[s][i+j] for j,v2 in enumerate(values,1)]
                         for i,v1 in enumerate(values,1)])
        blocks[s+2,s+2]=block-means[s+2]*means[s+2].transpose()/aa
    blocks[2,3]=-means[2]*means[3].transpose()/aa
    blocks[3,2]=blocks[2,3].transpose()
    counts=(N,N,Jcross,J)
    indexing=[(i,j) for i in range(4) for j in range(counts[i])]
    G=arb_mat([[blocks[i,j][a,b] for j,b in indexing] for i,a in indexing])
    gap=1-r*r
    ap_tail=tail(rate,N,M,2+excess/gap)
    def poisson(x,j):
        assert x<j+1
        return (-x).exp()*x**j/factorial(j)/(1-x/(j+1))
    core_tail=3/d*(2*r*enclose(T)/(1+r)).exp()*aa*poisson(2*r*enclose(T)/d,J+1)
    cross_tail=3/d*(2*r*enclose(T*U).sqrt()/(1+r)).exp()*aa*poisson(2*r*enclose(T*U).sqrt()/d,Jcross+1)
    target=enclose(cap)-(ap_tail+core_tail+cross_tail).upper()
    print('rows',len(rows),'dimension',len(indexing),'AP tail',float(ap_tail),
          'core tail',float(core_tail),'cross tail',float(cross_tail),'target',float(target),flush=True)
    assert target>0
    print('building AP energy',flush=True)
    H=fast_energy(rate,rate,N,M)
    def metric(b0,a,b1,b):
        if b0<2 and b1<2:return H[a+b0*N,b+b1*N]
        if b0==b1==3 and a==b:return arb(1)
        if {b0,b1}=={2,3} and a==b:return arb(signs[a])
        return arb(0)
    P=arb_mat([[metric(b0,a,b1,b) for b1,b in indexing] for b0,a in indexing])
    first=positive_pivots(G)
    print("first pivot",float(first),flush=True)
    second=positive_pivots(target*G-G*P*G)
    print('directed point',rate,U,T,delta,cap,'Gram',float(first),'test',float(second),flush=True)


if __name__=='__main__':
    matrix_check(Q(97,100),Q(4),Q(1,10_000),Q(1,200),
                 N=153,M=111,J=210,Jcross=12,mesh=160,cap=Q('.9965'),prec=7200)
