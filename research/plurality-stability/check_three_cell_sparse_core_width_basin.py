"""Directed .95 width comparison with sparse core deviations and arbitrary tails."""

from fractions import Fraction as Q
from math import comb, factorial
from flint import arb,arb_mat,ctx
from check_three_cell_sharp_aligned_pair import lower_rows, width_coef, energy, tail
from check_three_cell_radial_angular_prices import enclose, moments, positive_pivots


def width_constants(delta):
    pi=arb.pi()
    phase=2*pi*enclose(delta)
    c=2*(1-phase.cos())/phase**2
    raw=[arb(1)/2,-(2*pi/3-phase).cos(),-(2*pi/3+phase/2).cos()]
    def down(x):
        q=Q(int(float(x.lower())*10**8)-1,10**8)
        assert 0<enclose(q)<x
        return enclose(q)
    return down(c),[(arb(w)/9,b if i==0 else down(b))
                    for i,(w,b) in enumerate(zip((6,2,1),raw))]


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


def row_point(rate, T, mesh, ap, mixed):
    r=enclose(rate)
    d=1-r*r
    k=r*r/d
    xT=enclose(T).sqrt()
    assert xT == 2
    n_pan=2*mesh
    edges=[Q(j*j,mesh*mesh) for j in range(n_pan+1) if Q(j*j,mesh*mesh)<T]+[T]
    amplitudes=[]
    for n,(a,b) in enumerate(zip(ap,mixed,strict=True),1):
        shape=1+arb(n)/2
        ratio=enclose(T)/d
        upper=ratio.gamma_upper(shape,1)
        lower=ratio.gamma_lower(shape,1)
        factor=(2*r/d.sqrt())**n/factorial(n)*shape.gamma()
        amplitudes.append(factor*(a*upper+b*lower))
    # Lower-bound each positive finite row by its endpoint secant,
    # allowing an upward-curvature error on the whole panel.
    for lo,hi in zip(edges,edges[1:]):
        x0,x1=enclose(lo).sqrt(),enclose(hi).sqrt()
        shifted=hi<=1
        e0,e1=(-k*x0*x0).exp(),(-k*x1*x1).exp()
        v0,v1,curvature=arb(0),arb(0),arb(0)
        for n,a in enumerate(amplitudes,1):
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
    Apow=[arb(0) for _ in range(4*N+1)]
    Bpow=[arb(0) for _ in range(2*N+J+1)]
    Cpow=[arb(0) for _ in range(2*J+1)]
    excess=arb(0)
    inv_weight_max=arb(0)
    for lo,hi,c,origin,core in rows:
        a,b=enclose(lo).sqrt(),None if hi is None else enclose(hi).sqrt()
        shift=int(not origin)
        m1=moments(arb(1),a,b,len(Apow)-1+shift)
        for j in range(len(Apow)):
            Apow[j]+=m1[j+shift]/c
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
    # The first two blocks are the global even and odd AP bases.
    # The final block contains the core-supported exponential monomials.
    indexing=[(i,j) for i in range(3) for j in range(N if i<2 else J)]
    G=arb_mat([[blocks[i,j][a,b] for j,b in indexing] for i,a in indexing])
    H=energy(rate,rate,N,M)
    P=arb_mat([[H[a+b0*N,b+b1*N] if b0<2 and b1<2 else
                (arb(1) if b0==b1==2 and a==b else arb(0))
                for b1,b in indexing] for b0,a in indexing])
    gap=1-r*r
    ap_tail=tail(rate,N,M,2+excess/gap)
    # e^{-a} times the omitted Taylor series increases in a.
    xmax=2*r*enclose(T)/d
    j=J+1
    assert xmax<j+1
    relative_tail=(-xmax).exp()*xmax**j/factorial(j)/(1-xmax/(j+1))
    core_tail=2*relative_tail/d*(2*r*enclose(T)/(1+r)).exp()*aa
    total=ap_tail+core_tail
    target=enclose(cap)-total.upper()
    print('rows',len(rows),'dimension',len(indexing),'AP tail',float(ap_tail),
          'core tail',float(core_tail), 'target',float(target),flush=True)
    assert target>0
    first=positive_pivots(G)
    second=positive_pivots(target*G-G*P*G)
    print('directed point',rate,T,delta,cap,'Gram',float(first),'test',float(second),flush=True)
    # The signed even correction in H dropped the constant coordinate
    # on the balanced subspace. For the uncentered mean, discard the
    # entire negative correction and include the radial constant term.
    mean=arb_mat([[means[i][j,0]/aa] for i,j in indexing])
    P_nonnegative=arb_mat([[arb(int(i==j)) if i<N and j<N else P[i,j]
                            for j in range(len(indexing))] for i in range(len(indexing))])
    mean_energy=(1+(mean.transpose()*P_nonnegative*mean)[0,0]+ap_tail/aa).upper()
    assert 0<mean_energy<enclose(Q("3.231"))
    occupancy=Q(1,10**9)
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
    # The largest reciprocal-root integral over a set of mass m is
    # at most 2 sqrt(m), by the substitution u = 1 - exp(-t).
    smallset=2*enclose(occupancy).sqrt()*(diag_origin+mean_energy)/ap_origin
    smallset+=enclose(occupancy)*(diag_regular+mean_energy)/ap_regular
    # Both raw diagonal factors vanish at a = 0. Their difference
    # has absolute value at most 2 a exp(a).
    diag_loss=4*r*enclose(T).sqrt()/d**2*(rate_exponent*enclose(T)).exp()
    rel_loss=enclose(occupancy)*diag_loss/core_floor
    assert rel_loss<1
    # Either the good row or the AP bad row dominates this universal floor.
    uniform=min(ap_floor,(1-rel_loss).lower()*min(core_floor,ap_floor))
    x_cap=enclose(T)
    reciprocal_cap=(1+arb.pi().sqrt())/uniform
    rem_tail=2*relative_tail/d*(rate_exponent*x_cap).exp()*reciprocal_cap
    total_upper=enclose(cap)/(1-rel_loss)+smallset+rem_tail
    assert total_upper<enclose(Q('.99956'))
    print('occupancy',occupancy,'unconditional width energy',
          occupancy*delta**2,'mean',float(mean_energy),
          'sparse loss',float(smallset),'row loss',float(rel_loss),
          'tail',float(rem_tail),'upper',float(total_upper),flush=True)



if __name__ == "__main__":
    matrix_check(
        rate=Q(19, 20), T=Q(4), delta=Q(1, 50),
        N=92, M=100, J=128, mesh=150,
        cap=Q(1997, 2000), prec=3900,
    )
