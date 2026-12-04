"""Directed Hessian check for DV6 on [197/250,4/5]."""
from math import comb, factorial
from fractions import Fraction
from flint import arb, arb_mat, ctx

from check_three_cell_first_tilt_quartic_obstruction import enclose


J, N = 12, 8
rates = (Fraction(197, 250), Fraction(4, 5))
# Squared cosine in the linearization at width 1/3.
qcos=[sum(Fraction(comb(n,k),2**n)*(1 if (2*k-n)%3==0 else Fraction(1,4))
          for k in range(n+1) if 2*k-n) for n in range(1,N+1)]


def moments(beta, left, right, order):
    e1=(-beta*left**2).exp()
    e2=(-beta*right**2).exp() if right is not None else arb(0)
    sqrt=beta.sqrt()
    f1=(sqrt*left).erfc()
    f2=(sqrt*right).erfc() if right is not None else arb(0)
    seq=[(arb.pi()/beta).sqrt()*(f1-f2),(e1-e2)/beta]
    for k in range(2,order+1):
        boundary=e1*left**(k-1)-(e2*right**(k-1) if right is not None else 0)
        seq.append(boundary/beta+arb(k-1)*seq[k-2]/(2*beta))
    return seq


def gram_integrals(rows,beta,order):
    out=[arb(0) for _ in range(order+1)]
    for left,right,val,near in rows:
        idx=int(not near)
        seq=moments(beta,left,right,order+idx)
        for k in range(order+1): out[k]+=seq[k+idx]/val
    return out


def denominator(r0,r1,steps=50,end=8):
    lo,hi=r0**2/(1-r0**2),r1**2/(1-r1**2)
    sh0,sh1=lo.sqrt(),hi.sqrt()
    eps=r1**(2*J+2)*(1+1/(1-r1**2))
    out=[]
    for i in range(steps*end):
        left,right=arb(i)/steps,arb(i+1)/steps
        near=i<steps
        if near:
            zero_harm=lo*left*(-hi*right**2).exp() # (1-exp(-x))/sqrt(t).
            power_index=1
        else:
            zero_harm=1-(-lo*left**2).exp()
            power_index=0
        half_angular=(arb.pi().sqrt()*sh0/2*(left if not near else 1)
                    *(-3*hi*right**2/4).exp()*(sh1*right/2).erfc())
        ang=sum(enclose(qcos[n-1])*(2*sh0)**n*(arb(1)+arb(n)/2).gamma()/factorial(n)
                *left**(n-power_index) for n in range(1,N+1))*(-hi*right**2).exp()
        bound=(zero_harm+half_angular+ang-eps).lower()
        out.append((left,right,bound,near))
    out.append((arb(end),None,(1-(-lo*end**2).exp()-eps).lower(),False))
    return out


def small_amplitude_row_check(rows, lo, hi):
    kappa_lo,kappa_hi=lo**2/(1-lo**2),hi**2/(1-hi**2)
    delta=enclose(Fraction(1,250))
    for left,right,row,near in rows:
        # Bound the Taylor coefficient of the local loss divided by w.
        index=int(near)
        right=right if right is not None else left
        x_low=kappa_lo*left**2
        arc=2*arb.pi()/3*(arb.pi()*kappa_hi).sqrt()*right**(1-index)*(-x_low).exp()
        loss=delta*arc
        for n in range(1,N+1):
            projection=sum(Fraction(comb(n,k),2**n)*abs(2*k-n) for k in range(n+1) if (2*k-n)%3!=0)
            triple=sum(Fraction(comb(n,k),2**n)*(2*k-n)**2 for k in range(n+1) if (2*k-n)%3==0)
            mult=delta*arb.pi()*enclose(projection)/2+delta**2*arb.pi()**2*enclose(triple)/3
            gain=(2*kappa_hi.sqrt())**n*(arb(1)+arb(n)/2).gamma()/factorial(n)*right**(n-index)*(-x_low).exp()
            loss+=mult*gain
        assert loss<enclose(Fraction(3,100))*row, (left,right,loss,row)


def angular_scale(r,n):
    d=1-r**2
    return (enclose(qcos[n-1])/(d*factorial(n))*(2*r/d)**n).sqrt()


def matrix_bound(lq,hq):
    lo,hi=enclose(lq),enclose(hq)
    mid=enclose((lq+hq)/2)
    row=denominator(lo,hi)
    small_amplitude_row_check(row,lo,hi)
    c=min(item[2] for item in row)
    assert c>enclose(Fraction(9,10)),c
    K=mid**2/(1-mid**2)
    moment=[gram_integrals(row,1+j*K,4*J) for j in range(3)]
    # Each row n stores (exponential index, real polynomial coefficients).
    F=[(0,[(2*k,hi**j*((-1)**k*comb(j,k))/factorial(k)) for k in range(j+1)])
       for j in range(1,J+1)]
    F.extend((1,[(n,angular_scale(mid,n))]) for n in range(1,N+1))
    mean_vec=[sum(c*moment[e][i] for i,c in p) for e,p in F]
    sq=arb(0)
    midpoint=arb_mat(J+N,J+N)
    for i,(e,p) in enumerate(F):
        for j,(g,q) in enumerate(F[:i+1]):
            v=sum(c*d*moment[e+g][u+w] for u,c in p for w,d in q)
            v-=mean_vec[i]*mean_vec[j]/moment[0][0]
            midpoint[i,j]=midpoint[j,i]=v.mid()
            sq+=(1 if i==j else 2)*v.rad()**2
    square=midpoint*midpoint
    fourth=square*square
    eighth=fourth*fourth
    norm=(eighth*eighth).trace()**(arb(1)/16)+sq.sqrt()
    # Angular derivative Hilbert-Schmidt on the frozen weighted row.
    # 1/w <= 1+1/sqrt(t), D0 >= c*w. Derivative = (A-B*t)*feature.
    kappa_lo=lo**2/(1-lo**2)
    beta=1+2*kappa_lo
    dsq=arb(0)
    for n in range(1,N+1):
        A=arb(n)/(2*lo)+(n+1)*hi/(1-hi**2)
        B=2*hi/(1-hi**2)**2
        for k,coef in enumerate((A*A,2*A*B,B*B)):
            u=arb(n+k)+1
            dsq+=angular_scale(hi,n)**2*coef*(u.gamma()/beta**u+(u-arb(1)/2).gamma()/beta**(u-arb(1)/2))/c
    step=(hi-lo)/2
    upper=(norm.sqrt()+step*dsq.sqrt())**2
    return c,norm,dsq.sqrt(),upper,(sum(m*m for m in mean_vec)/moment[0][0]**2).sqrt()

def tail_bound(x):
    E=(1+1/x)/(2*arb.pi()*(arb.pi()*x).sqrt())+(-x/4).exp()/(6*(arb.pi()*x).sqrt())
    return 6*E+(-x).exp()+(arb.pi()*x).sqrt()*(-3*x/4).exp()

def constants():
    lo,hi=map(enclose, rates)
    d=1-hi**2
    kappa_lo,kappa_hi=lo**2/(1-lo**2),hi**2/d
    eps=hi**(2*J+2)*(1+1/d)
    assert kappa_lo>enclose(Fraction(8,5)) and eps<enclose(Fraction(23,2000))
    gain=[Fraction(31,50),Fraction(23,50),Fraction(33,100),Fraction(23,100)]
    c1=(27-12*arb(3).sqrt())/arb.pi()**2
    assert c1>enclose(gain[0]) and 3*c1/4>enclose(gain[1])
    assert 5*c1/8-arb(3).sqrt()/32>enclose(gain[2])
    assert 35*c1/64-arb(3).sqrt()/16>enclose(gain[3])
    def odd_coeff(n,x):
        return (-x).exp()*(2*x.sqrt())**n*(arb(1)+arb(n)/2).gamma()/factorial(n)
    for first,last in [(1,3),(3,6)]:
        value=sum(enclose(c)*min(odd_coeff(n,arb(first)).lower(),odd_coeff(n,arb(last)).lower())
                  for n,c in zip([1,3,5,7],gain))
        assert value-eps>enclose(Fraction(3,20))
    assert enclose(gain[0])*arb.pi().sqrt()*arb(-1).exp()-eps>enclose(Fraction(3,20))
    assert enclose(gain[0])*(arb.pi()*kappa_lo).sqrt()*(-kappa_hi/1000).exp()-eps>enclose(Fraction(13,10))
    assert 1-tail_bound(arb(6))-eps>enclose(Fraction(31,50))
    assert 1-tail_bound(arb(16))-eps>enclose(Fraction(83,100))
    assert sum((arb(1)+arb(n)/2).gamma()/factorial(n)*arb(8)**n*arb(-16).exp() for n in range(1,N+1))<enclose(Fraction(1,50))
    # Norms of the uncentered derivative probes and pressure on the middle region.
    assert (hi**2/d+1/d)<enclose(Fraction(24,5))
    assert (hi**2/d+1/d*(2*hi/d/1000).expm1())*(arb(1)/1000).exp()<enclose(Fraction(9,5))
    center=enclose(Fraction(17,20)); t0=enclose(Fraction(1,10**5)); delta=enclose(Fraction(1,250))
    assert (enclose(Fraction(9,5)).sqrt()+center)**2/(enclose(Fraction(13,10))*t0)<400000
    assert ((enclose(Fraction(24,5))*arb(1).exp()).sqrt()+center)**2/(enclose(Fraction(3,20))/1000)<400000
    assert ((enclose(Fraction(24,5))*arb(4).exp()).sqrt()+center)**2/enclose(Fraction(3,20))<400000
    assert ((enclose(Fraction(24,5))*arb(10).exp()).sqrt()+center)**2/enclose(Fraction(31,50))<400000
    # Nonlinear moment remainder squared divided by the weighted global cost.
    assert arb.pi()**2/4/d*(2*hi/d)*enclose(Fraction(8,9)).exp()/enclose(Fraction(3,20))<10**6
    assert arb.pi()**2/4/d*sum(arb(n)*(2*hi/d)**n/factorial(n)*(arb(n)/(2*kappa_lo))**n*arb(-n).exp()
                              for n in range(1,N+1))/enclose(Fraction(3,20))<10**6
    # Unshifted tail Gram: radial part and angular trace.
    radius=arb(10).sqrt()
    I=moments(arb(1),radius,None,4*J+1)
    F=[[(2*k,hi**j*((-1)**k*comb(j,k))/factorial(k)) for k in range(j+1)] for j in range(1,J+1)]
    matrix=arb_mat(J,J)
    for i,p in enumerate(F):
        for j,q in enumerate(F[:i+1]):
            matrix[i,j]=matrix[j,i]=sum(c*d*I[k+l+1] for k,c in p for l,d in q)
    square=matrix*matrix; fourth=square*square; eighth=fourth*fourth
    radial=(eighth*eighth).trace()**(arb(1)/16)
    I=moments(1+2*kappa_lo,radius,None,2*N+1)
    angular=sum(angular_scale(hi,n)**2*I[2*n+1] for n in range(1,N+1))
    shifted=((radial+angular).sqrt()+center*arb(-5).exp())**2
    assert shifted<enclose(Fraction(41,200)),shifted
    # Combine the good, near-origin, middle, and tail parts.
    eta=enclose(Fraction(2,10**12))
    A=enclose(Fraction(17,20))/enclose(Fraction(97,100))
    B=(enclose(Fraction(9,5)).sqrt()+center)**2*2*t0.sqrt()/enclose(Fraction(13,10))
    C=400000*eta/delta**2
    E=(1/enclose(Fraction(83,100))-1)*enclose(Fraction(41,200))
    bound=((A+B+C+E).sqrt()+(10**6*eta).sqrt())**2
    assert bound<enclose(Fraction(199,200)),bound
    return radial,angular,shifted,bound

if __name__=="__main__":
    ctx.prec=160
    print("global constants", *constants(), flush=True)
    step=Fraction(1,2000)
    for i in range(int((rates[1]-rates[0])/step)):
        l=rates[0]+i*step
        items=matrix_bound(l,l+step)
        assert items[3]<enclose(Fraction(17,20)) and items[4]<enclose(Fraction(17,20)),items
        print(l,*items,flush=True)
