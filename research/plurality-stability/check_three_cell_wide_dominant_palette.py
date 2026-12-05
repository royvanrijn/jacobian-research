"""Directed whole-width chord for one-dominant circular palettes."""
from flint import arb, ctx, fmpq as Q
import numpy as np
import argparse
from math import comb, factorial
from check_three_cell_mixed_width_palette import angular_mean_upper, gaussian_cdf

RESIDUAL=Q(4,5)
RANK_COEF=Q(11,25)
CAP=Q(6,25)
AMPLITUDE=arb(1)
DECAY=arb(1)/2

def cosine_moments(degree):
    pi=arb.pi()
    coeff=[arb(0)]
    for j in range(1,degree+1):
        a,b,c = ((pi*arb(a*j)).sin() for a in (Q(1,3),1-2*PALETTE,PALETTE))
        coeff.append((3*a*a-(b+2*c)**2/3)/(pi*j)**2)
    return [sum(comb(m,j)*coeff[abs(m-2*j)] for j in range(m+1))/2**m
            for m in range(degree+1)]

def row_tail(radius,lo):
    dlo = 1-lo**2
    result = arb(0)
    for j in range(-24,17):
        z=arb(j)/8
        norm_lower=lo*radius+z*dlo.sqrt()
        if not norm_lower>0:
            continue
        a=(lo*radius*norm_lower/dlo).lower()
        next_cdf=gaussian_cdf(z+arb(1)/8) if j<16 else arb(1)
        mass=next_cdf-gaussian_cdf(z)
        value=arb(2)*(1-3*PALETTE)/3-arb(4)/3*angular_mean_upper(a)
        if value>0:
            result+=mass*value
    return result.lower()

def row_table(lo,count,delta):
    s=lo/(1-lo*lo).sqrt()
    moments=cosine_moments(130)
    coef=[max(q.lower(),arb(0))*s*arb(2).sqrt()**n
          *(arb(1)+arb(n)/2).gamma()/factorial(n)
          for n,q in enumerate(moments) if n]
    table=[]
    for i in range(count):
        left,right=s*arb(i*delta),s*arb((i+1)*delta)
        left_power,right_power=(-left*left/2).exp(),(-right*right/2).exp()
        bound=arb(0)
        for weight in coef:
            bound+=weight*min(left_power.lower(),right_power.lower())
            left_power*=left
            right_power*=right
        table.append(bound.lower())
    return table,row_tail(arb(count*delta),lo)

def density(x):
    p,q=1-2*PALETTE,PALETTE
    def overlap(u,v):
        return min(u,v,max(0,(u+v-x)/2))+max(0,(u+v+x-2)/2)
    return overlap(p,p)+overlap(q,q)-2*overlap(p,q)

def mixture(pieces):
    pi=arb.pi()
    d=1-3*PALETTE
    raw=[d,2*PALETTE,4*PALETTE,1-PALETTE]
    knots=sorted({Q(0),Q(1,2)} | {min(x,1-x) for x in raw})
    zeros=[]
    for l,u in zip(knots,knots[1:]):
        v0,v1=(density(x)-density(1-x) for x in (l,u))
        if v0*v1<0:
            zeros.append(l+(u-l)*v0/(v0-v1))
    knots=sorted(set(knots+zeros))
    ans=[]
    for a,b in zip(knots,knots[1:]):
        scale=pieces
        for j in range(scale):
            l,u=a+(b-a)*j/scale,a+(b-a)*(j+1)/scale
            left,right=pi*l,pi*u
            c0,c1=left.cos(),right.cos() if u < Q(1,2) else arb(0)
            int_cos=(right.sin()-left.sin())/pi
            int_x_cos=(u*right.sin()-l*left.sin())/pi+(c1-c0)/(pi*pi)
            for odd in (0,1):
                sign=1 if odd==0 else -1
                v0,v1=[density(x)+sign*density(1-x) for x in (l,u)]
                m=(v0+v1)*(u-l)/2
                if m==0:
                    assert v0==v1==0
                    continue
                slope=(v1-v0)/(u-l)
                intercept=v0-l*slope
                f=intercept*int_cos+slope*int_x_cos
                if m>0:
                    assert min(v0,v1)>=0
                    w0=(f-m*c1)/(c0-c1)
                    w1=m-w0
                    assert w0>0 and w1>0
                    wanted=[(w0,c0),(w1,c1)]
                else:
                    assert odd and max(v0,v1)<=0
                    wanted=[(arb(m),f/m)]
                for weight,c in wanted:
                    ans.extend(((weight/2,c),(weight*sign/2,-c)))
    assert sum(w.abs_upper() for w,c in ans) < ANGMASS
    return ans

def part_mom(l,u,theta,multiply_radius):
    left,right=arb(l),arb(u)
    f,g=(-theta*left*left/2).exp(),(-theta*right*right/2).exp()
    g0=(arb.pi()/(2*theta)).sqrt()*((left*(theta/2).sqrt()).erfc()-(right*(theta/2).sqrt()).erfc())
    g1=(f-g)/theta
    g2=(g0+left*f-right*g)/theta
    g3=(2*g1+left*left*f-right*right*g)/theta
    return (g1,g2,g3) if multiply_radius else (g0,g1,g2)

def check_operator(low,high):
    ctx.prec=120
    lo,hi=arb(low),arb(high)
    assert 0<lo and lo<hi and hi<1
    r=hi
    dlo=1-hi*hi
    alpha=hi*hi/(2*dlo)
    tau=hi/(1+hi)
    sigma_lo=sigma_hi=2*alpha+tau
    theta=1-2*tau
    assert theta>0
    delta=Q(1,100)
    L=21
    panels=int(L/delta)
    core=int(4/delta)
    assert panels*delta==L and core*delta==4
    table,tail_d=row_table(lo,2*core,delta/2)
    for i,m in enumerate(table):
        rad=i*delta/2
        assert DENS*(1+rad)*m>1
    assert DENS*tail_d>1
    sup_density=DENS*(1+1/(arb(1).exp()*theta).sqrt())
    row,edges,mass=[],[],[]
    weights=[arb(0) for _ in range(panels+1)]
    for i in range(panels):
        lo,hi=i*delta,(i+1)*delta
        if i<core:
            mid=(lo+hi)/2
            m0,m1,m2=part_mom(lo,mid,theta,False)
            n0,n1,n2=part_mom(mid,hi,theta,False)
            mu=m0/table[2*i]+n0/table[2*i+1]
            first=m1/table[2*i]+n1/table[2*i+1]
            second=m2/table[2*i]+n2/table[2*i+1]
        else:
            mu,first,second=(x/tail_d for x in part_mom(lo,hi,theta,True))
        mass.append(mu)
        weights[i] += (hi*hi*mu-2*hi*first+second)/(delta*delta)
        weights[i+1] += (lo*lo*mu-2*lo*first+second)/(delta*delta)
        edges.append(((lo+hi)*first-lo*hi*mu-second)/(delta*delta))

    nodes=[arb(j)*delta for j in range(panels+1)]
    raw=[x.sqrt() for x in weights]
    gd,gl=[arb(1)],[]
    for i,e in enumerate(edges):
        gl.append(e/(raw[i]*raw[i+1]*gd[i]))
        gd.append((1-gl[-1]*gl[-1]).sqrt())

    def transformed(values):
        b_hat=[s*v for s,v in zip(raw,values,strict=True)]
        box=[gd[i]*b_hat[i]+(gl[i]*b_hat[i+1] if i<panels else 0)
             for i in range(panels+1)]
        b=np.array([float(w) for w in box])
        error=sum((v-arb(float(w))).abs_upper()**2 for v,w in zip(box,b,strict=True)).sqrt()
        return b,error

    x2=[x*x for x in nodes]
    bphys=[(-tau*s/2).exp() for s in x2]
    b,b_round=transformed(bphys)
    qphys=[bi*(-s/2).exp() for bi,s in zip(bphys,x2,strict=True)]
    psi,psi_round=transformed(qphys)
    nodal_error=arb(delta)**2/8*sum(mass).sqrt()
    tail_mass=(-arb(L*L)/2).exp()/tail_d
    b_error=b_round+tau*nodal_error+tail_mass.sqrt()
    psi_error=psi_round+(tau+1)*nodal_error+tail_mass.sqrt()

    # Tail is analyzed in the unitarily equivalent unrescaled measure.
    a=2*alpha+arb(1)/2
    q=a-sigma_lo*sigma_lo/a
    integral=(-q*L*L).exp()*((1+L*L)/(2*q*L)+1/q+1/(4*q*q*L))
    C=(arb.pi()/a).sqrt()+1/a
    kernel_tail=(2*(DENS*arb(ANGMASS)*2/(3*dlo))**2*C*integral).sqrt()
    gaussian_difference=((4*delta+(2*arb.pi()/sigma_lo).sqrt())*sup_density*sum(mass)).sqrt()
    kernel_interpolation=(arb(ANGMASS)*arb(8)/5*sigma_hi/dlo)*arb(delta)**2/8*gaussian_difference
    print("operator tail",kernel_tail,"interpolation",kernel_interpolation,flush=True)

    entries=[(w*2/(3*dlo),r/(1+r)-tau-(1-c)*r/(1-r*r))
             for w,c in mixture(12)]
    size=panels+1
    gaussian_gap=[(-(alpha+tau/2)*s).exp() for s in x2]
    kcenter=np.empty((size,size))
    round_sq=arb(0)
    previous=None
    for i in range(size-1,-1,-1):
        radius=nodes[i]
        vals=[]
        step_exp=[(k*radius*delta).exp() for w,k in entries]
        powers=[w*(k*x2[i]).exp() for w,k in entries]
        for j in range(i,size):
            vals.append(sum(powers)*raw[i]*raw[j]*gaussian_gap[j-i])
            powers=[x*y for x,y in zip(powers,step_exp,strict=True)]
        for j in range(i,size):
            k1 = gd[i]*(gd[j]*vals[j-i]+(gl[j]*vals[j+1-i] if j<panels else 0))
            if i<panels:
                mixed=vals[1] if j==i else previous[j-i-1]
                k1 += gl[i]*(gd[j]*mixed+(gl[j]*previous[j-i] if j<panels else 0))
            val=float(k1)
            kcenter[i,j]=kcenter[j,i]=val
            round_sq+=(1 if i==j else 2)*(k1-arb(val)).abs_upper()**2
        previous=vals

    corrected=kcenter-float(RANK_COEF)*np.outer(psi,psi)
    bnorm2=b@b
    col=corrected@b
    gauge=col/bnorm2-(b@col)/(2*bnorm2*bnorm2)*b
    sym=corrected-np.outer(b,gauge)-np.outer(gauge,b)
    sym=(sym+sym.T)/2
    assert all(np.max(np.abs(w))<10 for w in (kcenter,b,psi,gauge,sym))
    gauge_norm=sum(arb(float(w))**2 for w in gauge).sqrt()
    psi_norm=sum(arb(float(w))**2 for w in psi).sqrt()
    eps=arb(2)**(-52)
    radius_error=(kernel_tail+kernel_interpolation+round_sq.sqrt()+2*gauge_norm*b_error
                  +RANK_COEF*psi_error*(2*psi_norm+psi_error)+arb(4000*size)*eps)
    print("full operator correction",radius_error, "gauge norm",gauge_norm, flush=True)
    level=float(arb(RESIDUAL)-radius_error.upper()-arb("0.0007"))
    head=level*np.eye(size)-sym
    try:
        factor=np.linalg.cholesky(head)
    except np.linalg.LinAlgError:
        from scipy.linalg import eigh
        print("diagnostic numerical upper eigenvalue",eigh(sym,subset_by_index=(size-1,size-1),eigvals_only=True),
              "test level",level,flush=True)
        raise
    assert np.max(np.abs(factor))<3
    error=np.max(np.abs(head-factor@factor.T))
    certified=arb(level)+size*arb(float(error))+arb(100*size**3)*eps+radius_error
    assert certified<RESIDUAL,certified
    print("Certified weighted operator",certified,flush=True)


def check_modal(low):
    ctx.prec=120
    lo=arb(low)
    table,tail_d=row_table(lo,800,Q(1,200))
    rcap=4
    panels=800
    mass,low_f,high_f,low_row=[],[],[],[]
    for i in range(panels):
        left,right = arb(i)/200,arb(i+1)/200
        mass.append(((-left*left/2).exp()-(-right*right/2).exp()).upper())
        low_f.append((AMPLITUDE*(-DECAY*right*right).exp()).lower())
        high_f.append((AMPLITUDE*(-DECAY*left*left).exp()).upper())
        lower = (left*table[i]).lower()
        low_row.append(lower)
        if i >= 60:
            assert 2*Q(1,100)*(AMPLITUDE-low_f[-1]) < CAP*lower, (i,lower)
    # First 0<=R<=.3 uses the explicit linear coefficient directly.
    radius=arb(3)/10
    linear=min(table[:60])
    assert 2*Q(1,100)*AMPLITUDE*DECAY*radius < CAP*linear

    tail_mass=(-arb(rcap*rcap)/2).exp().upper()
    assert 2*Q(1,100)*AMPLITUDE < CAP*tail_d
    mass.append(tail_mass)
    low_f.append(arb(0))
    high_f.append((AMPLITUDE*(-arb(DECAY)*rcap*rcap).exp()).upper())
    low_row.append(tail_d)
    # Median price bounds the numerator absolutely for all labels.

    w=np.array([float(i) for i in mass])
    a=np.array([float(i) for i in low_f])
    b=np.array([float(i) for i in high_f])
    r=np.array([float(i) for i in low_row])
    midf=(a+b)/2
    worst=arb(0)
    price_rows=[]
    for sign in (-1,1):
        panels_to_check=[(Q(j,100),Q(j+1,100),0) for j in range(1,50)]
        while panels_to_check:
            left,right,depth=panels_to_check.pop()
            mid=(left+right)/2
            # Propose one price, using the convex derivative in the middle.
            # None of the NumPy calculations is used in the verification.
            pmin,pmax=0.,float(AMPLITUDE)
            for _ in range(29):
                p=(pmin+pmax)/2
                t=float(mid)*sign*(midf-p)
                deriv=sign*(w[t < -float(CAP)*r].sum()-2*w[2*t>float(CAP)*r].sum())
                if deriv < 0:
                    pmin=p
                else:
                    pmax=p
            price=Q(round(2**20*(pmin+pmax)/2),2**20)

            fa,fb=(low_f,high_f) if sign>0 else (high_f,low_f)
            passed=True
            maxratio=arb(0)
            for edge in (left,right):
                total=arb(0)
                for mass_i, fa_i, fb_i, low_d in zip(mass,fa,fb,low_row,strict=True):
                    n=(-edge*sign*(fa_i-price)-CAP*low_d).upper()
                    p=(2*edge*sign*(fb_i-price)-CAP*low_d).upper()
                    total+=mass_i*max(arb(0),n,p)
                # Tangent to lambda^2 at the midpoint. The positive-part
                # integral with one price is convex in lambda.
                target=arb(2*mid*edge-mid*mid)
                passed = passed and bool(total<target)
                maxratio=max(maxratio,(total/target).upper())
            if passed:
                worst=max(worst,maxratio)
                price_rows.append([sign,str(left),str(right),int(price*2**20)])
            else:
                assert depth<8,(sign,left,right,price,maxratio)
                panels_to_check.extend([(left,mid,depth+1),(mid,right,depth+1)])
    print("Modal directional cap",CAP,"worst interval ratio",worst,"cases",len(price_rows))



def check_curvature():
    global PALETTE
    ctx.prec=120
    pi=arb.pi()
    c,j,b,k=map(Q,("934/1000","849/1000","185/1000","489/1000"))
    for i in range(1800,2200):
        m=arb(Q(i,10000)).union(arb(Q(i+1,10000)))
        p=1-2*m;d=1-3*m
        ap,bp,cp,dp=((pi*z).cos() for z in (2*p,2*m,1-m,d))
        assert -c<ap<0 and b<bp and -j<cp<0 and 0<dp<k, (i,ap,bp,cp,dp)
        assert 8*ap+2*bp-cp+9*dp > -3, (i,8*ap+2*bp-cp+9*dp)
    s=arb(Q(22,25))/(1-arb(Q(22,25))**2).sqrt()
    u=arb(Q(9,10))/(1-arb(Q(9,10))**2).sqrt()
    tab=[]
    for palette in (Q(9,50),Q(11,50)):
        PALETTE=palette
        tab.append(row_table(arb(".88"),800,Q(1,200)))
    ray=(pi/2).sqrt()
    sq2=arb(2).sqrt()
    def g(a,x):
        return (-arb(1-a*a)*x*x/2).exp()
    def err(eta,theta):
        # These are upper bounds for the exact rows divided by eta.
        kuo=3*g(0,eta)+8*c*(g(c,eta)-g(0,theta))+j*g(j,eta)*(arb(j)*theta/sq2).erf()
        dto=6*k*g(k,eta)*(-arb(k)*theta/sq2).erfc()+Q(10,3)*c*g(c,eta)*(arb(c)*eta/sq2).erfc()-Q(8,3)*b*g(b,theta)*(-arb(b)*eta/sq2).erfc()
        return ray*kuo,ray*dto
    val=arb(0); loc=None
    for i in range(800):
        eta=s*i/200; theta=u*(i+1)/200
        a,z=err(eta,theta)
        den=min(tab[0][0][i],tab[1][0][i])
        new=(u*(a+arb(Q(3,2))*z)/den).upper()
        if new>val:val=new;loc=i
    eta=s*4
    for a in (Q(0),b,c,j,k):
        assert eta*eta*(1-arb(a*a))>1
    # Replace eta*exp factors by their maxima at the left endpoint.
    tail_k=(3*g(0,eta)+8*c*g(c,eta)+j*g(j,eta))*eta*ray
    tail_d=(12*k*g(k,eta)+Q(10,3)*c*g(c,eta))*eta*ray
    tail=((tail_k+Q(3,2)*tail_d)/min(tab[0][1],tab[1][1])).upper()
    print('core row ratio',val,'max cell',loc,'exterior ratio',tail)
    assert val<230 and tail<230
    print('wide interval sharp chord charge',Q(230,8)*Q(1,25)**2)


WIDTH_CASES=(
    (Q(9,50),Q(41,200),Q(3,5),Q(9,250)),
    (Q(11,50),Q(29,100),Q(7,20),Q(97,1500)),
)

def check_width(index):
    global PALETTE,CAP,RANK_COEF,RESIDUAL,ANGMASS,DENS
    PALETTE,CAP,RANK_COEF,required=WIDTH_CASES[index]
    RESIDUAL=Q(4,5)
    ANGMASS=2*(1-3*PALETTE)**2+Q(1,1000)
    DENS=8
    print("amplitude endpoint", PALETTE, flush=True)
    check_operator(".88",".90")
    check_modal(".88")
    reserve=1-RESIDUAL-RANK_COEF*(Q(4,3)*CAP)
    assert reserve==required
    print("relative reserve",reserve,flush=True)

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part",choices=("all","left","right","curvature"),default="all")
    args=parser.parse_args()
    if args.part in ("all","left"):
        check_width(0)
    if args.part in ("all","right"):
        check_width(1)
    if args.part in ("all","curvature"):
        check_curvature()
        charge=Q(230,8)*Q(1,25)**2
        reserve=min(row[-1] for row in WIDTH_CASES)-Q(2,3)*charge
        assert reserve==Q(2,375)
        print("whole amplitude chord reserve",reserve,flush=True)
