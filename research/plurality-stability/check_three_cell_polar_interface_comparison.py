from math import nextafter, inf
import numpy as np
from flint import arb, ctx
from sys import argv

ctx.prec=100
ROOT_CORR=arb(9)/10
BASE_SQUARED=ROOT_CORR**2
ANGLE=arb(524)/1000
LINEAR=arb(523)/1000
CORNER=1/(2*LINEAR)
L=70

def panel_edges():
    divisions=[(20,8000,22),(8000,18000,47),(18000,35000,81),(35000,L*1000,123)]
    edge=[divisions[0][0]]
    for lo,hi,h in divisions:
        edge.extend(range(lo+h,hi,h))
        edge.append(hi)
    return [arb(x)/1000 for x in edge]

def continuous_lower_factor(g):
    z=g.sqrt()
    return arb.pi().sqrt()*z.erf()/(2*z) + (-g).expm1()/(2*g)

def cross_upper_factor(k):
    q=LINEAR*k
    return (1 + q*(1-CORNER) - (1+q)*(-k/2).exp())/(q*q)+(1-CORNER)**2/2

def checked_center(x):
    middle=float(x.mid())
    if not np.isfinite(middle):
        raise ValueError("nonfinite center")
    lo=nextafter(middle,-inf)
    hi=nextafter(middle,inf)
    assert arb(lo)<=x and x<=arb(hi), (lo,x,hi)
    return middle

def build_blocks():
    edge=panel_edges()
    lo,hi=edge[:-1],edge[1:]
    sq=[x*x for x in lo]
    hi_sq=[x*x for x in hi]
    dv=[(z-x)/2 for x,z in zip(sq,hi_sq)]
    v=[-(-x).expm1() for x in dv]
    vs=[x.sqrt() for x in v]
    pre=[-(1+BASE_SQUARED)*z/4 for z in sq]
    n=len(lo)
    sa=np.zeros((n,n))
    sb=np.zeros((n,n))
    dbar=[arb(0) for _ in range(n)]
    for i,x in enumerate(lo):
        for j in range(i,n):
            y=lo[j]
            k=ROOT_CORR*x*y
            a=continuous_lower_factor(k*ANGLE**2/2)
            b=cross_upper_factor(k)
            diff=a-(-k).exp()*b
            assert diff>0
            wa=vs[i]*vs[j]*(pre[i]+pre[j]+k).exp()*a
            wb=vs[i]*vs[j]*(pre[i]+pre[j]).exp()*b
            sa[i,j]=sa[j,i]=checked_center(wa)
            sb[i,j]=sb[j,i]=checked_center(wb)
            f=y-ROOT_CORR*x
            dbar[i]+=v[j]*(-f*f/2).exp()*diff
            if j!=i:
                f=x-ROOT_CORR*y
                dbar[j]+=v[i]*(-f*f/2).exp()*diff
        if i%100==0: print("blocks",i,"of",n,flush=True)
    # This pointwise lower is also used to bound mixed finite/infinite HS tails.
    least=(1,None)
    for i,x in enumerate(lo):
        u=dbar[i]*(-BASE_SQUARED*dv[i]).exp()/min(x,arb(1))
        if float(u.mid())<least[0]: least=(float(u.mid()),i)
        assert u>arb(1)/2000
    print('minimum scaled finite row',least,lo[least[1]])
    factors=np.array([checked_center(1/x.sqrt()) for x in dbar])
    assert np.min(factors)>0.1 and np.max(factors)<50000
    ka=(factors[:,None]*sa)*factors[None,:]
    kb=(factors[:,None]*sb)*factors[None,:]
    assert np.max(ka)<3 and np.max(kb)<3
    assert all(arb(2)*y/5 < x for x,y in zip(lo,hi))
    def symmetrize(a):
        return np.triu(a) + np.triu(a,1).T
    return lo,hi,sq,hi_sq,dv,v,dbar,symmetrize(ka),symmetrize(kb)

def irange(lo,hi):
    return arb(lo).union(arb(hi))

def probe_boxes(blocks,r_left,r_right):
    lo,hi,sq,hi_sq,dv,v,dbar,ka,kb=blocks
    r=irange(r_left,r_right)
    s=1-r*r

    center_r=(r_left+r_right)/2
    center_s=1-center_r*center_r
    delta = (r_right-r_left)/2
    a_list=[]; b_list=[]; t2=arb(0); h2=arb(0)
    err_a2=arb(0); err_b2=arb(0)
    for x,y,Q,Qh,dd,vv,dr in zip(lo,hi,sq,hi_sq,dv,v,dbar):
        va=-(-center_s*dd).expm1()
        a=va*(((1-BASE_SQUARED)/4-center_s/2)*Q).exp()/(center_s*dr*vv).sqrt()
        b=(vv/(center_s*dr)).sqrt()*(-(1+BASE_SQUARED)*Q/4).exp()
        rr=r*r
        # The range variance bound gives the squared norm off the panel constants.
        t2 += vv*s/(4*dr)*(rr*Qh-(1+BASE_SQUARED)*Q/2).exp()*(-(-rr*dd).expm1())**2
        k_hi=(r*(arb(9)/1000)*y/s.sqrt()).expm1()+rr*(arb(9)/1000)**2/(2*s)
        b_upper=(vv/(s*dr)).sqrt()*(-(1+BASE_SQUARED)*Q/4).exp()
        h2+=b_upper*b_upper*k_hi*k_hi
        a_upper=-(-s*dd).expm1()*(((1-BASE_SQUARED)/4-s/2)*Q).exp()/(s*dr*vv).sqrt()
        # Derivative of (dmu_r/dnu)/sigma_r is r*(x^2-1/sigma_r^2)
        # times the same density. It is averaged over the panel.
        q_diff=abs(Q.union(Qh)-1/s).abs_upper()
        err_a2 += (a_upper*q_diff*r)**2
        err_b2 += (b_upper*r/s)**2
        a_list.append(a)
        b_list.append(b)
    def array_box(values,derivative2):
        middle=np.array([checked_center(x) for x in values])
        rad=arb(0)
        for x,m in zip(values,middle):
            v=x-arb(float(m))
            rad+=abs(v).abs_upper()**2
        return middle, (rad.sqrt()+delta*derivative2.sqrt()).upper()
    return array_box(a_list,err_a2),array_box(b_list,err_b2),t2.sqrt().upper(),h2.upper()


def scalar_float_upper(x):
    f=float(x.mid())
    f=nextafter(f, inf)
    assert arb(f)>=x
    return f


def check_scalars():
    pi=arb.pi()
    assert ANGLE > pi/6
    assert LINEAR > ((arb(3).sqrt()/2)+ANGLE/4)*ANGLE
    r_lo=arb(9)/10
    r_hi=arb(91)/100
    d_lo=1-r_hi*r_hi
    d_hi=1-r_lo*r_lo
    delta=arb(9)/1000
    assert d_lo.sqrt()/50 > arb(8)/1000
    assert d_hi.sqrt()/50 < delta
    assert 3*r_lo/(2*(2*pi*d_hi).sqrt())-r_hi*r_hi*delta/d_lo > arb(119)/100
    assert (arb(119)/100)*pi/(6*delta) > 69
    assert 2*((r_hi+r_hi*r_hi)*delta*delta/d_lo).expm1()/d_lo < arb(10)/1000
    assert 69-5-arb(10)/1000 > arb(6398)/100
    check_tails()

def check_tails():
    # The global normalized tail row is at least e^(r0^2*x^2/2)/2.
    # This scalar condition checks the sufficient row guards in the proof.
    assert ANGLE**2*ROOT_CORR/2 < (arb(36)/100)**2
    assert (-arb(4)/5*ROOT_CORR*L*(ROOT_CORR*L-1)).exp() < arb(1)/100
    assert (arb(3)/2)*L*(arb(99)/100)*(arb(9)/32)/(1+(arb(36)/100)*L) > arb(1)/2
    assert (1-BASE_SQUARED)**2/(2*(1+BASE_SQUARED)) > arb(99)/10000
    assert (1+BASE_SQUARED)/2 > arb(9)/10
    assert (arb.pi()/(arb(9)/10)).sqrt() < 2
    c=arb(99)/10000
    int_tail=(1+1/arb(L))**2 * (arb(L)/(2*c)+1/(4*c*c*L)) * (-c*L*L).exp()
    E2=2*(arb(3)/4)**2 * 10000 * 4 * int_tail
    assert E2 < arb(1)/10**12
    a2= (arb(38)/100)*(-(arb(76)/1000)*L*L).exp()/(arb(152)/1000)
    b2= (arb(12))*(-(arb(9)/10)*L*L).exp()/(arb(18)/10)
    h2= arb(48)*(-(arb(89)/100)*L*L).exp()/(arb(178)/100)
    assert a2<arb(1)/10**60 and b2<arb(1)/10**60 and h2<arb(1)/10**60
    assert (arb(91)/100)*(arb(9)/1000)/(arb(1719)/10000).sqrt() < arb(1)/40
    print("full operator HS tail below 1e-6 and probe norms below 1e-30", flush=True)

def validate_cholesky(matrix, upper, error):
    # Floating point only proposes a factor. Independently validate its residual.
    n=matrix.shape[0]
    assert np.max(np.abs(matrix))<10
    assert np.array_equal(matrix,matrix.T)
    level=upper-1e-4-1.01*scalar_float_upper(error)
    head = np.eye(n)*level-matrix
    fac=np.linalg.cholesky(head)
    assert np.max(np.abs(fac))<3
    err_mat=np.max(np.abs(head-fac@fac.T))
    # IEEE binary64 enclosure for two subtractions and each length-n dot.
    correction=arb(100*n**3)/2**52
    verified = arb(level) + n*arb(float(err_mat)) + correction + error
    assert verified < arb(197)/200
    return scalar_float_upper(verified)

def exact_float_vector_norm(a):
    s=arb(0)
    for x in a:
        u=arb(float(x))
        s+=u*u
    return s.sqrt().upper()


def try_band(blocks,low,high,target,verbose=True):
    (a,ae),(b,be),tmax,H2=probe_boxes(blocks,low,high)
    assert H2 < arb(14)/10000, H2
    KA,KB=blocks[-2:]
    n=len(a)
    A=exact_float_vector_norm(a)
    B=exact_float_vector_norm(b)
    assert A<1 and B<3
    A0=ae; B0=be
    max_coeff=(arb(3)/(1-arb(high)**2)-(arb(3)/2)*(arb(6398)/100))/4
    coeff=-float(max_coeff.abs_lower())+1e-12
    assert arb(coeff)>=max_coeff and -25<coeff<0
    worst=0.
    # Since the rank-quadratic coefficient is negative, discard its last diagonal,
    # leaving an affine family on t in [0,tmax]. The extrema suffice for PSD tests.
    for t in (0.,scalar_float_upper(tmax)):
        assert 0<=t<.03
        aa=np.r_[a,t]; bb=np.r_[b,0.]
        C=np.pad(KA+.5*KB,((0,1),(0,1)))
        C=C+coeff*np.outer(aa,aa)-.75*(np.outer(aa,bb)+np.outer(bb,aa))
        C[-1,-1]=0.
        P=np.pad(KA-KB,((0,1),(0,1)))
        P=P-2*np.outer(aa,aa)
        P[-1,-1]=0.
        An=(A*A+arb(float(t))*arb(float(t))).sqrt()
        vector_error1=arb(abs(coeff))*A0*(2*An+A0)+(arb(3)/2)*(A0*(B+B0)+B0*An)
        vector_error2=2*A0*(2*An+A0)
        worst=max(worst,validate_cholesky(C,target,vector_error1+arb(1)/10**9),
                  validate_cholesky(P,target,vector_error2+arb(1)/10**9))
    if verbose:
        print("band",low,high,"replayed finite",worst,"H2",H2,"a_err",ae,"a_perp",tmax,flush=True)
    return worst,H2

if __name__=="__main__":
    check_scalars()
    blocks=build_blocks()
    mode=argv[1] if len(argv)>1 else 'band'
    if mode=='single':
        try_band(blocks,arb(91)/100,arb(91)/100,.985)
    else:
        worst=0.
        for i in range(9000,9100):
            w,_=try_band(blocks,arb(i)/10000,arb(i+1)/10000,.985,i%10==0)
            worst=max(worst,w)
        assert arb(197)/200 + arb(2)/10**6 + (arb(3)/5)*(arb(15)/10000) < arb(986)/1000
        print("finite common upper",worst,flush=True)
        print("full PH5 upper < .986",flush=True)
