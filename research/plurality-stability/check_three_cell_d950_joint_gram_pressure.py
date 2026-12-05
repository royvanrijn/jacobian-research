from fractions import Fraction as Q
from pathlib import Path
import json
from math import comb,factorial
from flint import arb,arb_mat,arb_poly,ctx
import numpy as np
from bisect import bisect_right
from check_three_cell_sharp_angular_diagonal import sharp_gram,sharp_rows
from check_three_cell_weighted_dv6_local_basin import moments,tail_bound as diag_tail
from check_three_cell_radial_angular_prices import enclose,positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector
ctx.prec=640
one,zero=arb(1),arb(0)
pi=arb.pi()
from sys import argv, executable
from subprocess import run
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
SLABS = (
    (".88", ".881", "1/200", "250"),
    (".881", ".882", "1/200", "250"),
    (".882", ".883", "1/200", "250"),
    (".883", ".884", "1/200", "250"),
    (".884", ".885", "1/200", "250"),
    (".885", ".8875", "1/200", "200"),
    (".8875", ".89", "1/200", "200"),
    (".89", ".8925", "7/1000", "200"),
    (".8925", ".895", "7/1000", "200"),
    (".895", ".896", "1/100", "250"),
    (".896", ".897", "1/100", "250"),
    (".897", ".898", "1/100", "250"),
    (".898", ".899", "1/100", "250"),
    (".899", ".90", "1/100", "250"),
)


def replay_slab(slab):
    print("joint Gram pressure slab", *slab, flush=True)
    run([executable, "-B", __file__, *slab], check=True)


if len(argv) == 1:
    assert Q(SLABS[0][0]) == Q(".88") and Q(SLABS[-1][1]) == Q(".90")
    assert all(Q(a[1]) == Q(b[0]) for a,b in zip(SLABS,SLABS[1:]))
    for lower, upper, requested_radius, _ in SLABS:
        lo, hi, cap = map(Q, (lower, upper, requested_radius))
        assert lo < hi and cap >= Q(1, 200)
        assert hi <= Q(".89") or (lo >= Q(".89") and cap >= Q(7, 1000))
        assert hi <= Q(".895") or (lo >= Q(".895") and cap >= Q(1, 100))
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(replay_slab, SLABS))
    raise SystemExit(0)

assert len(argv) == 5
qlo,qhi=map(Q,argv[1:3])
assert Q(".88") <= qlo <= qhi <= Q(".90")
rl,rh=map(enclose,(qlo,qhi));r=rl.union(rh)
dl,dh=1-rh**2,1-rl**2
K=r**2;kl,kh=rl**2,rh**2
reference=Q(".95")
base_l,base_h=Q(".88"),Q(".90")
N=56;M=20;ND=56;WID=288
small=enclose(Q(".035"))
radius=enclose(Q(argv[3]))
density=int(argv[4])
assert radius > 0 and density > 0
directory=Path(__file__).resolve().parent
dat=json.loads((directory/"three_cell_d950_joint_gram_pressure.json").read_text())
ref=json.loads(Path("research/plurality-stability/three_cell_radial_angular_d950_wide.json").read_text())["wide"]
assert len(ref["probes"])==2 and all(len(p)==80 and all(type(q) is int for q in p) for p in ref["probes"])
rows=sharp_rows(base_l,fine=True)
row_lower=[a for a,*_ in rows]
assert rows[1][2]>rows[0][2]*enclose(rows[0][1]).sqrt()
assert all(b[2]>a[2] for a,b in zip(rows[1:],rows[2:]))
J=ref["degree"]
Th=[[enclose(Q(str(v))) for v in row] for row in dat["metadata"]["theta"]]
Th[1][0]=Th[0][1]
theta_weight=arb_mat(Th)
positive_pivots(theta_weight)
c=enclose(Q(str(dat["metadata"]["shells"][0]))+Q(1,10**7))
gram,tail_cap=sharp_gram(rows,base_h,J)
vectors=[probe_vector(v,J,base_h,reference) for v in ref["probes"]]
V=arb_mat([[v[j,0] for v in vectors] for j in range(J)])
metric=arb_mat([[int(i==j) for j in range(J)] for i in range(J)])-V*theta_weight*V.transpose()
finite=c-enclose(Q(7,10**7))
print("radial pivots",positive_pivots(gram),
      positive_pivots(finite*gram-gram*metric*gram),flush=True)
assert finite+tail_cap<c<1
phi=[]
for direction in ref["probes"]:
    phi.append(arb_poly([sum(arb(direction[j-1])/2**24*enclose(reference)**j*(-1)**k*comb(j,k)/factorial(k)
                             for j in range(max(1,k),len(direction)+1)) for k in range(len(direction)+1)]))
scale=enclose(Q(21,25))
gamma=[[scale*enclose(Q(v)) for v in row] for row in dat["price"]]
xi=list(map(lambda z:scale*enclose(Q(z)),dat["intercept"]))
S=cutden=dat["cut_denominator"]
cuts=dat["cuts"];steps=[[scale*arb(v)/dat["step_denominator"] for v in row] for row in dat["steps"]]
eta=enclose(Q(dat["eta"]))
core=dat["core"];tail=dat["tail"]
assert cuts[0]==0 and cuts[-1]==8*S
assert all(type(x) is int for x in cuts) and all(a<b for a,b in zip(cuts,cuts[1:]))
assert len(dat["steps"])==len(cuts)-1
assert all(len(row)==2 and all(type(x) is int for x in row) for row in dat["steps"])
assert 0<eta<1 and all(x in cuts for x in core) and tail in cuts
assert 1<=dat["weighted_degrees"]<=len(core)
f=lambda n,m:arb(comb(n,(n-m)//2))*arb(2)**(1-n) if m<=n and not (n-m)%2 else zero
freq=[(arb(m)/3).cos_pi() for m in range(1,M+1)]
h2=[-m*pi*(arb(m)/3).sin_pi()/2 for m in range(1,M+1)]
h3=[(m*pi)**2/(6*arb(3).sqrt()) for m in range(1,M+1)]
fac=[arb(2)**n*(1+arb(n)/2).gamma()/factorial(n) for n in range(1,N+1)]
P=[[f(n,m) for m in range(1,max(M,ND)+1)] for n in range(1,N+1)]
# Whole polar degrees may be discarded, but individual harmonics in a
# retained degree can have either sign. Taylor at balance gives
# |sum_i (a_m(b)^2-a_m(p_i)^2)| <= sum_i |p_i-b|^2.
def peaked_gaussian_monomial(power):
    if power == 0:
        return one
    center=arb(power)/2
    return (center**center*(-center).exp()).upper()


omitted_angular=arb(sum(
    fac[n-1]*max(peaked_gaussian_monomial(n),
                 (rh*peaked_gaussian_monomial(n-1)).upper())
    *sum(f(n,m) for m in range(ND+1,n+1))
    for n in range(ND+1,N+1)
)).upper()
assert omitted_angular < enclose(Q(1,10**11))
print("omitted normalized angular coefficient",omitted_angular,flush=True)
const=theta_weight-arb_mat(2,2,[(gamma[i][j]+gamma[j][i])/2 for i in range(2) for j in range(2)])
means=[];inw=[];outw=[]
for n in range(1,N+1):
    alpha=1+arb(n)/2
    survival=[(arb(u)/S)**2 for u in cuts]
    survival=[x.gamma_upper(alpha,1) for x in survival]
    vals=[a-b for a,b in zip(survival,survival[1:])]
    z=[sum(m*row[k] for m,row in zip(vals,steps)) for k in range(2)]
    means.append(z)
    bn0=arb(2)**n*alpha.gamma()**2/factorial(n)
    gp=lambda x:(1-x*x)*x**n
    rn=(arb(n)/(n+2)).sqrt()
    bb=max(gp(rl).upper(),gp(rh).upper())
    if not (rn<rl or rn>rh):bb=max(bb,gp(rn).upper())
    bn=(bb*bn0).upper()
    size=sum(p*dm*dm for p,dm in zip(P[n-1],freq))
    if n<=dat["weighted_degrees"]:
        charge=(1-survival[cuts.index(core[n-1])])*(1/eta-1)
        power=survival[cuts.index(max(tail,core[n-1]))];assert power>charge
        wi,wo=1-eta,-charge/(power-charge)
    else:wi=wo=zero
    inw.append(wi);outw.append(wo)
    for i in range(2):
        for j in range(2):
            B=sum(m*row[i]*row[j]*(1-wi if uh<=core[n-1] else 1-wo if ul>=tail else 1)
                  for ul,uh,m,row in zip(cuts[:-1],cuts[1:],vals,steps))-z[i]*z[j]
            const[i,j]+=bn*size*B
white=arb_mat([[enclose(Q(value)) for value in row] for row in
               (("3.3114102",".8776589"),(".8776589","1.1891802"))])
positive_pivots(white)
assert sum(white[i,j]**2 for i in range(2) for j in range(2)) < 15
const=white*const*white.transpose()
schedule={Q(j*j,S*S):i for i,j in enumerate(cuts)}
ends=sorted({Q(i*i,density*density) for i in range(8*density+1)}|{a/dx for a,*_ in rows
            for dx in (1-qlo*qlo,1-qhi*qhi) if a/dx<64}|set(schedule)|{Q(1)})
assert ends[0]==0 and ends[-1]==64
Z=[arb(j)/WID-one/3 for j in range(WID+1)]
ZZ=[x*x for x in Z]
AA=[[(m*pi*j/WID).sin()/(m*pi) for j in range(WID+1)] for m in range(1,ND+1)]
H=[[v-q[WID//3] for v in q] for q in AA[:M]]
V=[[v*v for v in q] for q in H]
D0=[[q[WID//3]**2-v*v+2*q[WID//3]*(arb(m)/3).cos_pi()*z for v,z in zip(q,Z)]
      for m,q in enumerate(AA,1)]
Mdiag=arb_mat(1+M+ND,WID+1,[*ZZ,*[a for q in V for a in q],*[a for q in D0 for a in q]])
Mresp=arb_mat(1+M,WID+1,[*Z,*[a for q in H for a in q]])
mind=(small-arb(3).sqrt()/WID).lower()
I,J,Kw=np.asarray([(i,j,WID-i-j) for i in range(WID//3+1) for j in range(i,(WID-i)//2+1)
                  if not arb(sum((k-WID//3)**2 for k in (i,j,WID-i-j)))/WID**2 < mind*mind],dtype=int).T
up=lambda x:np.nextafter(x,np.inf)
dn=lambda x:np.nextafter(x,-np.inf)
def abu(x):
    y=float(up(float(x.upper())));assert arb(y)>=x.upper();return y
def abd(x):
    y=float(dn(float(x.lower())));assert arb(y)<=x.lower();return y
def sqrt_up(a):
    s=up(np.sqrt(np.maximum(a,np.finfo(float).tiny)))
    while np.any(dn(s*s)<a):s=up(s)
    return s
def bounded_phi(a,b,p):
    mid=(a+b)/2;ra=(b-a)/2
    return p(arb_poly([mid,one]))((-ra).union(ra))
def functions(coefficients):
    poly=arb_poly(coefficients)
    slope=poly.derivative()-arb_poly([zero,2])*poly
    near=arb_poly(coefficients[1:])
    n_slope=near.derivative()-arb_poly([zero,2])*near
    return ((poly,slope),(near,n_slope))
diag_funs=[functions([zero]+[a*p[m] for a,p in zip(fac,P)]) for m in range(ND)]
@lru_cache(maxsize=1)
def schedules(idx):
    weights=[inw[n] if cuts[idx+1]<=core[n] else outw[n]
             if cuts[idx]>=max(tail,core[n]) else zero for n in range(N)]
    wg=[[zero]+[a*p[m]*w for a,p,w in zip(fac,P,weights)] for m in range(M)]
    ph=[[[zero]+[-2*freq[m]*a*p[m]*((1-w)*steps[idx][j]-mu[j])
             for a,p,w,mu in zip(fac,P,weights,means)] for m in range(M)] for j in range(2)]
    wt=functions([sum(x*d*d for x,d in zip(row,freq)) for row in zip(*wg)])
    tangent=[functions([sum(x*d for x,d in zip(row,freq)) for row in zip(*pp)]) for pp in ph]
    return [functions(row) for row in wg],wt,tangent,[[functions(row) for row in pp] for pp in ph]
def evaluate(polys,a,b,near=False):
    poly,derivative=polys[near]
    mid=(a+b)/2
    x=a.union(b)
    value=(-mid*mid).exp()*poly(mid)
    derivative_range=(-x*x).exp()*derivative(x)
    return (value+(x-mid)*derivative_range)*(r if near else one)
def phase_data(a,b,idx):
    wa,wb=rl*a,rh*b
    wg,wt,tangent,ph=schedules(idx)
    near=b<=1
    w=[evaluate(fn,wa,wb,near) for fn in wg]
    di=[evaluate(fn,wa,wb,near) for fn in diag_funs]
    ang=[[evaluate(fn,wa,wb) for fn in ff] for ff in ph]
    return w,di,ang,evaluate(wt,wa,wb,near),[evaluate(fn,wa,wb) for fn in tangent],wa*wa,wb*wb

def row_at(left,right,a,b):
    # The monotone step row is a function of physical t=d u^2.
    tlo,thi=(1-qhi*qhi)*left,(1-qlo*qlo)*right
    lo_row=rows[bisect_right(row_lower,tlo)-1]
    hi_row=rows[bisect_right(row_lower,thi)-1]
    va,vb=min(a.lower(),one),min(b.upper(),one)
    if lo_row[3]:
        low=lo_row[2]*dl.sqrt()*(one if b<=1 else a)
    else:
        low=lo_row[2]/vb
    if hi_row[3]:
        high=hi_row[2]*dh.sqrt()*(one if b<=1 else b)
    else:
        if va>0:high=hi_row[2]/va
        else:high=hi_row[2]/(enclose(hi_row[0])/dh).sqrt()
    return low.lower().union(high.upper())
def norm2(x):
    return sum(a*a for a in x).nonnegative_part().sqrt()


def mat_slope(markov,a,b,c,det,ref):
    # W = theta I + ref - k S is PSD and det W >= k^2 det S.
    # Increase the two diagonal entries of kS-ref before taking the root.
    s0=(markov*a-ref[0,0]).upper()
    s1=(markov*b-ref[1,1]).upper()
    off=abs(markov*c-ref[0,1]).upper()
    return ((s0+s1+((s0-s1)**2+4*off*off+4*markov**2*det**2).sqrt())/2).upper()


def chi_upper(c,y,norm):
    if norm.is_zero():
        return zero
    x=(c*y/norm.upper()).lower()
    if x>=1:
        return zero
    if x<=1/2:
        return one
    return (4*x*(1-x)).upper()


def combine(a,b):
    return white*arb_mat([[a],[b]])


def panel(a,b,idx,row):
    w,di,ang,W2,linear_angle,xa,xb=phase_data(a,b,idx)
    v0=min(a.lower(),one)
    near=b<=1
    d0=max((kl*a*(-xb).exp()).lower(),((1-(-xa).exp())/b).lower()) if near else (1-(-xa).exp()).lower()
    d2=d0+(pi*kl).sqrt()*(one if near else a)/2*(-3*xb/4).exp()*(xb.sqrt()/2).erfc()-c*row
    L=[xi[j]+sum(gamma[k][j]*bounded_phi(dl*a*a,dh*b*b,phi[k]) for k in range(2)) for j in range(2)]
    ell=[l+g for l,g in zip(L,linear_angle)]
    C2=(d2+W2).lower()
    assert C2>0,(a,b,C2)
    mid=combine(*[x.mid() for x in ell])
    ref=mid*mid.transpose()/(4*C2)
    c0=(pi*K).sqrt()*(one if near else a.union(b))
    X=xa.union(xb)
    dprime=c0*(1+X/2)*(-3*X/4).exp()*(xa.sqrt().union(xb.sqrt())/2).erfc()-K*(-X).exp()*(a.union(b) if near else X/K)
    C3=pi*arb(3).sqrt()*dprime/3+sum(2*t*d*h for t,d,h in zip(w,freq,h2))
    C4=pi*pi/6*(c0*(-X).exp()+4*K*(b if near else b*b)*(-xa).exp())
    cross=sum(2*abs(t*d)*R for t,d,R in zip(w,freq,h3))
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    a_orig=[dot(A,h2) for A in ang]
    cube_coeff=[-(m*pi)**2*freq[m-1]/6 for m in range(1,M+1)]
    b_orig=[dot(A,cube_coeff) for A in ang]
    r_orig=[sum(abs(y)*(m*pi)**3/48 for m,y in enumerate(A,1)) for A in ang]
    sell=combine(*ell)
    quad=combine(*a_orig)
    cubic=combine(*b_orig)
    tang=[sell[k,0] for k in range(2)]
    quad=[quad[k,0] for k in range(2)]
    cubic=[cubic[k,0] for k in range(2)]
    rotated_ang=white*arb_mat(2,M,[x for r0 in ang for x in r0])
    extra=[sum(abs(rotated_ang[k,m-1])*(m*pi)**3/48 for m in range(1,M+1)) for k in range(2)]
    loss=zero
    cuts_width=tuple(map(enclose,(Q(0),Q(1,2400),Q(1,1500),Q(1,1000),Q(1,700),Q(1,500),
           Q(1,350),Q(1,250),Q(1,180),Q(1,125),Q(1,90),Q(1,65),Q(1,50),Q(1,40),Q(1,33),Q(7,200))))
    for aa,bb in zip(cuts_width,cuts_width[1:]):
        corr=cross+sum(max(zero,-t.lower())*(abs(q)/arb(2).sqrt()+bb*z)**2 for t,q,z in zip(w,h2,h3))
        cc=(C2-abs(C3)*bb/arb(6).sqrt()-(C4+corr)*bb*bb).lower()
        assert cc>0,(a,b,aa,bb,cc)
        delta=(aa**2).union(bb**2)/2
        norm=norm2([abs(x+y*delta)+abs(q)*bb/arb(6).sqrt()+r*bb**3
                    for x,y,q,r in zip(ell,b_orig,a_orig,r_orig)])
        mix=chi_upper(cc,v0/radius*aa,norm)
        if mix.is_zero():
            continue
        lead=[x+y*delta for x,y in zip(tang,cubic)]
        rem=[x*bb**3 for x in extra]
        scal=bb/arb(6).sqrt()
        m2=(aa**2).union(bb**2)/6
        asym=(-scal).union(scal)
        leading=[[lead[i]*lead[j]+asym*(lead[i]*quad[j]+lead[j]*quad[i])+m2*quad[i]*quad[j]
                  for j in range(2)] for i in range(2)]
        amp=[abs(x)+abs(y)*scal for x,y in zip(lead,quad)]
        err=rem[0]*amp[1]+rem[1]*amp[0]+rem[0]*rem[1]
        D0=leading[0][0]+2*rem[0]*amp[0]+rem[0]**2
        D1=leading[1][1]+2*rem[1]*amp[1]+rem[1]**2
        D01=leading[0][1]+(-err).union(err)
        det=abs(lead[0]*quad[1]-lead[1]*quad[0])*scal+err
        loss=max(loss,mat_slope(mix/(4*cc),D0,D1,D01,det,ref))
    minw=((1-c)*row+sum(min(zero,t.lower()) for t in w)).lower()
    Pmax=norm2([abs(l)+sum(map(abs,A)) for l,A in zip(L,ang)]).upper()
    if minw>0 and minw*v0/radius*small>=Pmax:
        return ref+arb_mat([[loss,zero],[zero,loss]]),loss
    cmat=arb_mat(1,1+M+ND,[-c*row-omitted_angular,*w,*di])*Mdiag
    Kbound=one if not near else min((kh*b+(pi*kh).sqrt()*xa.sqrt().erfc()).upper(),(one/a).upper() if a>0 else arb(10))
    cerr=(3*(2*Kbound+6*sum(map(abs,w)))/(8*WID**2)).upper()
    C=np.array([abd(cmat[0,i]) for i in range(WID+1)])
    Cbig=dn(dn(dn(C[I]+C[J])+C[Kw])-abu(cerr))
    fallback=np.array([abd(minw*z) for z in ZZ])
    Cbig=np.maximum(Cbig,dn(dn(dn(fallback[I]+fallback[J])+fallback[Kw])-abu(cerr)))
    assert np.min(Cbig)>0,(a,b,np.min(Cbig),minw)
    transformed=white*arb_mat([[l,*A] for l,A in zip(L,ang)])
    plain=arb_mat([[l,*A] for l,A in zip(L,ang)])

    def rows_array(matrix):
        v=matrix*Mresp
        enclosures=[]
        errors=[]
        norms=[]
        for i in range(2):
            lo=np.array([abd(v[i,k]) for k in range(WID+1)])
            hi=np.array([abu(v[i,k]) for k in range(WID+1)])
            diffs=[(dn(lo[k]-hi[j]),up(hi[k]-lo[j])) for k,j in ((I,J),(I,Kw),(J,Kw))]
            errors.append(abu(sum(abs(matrix[i,m])*m*pi for m in range(1,M+1))*arb(3).sqrt()/(8*WID**2)))
            absdiff=[np.maximum(np.abs(lo),np.abs(hi)) for lo,hi in diffs]
            normals=sqrt_up(up(up(up(up(np.square(absdiff[0]))+up(np.square(absdiff[1])))+up(np.square(absdiff[2])))/3))
            norms.append(normals)
            enclosures.append(diffs)
        return enclosures,errors,norms

    raw,rawerr,rawn=rows_array(plain)
    un=sqrt_up(up(up(np.square(up(rawn[0]+rawerr[0])))+up(np.square(up(rawn[1]+rawerr[1])))))
    xx=dn(dn(Cbig*abd(v0/radius))/un)
    select=xx<1
    if not np.any(select):
        return ref+arb_mat([[loss,zero],[zero,loss]]),loss
    x0=xx[select]
    mul=np.where(x0>.5,up(up(4*x0)*up(1-x0)),1.)
    mul=up(mul/dn(4*Cbig[select]))
    diff,errs,norms=rows_array(transformed)
    diff=[[(x[select],y[select]) for x,y in q] for q in diff]
    norm0,norm1=[x[select] for x in norms]
    e0,e1=errs
    ma=up(np.square(up(norm0+e0)))
    mb=up(np.square(up(norm1+e1)))
    err=up(up(up(norm0*e1)+up(norm1*e0))+up(e0*e1))

    def prod(x,y):
        a,b=x
        c,d=y
        four=np.asarray([a*c,a*d,b*c,b*d])
        return (dn(four.min(axis=0)),up(four.max(axis=0)))

    prodv=[prod(p,q) for p,q in zip(*diff)]
    sn0=dn(dn(dn(dn(prodv[0][0]+prodv[1][0])+prodv[2][0])/3)-err)
    sn1=up(up(up(up(prodv[0][1]+prodv[1][1])+prodv[2][1])/3)+err)
    l0,u0=prod(diff[0][1],diff[1][2])
    l1,u1=prod(diff[0][2],diff[1][1])
    detabs=up(up(np.maximum(np.abs(dn(l0-u1)),np.abs(up(u0-l1)))/abd(arb(3).sqrt()))+err)
    ma=up(up(mul*ma)-abd(ref[0,0]))
    mb=up(up(mul*mb)-abd(ref[1,1]))
    off0=dn(dn(mul*sn0)-abu(ref[0,1]))
    off1=up(up(mul*sn1)-abd(ref[0,1]))
    absoff=np.maximum(np.abs(off0),np.abs(off1))
    diffab=np.maximum(np.abs(dn(ma-mb)),np.abs(up(ma-mb)))
    y0=up(up(4*absoff)*absoff)
    y1=up(mul*detabs)
    rad=sqrt_up(up(up(up(np.square(diffab))+y0)+up(up(4*y1)*y1)))
    out=up(up(up(ma+mb)+rad)/2)
    loss=max(loss,arb(float(out.max())))
    return ref+arb_mat([[loss,zero],[zero,loss]]),loss
loss_total=arb(0)
for count,(left,right) in enumerate(zip(ends,ends[1:])):
    if left in schedule:idx=schedule[left]
    a,b=enclose(left).sqrt(),enclose(right).sqrt()
    row=row_at(left,right,a,b)
    # Integrate the upper density d_h exp(-d_l u^2) on this panel.
    wt=(( (dl.sqrt()*b).erf()-(dl.sqrt()*a).erf())*pi.sqrt()*dh/dl.sqrt() if b<=1 else
        ((-dl*a*a).exp()-(-dl*b*b).exp())*dh/dl)
    matrix,loss=panel(a,b,idx,row)
    const+=wt*matrix
    loss_total+=wt*loss
    if count%500==0:print("panel",count,"of",len(ends),flush=True)
print("body",const,"identity penalty",loss_total,flush=True)
# Z vanishes beyond u=8 and w=ru. Every retained density is decreasing
# there. Tail polynomials and measure below use physical t.
u0=arb(8)
w0=rl*u0;x0=w0*w0
t0=dl*u0*u0
raw=max(w.upper() for a,b,w,near in rows if b is None or enclose(b)>t0)
assert x0>N/2
aa=[fac[n-1]*w0**n*(-x0).exp() for n in range(1,N+1)]
pw=[sum(P[n-1][m]*aa[n-1]*(-outw[n-1]) for n in range(1,N+1)) for m in range(M)]
cost=1-diag_tail(x0)-c*raw-sum(pw)
assert cost>0
shape=[sum(2*abs(freq[m])*P[n-1][m]*aa[n-1]*abs(means[n-1][j])
           for n in range(1,N+1) for m in range(M)) for j in range(2)]
Ltail=[arb_poly([xi[j]])+sum((gamma[k][j]*phi[k] for k in range(2)),arb_poly([zero])) for j in range(2)]
tt=moments(one,t0.sqrt(),None,4*len(ref["probes"][0])+1)
p2=sum(x*x for x in shape)
normtail=[sum(z*tt[2*k+1] for k,z in enumerate(list(Ltail[i]*Ltail[j]))) for i in range(2) for j in range(2)]
tailmatrix=arb_mat(2,2,[(enclose(Q(41,40))*x+((41*p2*(-t0).exp()) if k in (0,3) else zero))/(4*cost)
                       for k,x in enumerate(normtail)])
const+=white*tailmatrix*white.transpose()
print("tail",tailmatrix,flush=True)
print("matrix upper",const,flush=True)
margin=Q(1,1000)
identity=arb_mat(2,2,[enclose(margin),zero,zero,enclose(margin)])
print("negative pivots at reserve 1/1000",positive_pivots(-const-identity),flush=True)
