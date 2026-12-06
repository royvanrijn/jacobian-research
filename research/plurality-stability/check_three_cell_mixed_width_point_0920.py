"""Directed mixed-width comparison through the .920 endpoint."""
"""Directed weighted operator plus rank-one comparison for a rate slab."""
from flint import arb, ctx, fmpq as Q
import numpy as np
import sys
import argparse
from check_three_cell_mixed_width_modal_axis import row_table as old_rows
from check_three_cell_mixed_width_palette import cosine_moments
from math import factorial

A,B,CE=Q(1245,1000),Q(157,1000),Q(7,10)

RESIDUAL=Q(876,1000)
RANK_COEF=Q(425,1000)


def row_table(lo, hi):
    # The full angular row is increasing in the shifted Gaussian mean.
    # Convex endpoint control near zero cancels the 1/R singularity.
    scale=lo/(1-lo*lo).sqrt()
    moments=cosine_moments(230,row_difference=True)
    coef=[arb(0)]+[max(q.lower(),arb(0))*arb(2).sqrt()**n
          *(arb(1)+arb(n)/2).gamma()/factorial(n)
          for n,q in enumerate(moments) if n]
    def row(radius):
        x=scale*radius
        y=(-x*x/2).exp()
        acc=0
        for c in coef:
            acc+=c*y
            y*=x
        return acc.lower()
    first=old_rows(lo,hi)[0][:24]
    return first+[(row(arb(j)/200)/(arb(j+1)/200)).lower() for j in range(24,800)],row(arb(4))

def mixture(pieces):
    pi=arb.pi()
    parts=[Q(j*j,2*pieces*pieces) for j in range(pieces+1)]
    nodes=[pi*t for t in parts]
    cosines=[x.cos() for x in nodes[:-1]]+[arb(0)]
    weights=[[arb(0) for _ in cosines] for _ in (1,-1)]
    for j in range(pieces):
        l,u=parts[j],parts[j+1]
        left,right=nodes[j],nodes[j+1]
        int_cos=(right.sin()-left.sin())/pi
        int_tcos=(u*right.sin()-l*left.sin())/pi+(cosines[j+1]-cosines[j])/(pi*pi)
        masses=(arb((u-l)-(u*u-l*l)/2)/2,arb((u*u-l*l)/4))
        means=((int_cos-int_tcos)/2,int_tcos/2)
        for k in range(2):
            wt0=(means[k]-masses[k]*cosines[j+1])/(cosines[j]-cosines[j+1])
            wt1=masses[k]-wt0
            assert wt0>0 and wt1>0
            weights[k][j]+=wt0
            weights[k][j+1]+=wt1
    return [(v,cosine*(1 if i==0 else -1)) for i,row in enumerate(weights)
            for v,cosine in zip(row,cosines,strict=True)]

def part_mom(l,u,theta,multiply_radius):
    left,right=arb(l),arb(u)
    f,g=(-theta*left*left/2).exp(),(-theta*right*right/2).exp()
    g0=(arb.pi()/(2*theta)).sqrt()*((left*(theta/2).sqrt()).erfc()-(right*(theta/2).sqrt()).erfc())
    g1=(f-g)/theta
    g2=(g0+left*f-right*g)/theta
    g3=(2*g1+left*left*f-right*right*g)/theta
    return (g1,g2,g3) if multiply_radius else (g0,g1,g2)

def checker(low, high, residual=RESIDUAL):
    RESIDUAL = residual
    ctx.prec=100
    lo,hi=arb(low),arb(high)
    r=hi
    dlo=1-hi*hi
    alpha_lo=hi*hi/(2*(1-hi*hi))
    alpha_hi=hi*hi/(2*dlo)
    alpha=r*r/(2*(1-r*r))
    tau=hi/(1+hi)
    sigma_lo=2*alpha_lo+tau
    sigma_hi=2*alpha_hi+tau
    theta=1-2*tau
    assert theta>0
    table,tail_d=row_table(lo,hi)
    L=24
    delta=Q(1,100)
    panels=int(L/delta)
    for i,m in enumerate(table):
        rad=Q(i,200)
        assert 6*(1+rad)*m>1
    assert 6*tail_d>1
    sup_density=6*(1+1/(arb(1).exp()*theta).sqrt())
    row,edges,mass=[],[],[]
    weights=[arb(0) for _ in range(panels+1)]
    for i in range(panels):
        lo,hi=i*delta,(i+1)*delta
        if i<400:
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
    qphys=[bi*(A-B*s)*(-CE*s).exp() for bi,s in zip(bphys,x2,strict=True)]
    b,b_round=transformed(bphys)
    psi,psi_round=transformed(qphys)
    nodal_error=arb(delta)**2/8*sum(mass).sqrt()
    tail_mass=(-arb(L*L)/2).exp()/tail_d
    b_error=b_round+tau*nodal_error+tail_mass.sqrt()
    psi_error=(psi_round+(A*(tau+2*CE)+8*B)*nodal_error
               +(A+B/CE)*tail_mass.sqrt())

    # Tail is analyzed in the unitarily equivalent unrescaled measure.
    a=2*alpha_lo+arb(1)/2
    q=a-sigma_lo*sigma_lo/a
    integral=(-q*L*L).exp()*((1+L*L)/(2*q*L)+1/q+1/(4*q*q*L))
    C=(arb.pi()/a).sqrt()+1/a
    kernel_tail=(2*(6/(6*dlo))**2*C*integral).sqrt()
    gaussian_difference=((4*delta+(2*arb.pi()/sigma_lo).sqrt())*sup_density*sum(mass)).sqrt()
    kernel_interpolation=(2*sigma_hi/(5*dlo))*arb(delta)**2/8*gaussian_difference
    print("operator tail",kernel_tail,"interpolation",kernel_interpolation,
          "rank profile",psi_error, flush=True)

    entries=[(w*2/(3*dlo),r/(1+r)-tau-(1-c)*r/(1-r*r))
             for w,c in mixture(20)]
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

    rc=float(RANK_COEF)
    corrected=kcenter-rc*np.outer(psi,psi)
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
    print("Certified weighted complement",certified,"rank coefficient",RANK_COEF,flush=True)


from scipy.optimize import minimize
from fractions import Fraction

def verify_axes(low, high, C):
    ctx.prec=128
    lo,hi=arb(low),arb(high)
    table,tail_d=row_table(lo,hi)
    floor,ceil,mass,row=[],[],[],[]
    critical=(arb(A/B)+1/arb(CE)).sqrt()
    def F(x):
     return (A-B*x*x)*(-CE*x*x).exp()
    for j,rel in enumerate(table):
     left,right=arb(j)/200,arb(j+1)/200
     v,w=F(left),F(right)
     r=(left*rel).lower()
     floor.append(min(v.lower(),w.lower(),F(critical).lower()) if not(right<critical or left>critical) else min(v.lower(),w.lower()))
     ceil.append(max(v.upper(),w.upper()))
     mass.append(((-left*left/2).exp()-(-right*right/2).exp()).upper())
     row.append(r)
    floor.append(F(arb(4)).lower())
    ceil.append(arb(0))
    mass.append(arb(-8).exp().upper())
    row.append(tail_d.lower())
    assert critical<4
    assert arb(A)+arb(B/CE)<2
    assert (arb(2)/3).sqrt()*max(arb(A)-arb(".62"),arb(".62")+arb(B/CE)/arb(1).exp())<arb(".6")
    small=Q(1,50)
    for j in range(60,801):
     assert 2*small*(arb(2)/3).sqrt()*(arb(A)-floor[j])<(2*C/3)*row[j],j
    assert 2*small*(arb(2)/3).sqrt()*arb(A*CE+B)*arb(".3")<(2*C/3)*min(table[:60])
    ww=np.array([float(i) for i in mass])
    aa=np.array([float(i) for i in floor])
    bb=np.array([float(i) for i in ceil])
    dd=np.array([float(i) for i in row])
    crit=C*2/3

    def verify_direction(j):
     gamma=arb.pi()*arb(j)/18
     c,s=gamma.cos(),gamma.sin()
     coef=np.array([float(2*c/arb(6).sqrt()),float(-c/arb(6).sqrt()+s/arb(2).sqrt()),float(-c/arb(6).sqrt()-s/arb(2).sqrt())])
     vals=(2*c/arb(6).sqrt(), -c/arb(6).sqrt()+s/arb(2).sqrt(), -c/arb(6).sqrt()-s/arb(2).sqrt())
     e1,e2,e3=[[(a.union(b)*v).upper() for a,b in zip(floor,ceil,strict=True)] for v in vals]
     prices=[]
     worst=0
     worstcase=None
     last=np.zeros(2)
     stack=[(Q(i,250),Q(i+1,250),0) for i in range(5,150)][::-1]
     while stack:
      a,b,dep=stack.pop()
      l=(a+b)/2
      mat=2*float(l)*np.maximum(aa[None,:]*coef[:,None],bb[None,:]*coef[:,None])-float(crit)*dd[None,:]
      def fun(v):
       return ww@np.maximum((mat+np.r_[v,-sum(v)][:,None]).max(axis=0),0)
      rr=minimize(fun,last,method="Nelder-Mead",options={"xatol":1e-8,"fatol":1e-11,"maxiter":140})
      vals2=rr.x if rr.fun<fun(np.zeros(2)) else np.zeros(2)
      last=vals2
      p0,p1=[round(float(v)*2**24) for v in vals2]
      p0,p1=Q(p0,2**24),Q(p1,2**24)
      p2=-(p0+p1)
      valid=True
      for x in (a,b):
       base=2*x
       totals=arb(0)
       for w,d,v0,v1,v2 in zip(mass,row,e1,e2,e3,strict=True):
        bound=max(arb(0),(base*v0+p0-d*crit).upper(),(base*v1+p1-d*crit).upper(),(base*v2+p2-d*crit).upper())
        totals+=w*bound
       goal=arb(2*l*x-l*l)
       if not totals<goal:
        rat=(totals/goal).upper()
        if dep>=6:
         print("fail",j,a,b,dep,"ratio",rat,"dual",rr.fun,"lambda2",float(l)**2,flush=True)
         return False
        stack.extend(((l,b,dep+1),(a,l,dep+1)))
        valid=False
        break
       rrr=float((totals/goal).upper())
       if rrr>worst:
        worst,worstcase=rrr,(str(a),str(b),str(x))
      if valid:
       prices.append((str(a),str(b),str(p0),str(p1)))
     print(j,"worst",worst,worstcase,"panels",len(prices),flush=True)
     return True
    all_ok=all(verify_direction(j) for j in range(7))
    print("Unit label directions",all_ok,"common squared cap",arb(C)/(arb.pi()/36).cos()**2,flush=True)
    assert all_ok


def parse_rat(v):
    x=Fraction(v)
    return Q(x.numerator,x.denominator)

# A single row includes complete conditions for a closed slab.
BANDS = [
    (".892", ".8985", ".858", ".313"),
    (".9028", ".908", ".864", ".310"),
    (".908", ".913", ".870", ".300"),
    (".913", ".916", ".873", ".295"),
    (".916", ".918", ".8745", ".291"),
    (".918", ".9194", ".876", ".288"),
    (".9194", ".920", ".877", ".286"),
]

def verify_example():
    from check_three_cell_d900_two_end_trace_0920 import (
        A as exact, PACKET, TT_ETA, TT_GATE, TT_HEAD, TT_LAMBDA, gate,
        lower_debit, metrics, step_profile, weights_from_ref,
    )

    ctx.prec = 220
    p0 = (Fraction(1, 3),) * 3
    half = tuple(tuple(Fraction(0) if i == j else Fraction(1, 2)
                       for i in range(3)) for j in range(3))
    widths = [p0 if label is None else half[label]
              for label in (0, 0, None, 1, 1, None, 2, 2, None, None)]
    rows = [(Fraction(j, 10), Fraction(j + 1, 10), p, p)
            for j, p in enumerate(widths)]
    assert all(sum(p[i] for p in widths) == Fraction(10, 3) for i in range(3))
    trace, head = metrics(rows)
    x, y = head[:2]
    assert exact(Fraction(".03665")) < x < exact(Fraction(".03667"))
    assert exact(Fraction(".05460")) < y < exact(Fraction(".05461"))
    assert gate(trace, head, TT_ETA, TT_LAMBDA, TT_GATE, TT_HEAD) > exact(Fraction("1.11"))
    for record in PACKET["cases"]:
        ends, widths = step_profile(record["anchor"])
        reference = [(a, b, p, p)
                     for a, b, p in zip(ends[:-1], ends[1:], widths, strict=True)]
        row, kernel = weights_from_ref(reference)
        debit = lower_debit(rows, reference, row, kernel)
        val = gate(trace, head, record["head_prices"], record["lambda"],
                   record["trace_threshold"], tuple(map(Fraction, record["head_center"])))
        assert val - debit > exact(Fraction(".55"))
    print("Attained mixed-width law outside TT1 and TE1, ordered first head",
          x.str(9), y.str(9), flush=True)


def verify(record):
    lo, hi, res, cap=record
    print("mixed half-binary slab",record,flush=True)
    checker(lo,hi,parse_rat(res))
    verify_axes(lo,hi,parse_rat(cap))
    reserve = Q(3, 2000) if lo == hi else Q(1, 2000)
    assert arb(parse_rat(res)) + arb(RANK_COEF * parse_rat(cap)) / (arb.pi()/36).cos()**2 < 1 - reserve
    print("Passed mixed half-binary slab",record,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int)
    p.add_argument("--point",action="store_true")
    p.add_argument("--example-only",action="store_true")
    args=p.parse_args()
    verify_example()
    if args.example_only:
        sys.exit()
    if args.point: verify((".920",".920",".876",".286"))
    elif args.case is not None: verify(BANDS[args.case])
    else:
        for record in BANDS:
            verify(record)
