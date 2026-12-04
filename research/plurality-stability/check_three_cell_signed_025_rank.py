"""Directed rank-one spectral comparison for signed width amplitude one quarter."""
from flint import arb, ctx, fmpq as Q
import numpy as np
import argparse
from check_three_cell_signed_025_axis import row_table, AMPLITUDE, DECAY, VINFINITY

RESIDUAL=Q(97,125)
RANK_COEF=Q(69,200)

def mixture(pieces):
    pi=arb.pi()
    parts=sorted(set([Q(j*j,2*pieces*pieces) for j in range(pieces+1)]+[Q(1,6),Q(1,3)]))
    nodes=[pi*t for t in parts]
    cosines=[x.cos() for x in nodes[:-1]]+[arb(0)]
    weights=[[arb(0) for _ in cosines] for _ in (1,-1)]
    for j,(l,u) in enumerate(zip(parts[:-1],parts[1:],strict=True)):
        if u<=Q(1,6):
            coeffs=((Q(1,4),-Q(1,2)),(Q(1,12),Q(0)))
        elif u<=Q(1,3):
            coeffs=((Q(5,24),-Q(1,4)),(Q(1,24),Q(1,4)))
        else:
            coeffs=((Q(5,24),-Q(1,4)),(Q(5,24),-Q(1,4)))
        left,right=nodes[j],nodes[j+1]
        int_cos=(right.sin()-left.sin())/pi
        int_tcos=(u*right.sin()-l*left.sin())/pi+(cosines[j+1]-cosines[j])/(pi*pi)
        for k,(A,B) in enumerate(coeffs):
            mass=A*(u-l)+B*(u*u-l*l)/2
            moment=A*int_cos+B*int_tcos
            wt0=(moment-mass*cosines[j+1])/(cosines[j]-cosines[j+1])
            wt1=mass-wt0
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

def checker(low,high):
    ctx.prec=100
    lo,hi=arb(low),arb(high)
    r=lo.union(hi)
    dlo=1-hi*hi
    alpha_lo=lo*lo/(2*(1-lo*lo))
    alpha_hi=hi*hi/(2*dlo)
    alpha=r*r/(2*(1-r*r))
    tau=hi/(1+hi)
    sigma_lo=2*alpha_lo+tau
    sigma_hi=2*alpha_hi+tau
    theta=1-2*tau
    assert theta>0
    table,tail_d=row_table(lo,hi)
    L=21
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
    qphys=[bi*(VINFINITY+AMPLITUDE*(-DECAY*s).exp())
           for bi,s in zip(bphys,x2,strict=True)]
    b,b_round=transformed(bphys)
    psi,psi_round=transformed(qphys)
    nodal_error=arb(delta)**2/8*sum(mass).sqrt()
    tail_mass=(-arb(L*L)/2).exp()/tail_d
    b_error=b_round+tau*nodal_error+tail_mass.sqrt()
    psi_error=(psi_round+(-VINFINITY*tau+AMPLITUDE*(tau+2*DECAY))*nodal_error
               +(-VINFINITY+AMPLITUDE)*tail_mass.sqrt())

    # Tail is analyzed in the unitarily equivalent unrescaled measure.
    a=2*alpha_lo+arb(1)/2
    q=a-sigma_lo*sigma_lo/a
    integral=(-q*L*L).exp()*((1+L*L)/(2*q*L)+1/q+1/(4*q*q*L))
    C=(arb.pi()/a).sqrt()+1/a
    kernel_tail=(2*(6/(8*dlo))**2*C*integral).sqrt()
    gaussian_difference=((4*delta+(2*arb.pi()/sigma_lo).sqrt())*sup_density*sum(mass)).sqrt()
    kernel_interpolation=(3*sigma_hi/(10*dlo))*arb(delta)**2/8*gaussian_difference
    print("operator tail",kernel_tail,"interpolation",kernel_interpolation,
          "rank profile",psi_error, flush=True)

    entries=[(w/dlo,r/(1+r)-tau-(1-c)*r/(1-r*r))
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

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--low",default="0.9")
    p.add_argument("--high",default="0.9")
    a=p.parse_args()
    checker(a.low,a.high)
