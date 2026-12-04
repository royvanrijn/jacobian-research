"""Numerical polar panel lift with shared stationarity and centroid constraints."""
from dataclasses import dataclass
from itertools import combinations, permutations
from math import exp, log, pi, sqrt
from pathlib import Path
import argparse
import json

import cvxpy as cp
import numpy as np
from scipy.linalg import null_space
from scipy.special import erfc, roots_legendre


@dataclass
class PanelData:
    rate: float
    rings: int
    sectors: int
    mass: np.ndarray
    centroids: np.ndarray
    radial_mass: np.ndarray
    reference: np.ndarray
    kernel: np.ndarray
    weighted_kernel: np.ndarray
    regret_kernel: np.ndarray
    probe_panels: np.ndarray
    probe_kernel: np.ndarray


def radial_quadrature(lower, upper, nodes, weights):
    breaks=[lower]+[x for x in (4.,7.,9.,12.) if lower<x<upper]+[upper]
    point_list=[]
    weight_list=[]
    for lo,hi in zip(breaks[:-1], breaks[1:],strict=True):
        point=lo+(nodes+1)*(hi-lo)/2
        w=weights*(hi-lo)/2*point
        point_list.append(point)
        weight_list.append(w)
    return np.concatenate(point_list),np.concatenate(weight_list)


def build_data(rate=.9,rings=2,sectors=6,degree=28):
    d=1-rate**2
    assert sectors%3==0
    cuts=np.r_[[sqrt(-2*log(1-i/rings)) for i in range(rings)],14.]
    nodes,weights=roots_legendre(degree)
    rad=[radial_quadrature(l,h,nodes,weights) for l,h in zip(cuts[:-1],cuts[1:],strict=True)]
    width=2*pi/sectors
    local_angles=np.r_[width*(nodes-1)/2,width*(nodes+1)/2]
    triangle=np.tile(weights*width/2,2)*(width-np.abs(local_angles))/(4*pi*pi)
    K=np.zeros((3,rings,rings,sectors))
    for j in range(rings):
        for k in range(rings):
            x,xw=rad[j]
            y,yw=rad[k]
            strength=rate*x[:,None]*y[None,:]/d
            exponent=-(x[:,None]**2+y[None,:]**2-2*rate*x[:,None]*y[None,:])/(2*d)
            plain=xw[:,None]*yw[None,:]*np.exp(exponent)/d
            tx=pi/2*np.clip((x-9.)/3.,0.,1.)
            ty=pi/2*np.clip((y-9.)/3.,0.,1.)
            chi_x=np.cos(tx)
            chi_y=np.cos(ty)
            regret=np.where(x<7,1.9988,1.6858)*chi_x**2+.36*np.sin(tx)**2
            for l in range(sectors):
                angle_profile=np.exp(strength[:,:,None]*(np.cos(local_angles+width*l)-1.))@triangle
                E=plain*angle_profile
                K[:,j,k,l]=np.array([E.sum(),(E*chi_x[:,None]*chi_y[None,:]).sum(),
                                         (E*regret[:,None]).sum()])
    ids=np.arange(rings*sectors)
    ring,sector=ids//sectors,ids%sectors
    all_k=K[:,ring[:,None],ring[None,:],(sector[:,None]-sector[None,:])%sectors]
    all_k[0]=(all_k[0]+all_k[0].T)/2
    all_k[1]=(all_k[1]+all_k[1].T)/2
    sa=np.arange(sectors)*width
    ea=sa+width
    line_moment=np.c_[np.sin(ea)-np.sin(sa),np.cos(sa)-np.cos(ea)]/(2*pi)
    prob=np.full(len(ids),1./len(ids))
    def radial_first_tail(t):
        return t*exp(-t*t/2)+sqrt(pi/2)*erfc(t/sqrt(2))
    masses=np.array([radial_first_tail(l)-radial_first_tail(h) for l,h in zip(cuts[:-1],cuts[1:],strict=True)])
    centroids=masses[ring,None]*line_moment[sector,:]
    radial_mass=masses[ring]/sectors
    ref=(sector//(sectors//3)).astype(int)
    # Exact-law score at polar probes, including both faces of internal
    # radial and angular edges. These are pointwise necessary for a
    # piecewise constant true winner (continuous scores).
    probe_panels=[]
    probe_polar=[]
    for C in ids:
        j,l=ring[C],sector[C]
        right=min(cuts[j+1],4.5)
        rcuts=[cuts[j],(cuts[j]+right)/2,right]
        if j==rings-1:
            rcuts.append(2.4)
        for x in rcuts:
            for a in (sa[l],sa[l]+width/2,ea[l]):
                probe_panels.append(C)
                probe_polar.append((x,a))
    probe_polar=np.array(probe_polar)
    R=probe_polar[:,0,None,None]
    A=probe_polar[:,1,None,None]
    prob_rows=[]
    for j,l in zip(ring,sector,strict=True):
        y,yw=rad[j]
        angle=sa[l]+(nodes+1)*width/2
        angle_w=weights*width/(4*pi)
        qy=y[None,:,None]
        k=rate*R*qy/d
        exponent=-(qy-rate*R)**2/(2*d)+k*(np.cos(A-angle[None,None,:])-1)
        prob_rows.append(np.sum(np.exp(exponent)*yw[None,:,None]*angle_w[None,None,:]/d,axis=(1,2)))
    return PanelData(rate,rings,sectors,prob,centroids,radial_mass,ref,*all_k,
                     np.array(probe_panels),np.array(prob_rows).T)


def references(data):
    sectors=data.sectors
    shifts=range(sectors)
    panel_ids=np.arange(len(data.mass))
    refs={tuple(np.array(p)[((panel_ids%sectors+h)%sectors)//(sectors//3)])
          for h in shifts for p in permutations(range(3))}
    return [np.eye(3)[np.array(k)] for k in sorted(refs)]


def panel_permutations(data,group):
    p=len(data.mass)
    ar=np.arange(p)
    rows=[]
    if group in ('swaps','all'):
        for i,j in combinations(range(p),2):
            permutation=ar.copy()
            permutation[i],permutation[j]=j,i
            rows.append(permutation)
    if group in ('ring','all'):
        for j in range(data.rings):
            from_panel=np.arange(j*data.sectors,(j+1)*data.sectors)
            for shift in range(1,data.sectors):
                rotation=ar.copy()
                rotation[from_panel]=np.roll(from_panel,shift)
                rows.append(rotation)
    return rows


def d3_blocks(data, affine, price_basis):
    sectors=data.sectors
    count=len(data.mass)
    size=3*count
    def induced(reflect):
        if reflect:
            label=np.array([0,2,1])
            angle=lambda j: (sectors//3-1-j)%sectors
        else:
            label=np.array([1,2,0])
            angle=lambda j: (j+sectors//3)%sectors
        transform=np.zeros((size+2,size+2))
        for C in range(count):
            D=(C//sectors)*sectors+angle(C%sectors)
            for i in range(3):
                transform[3*D+label[i],3*C+i]=1.
        M=np.empty_like(price_basis)
        M[label,:]=price_basis
        transform[-2:,-2:]=price_basis.T@M
        restricted=affine.T@transform@affine
        return np.block([[np.ones((1,1)),np.zeros((1,len(restricted)))],
                         [np.zeros((len(restricted),1)),restricted]])
    rot=induced(False)
    ref=induced(True)
    I=np.eye(len(rot))
    assert np.max(np.abs(rot@rot@rot-I))<1e-10
    assert np.max(np.abs(ref@ref-I))<1e-10
    assert np.max(np.abs(ref@rot@ref-rot.T))<1e-10
    fixed=(I+rot+rot.T)/3
    eplus=(I+ref)/2
    eminus=(I-ref)/2
    def columns(matrix):
        root,vecs=np.linalg.eigh((matrix+matrix.T)/2)
        return vecs[:,root>.5]
    plus=columns(fixed@eplus)
    minus=columns(fixed@eminus)
    first=columns((I-fixed)@eplus)
    second=(rot-rot.T)@first/sqrt(3)
    B=np.c_[plus,minus,first,second]
    assert np.max(np.abs(B.T@B-I))<1e-10
    print("symmetry PSD block sizes",plus.shape[1],minus.shape[1],first.shape[1],flush=True)
    return [[plus],[minus],[first,second]]

def solve(data,gauge,winner,conditional,mismatch,seconds,solver='CLARABEL',use_psd=True,
          competitor='none',witness=None,d3=False,continuous_bank=None):
    p=len(data.mass)
    size=3*p
    refmat=np.eye(3)[data.reference]
    T=refmat.ravel()
    target_head=np.array([data.centroids[data.reference==j].sum(axis=0) for j in range(3)])
    # G = B_A B_T^T. Row index follows the spatial coordinate of B_A.
    G=np.array([[np.outer(data.centroids[:,a],target_head[:,b]).ravel()
                 for b in range(2)] for a in range(2)])
    skew=G[0,1]-G[1,0]
    trace=G[0,0]+G[1,1]
    lam=np.linalg.norm(target_head)**2/2
    rad_m=np.repeat(data.radial_mass,3)*(1-T)
    radial_c=max(np.linalg.norm(x-y) for x in target_head for y in target_head)
    # Append two price differences beta_0-beta_2,beta_1-beta_2.
    # Compress exact row sums, balance, and (where used) skew pathwise.
    equality=[]
    for C in range(p):
        row=np.zeros(size+2)
        row[3*C:3*C+3]=1
        equality.append(row)
    for i in range(3):
        row=np.zeros(size+2)
        row[i:size:3]=data.mass
        equality.append(row)
    if gauge:
        equality.append(np.r_[skew,0.,0.])
    affine=null_space(np.array(equality),rcond=1e-12)
    start=np.r_[np.full(size,1/3),0.,0.]
    lift=np.r_[np.r_[1.,np.zeros(affine.shape[1])][None,:],np.c_[start,affine]]
    price=np.array([[1.,0.],[0.,1.],[0.,0.]])
    if d3:
        price=np.array([[1/sqrt(2),1/sqrt(6)],[-1/sqrt(2),1/sqrt(6)],[0.,-2/sqrt(6)]])
        blocks=d3_blocks(data,affine,price)
        z=0.
        psds=[]
        for directions in blocks:
            dim=directions[0].shape[1]
            if dim==0:
                continue
            block=cp.Variable((dim,dim),symmetric=True)
            psds.append(block>>0)
            for direction in directions:
                z+=direction@block@direction.T
    else:
        z=cp.Variable((lift.shape[1],lift.shape[1]),symmetric=True)
        psds=[z>>0]
    full=lift@z@lift.T
    q=full[0,1:1+size]
    U=full[1:1+size,1:1+size]
    YB=full[1:1+size,1+size:]
    pressure_var=full[1+size:,1+size:]
    costs=[]
    cost_names=[]
    def add(vec,name):
        costs.extend(vec if isinstance(vec,list) else [vec])
        cost_names.append(name)
    add([z[0,0]==1,U>=0,cp.diag(U)==q],"basic assignment")
    if use_psd:
        add(psds,"PSD")
    for a,b in [(0,1),(0,2),(1,2)]:
        row=np.arange(p)*3
        add(U[row+a,row+b]==0,"one-hot drops")
    for t0 in references(data):
        add(q@(data.mass[:,None]*t0).ravel()<=1-mismatch,"distant")
    GM=[[G[a,b]@q for b in range(2)] for a in range(2)]
    add([GM[0][1]==GM[1][0],cp.SOC(GM[0][0]+GM[1][1],cp.hstack([GM[0][0]-GM[1][1],2*GM[0][1]]))],"mean gauge")
    if gauge:
        Qg=lam*(trace@q)+radial_c*(trace@U@rad_m)
        for a,b in np.ndindex(2,2):
            Qg-=G[a,b]@U@G[a,b]
        if gauge>=2:
            add(Qg>=0,"quadratic radial gauge")
    if conditional:
        g=[[U@G[a,b] for b in range(2)] for a in range(2)]
        if conditional==1:
            # PSD after conditioning on any assigned panel label.
            add(cp.SOC(g[0][0]+g[1][1],
                       cp.vstack([g[0][0]-g[1][1],2*g[0][1]]),axis=0),"conditional gauge")
        else:
            # Two cheaply aggregated influx and loss localizers.
            for flag in (1-T,T):
                for i in range(3):
                    w=np.tile(np.eye(3)[i],p)*flag*np.repeat(data.mass,3)
                    a=w@g[0][0]; b=w@g[1][1]; c=w@g[0][1]
                    add(cp.SOC(a+b,cp.hstack([a-b,2*c])),"aggregated conditional gauge")

    if continuous_bank is not None:
        if ((continuous_bank["panels"],continuous_bank["sectors"],continuous_bank["annuli"])
            !=(p,data.sectors,data.rings)):
            raise ValueError("The transported gauge bank has a different panel grid")
        denom=continuous_bank["denominator"]
        for row in continuous_bank["rows"]:
            k=row["target_index"]
            coefficients=np.array(row["coefficients"],dtype=float)/denom
            add(coefficients[0]*q[k]+coefficients[1:]@U[k,:]>=0,
                "transported continuous gauge")
    for i,j in [(0,1),(0,2),(1,2)]:
        d=price[i]-price[j]
        add([d@pressure_var@d<=1,YB@d<=q,-YB@d<=q],"price box")
    if winner in ("panel","probe","both"):
        for i,j in [(i,j) for i in range(3) for j in range(3) if i!=j]:
            idx=np.arange(p)*3
            db=price[i]-price[j]
            if winner in ("panel","both"):
                panel_i=idx+i
                ysame=U[panel_i[:,None],(idx+i)[None,:]]
                ydiff=U[panel_i[:,None],(idx+j)[None,:]]
                add(cp.sum(cp.multiply(data.kernel/data.mass[:,None],ysame-ydiff),axis=1)
                    >= YB[panel_i,:]@db,"integrated winner")
            if winner in ("probe","both"):
                probe_i=3*data.probe_panels+i
                ysame=U[probe_i[:,None],(idx+i)[None,:]]
                ydiff=U[probe_i[:,None],(idx+j)[None,:]]
                add(cp.sum(cp.multiply(data.probe_kernel,ysame-ydiff),axis=1)
                    >= YB[probe_i,:]@db,"pointwise winner")
    permutations_to_test=panel_permutations(data,competitor)
    if permutations_to_test:
        same=0
        for i in range(3):
            idx=np.arange(p)*3+i
            same += U[idx[:,None],idx[None,:]]
        rows=np.array([(data.kernel-data.kernel[v[:,None],v[None,:]]).ravel()
                       for v in permutations_to_test])
        # Every fixed panel permutation is an ordinary exactly balanced
        # competitor at the same measure. Valid for a global maximizer.
        add(rows@cp.reshape(same,(p*p,),order='C')>=0,"finite competitor")
    value=0.
    loss=0.
    K=data.weighted_kernel
    for i in range(3):
        ids=np.arange(p)*3+i
        ti=T[ids]
        value+=cp.sum(cp.multiply(K,U[ids[:,None],ids[None,:]]))-2*(K@ti)@q[ids]+ti@K@ti
        loss+=ti@data.regret_kernel@ti-(data.regret_kernel@ti)@q[ids]
    problem=cp.Problem(cp.Maximize(value-loss),costs)
    if solver=='CLARABEL':
        problem.solve(solver=solver,verbose=False, time_limit=seconds, max_iter=150,
                      tol_gap_abs=3e-8,tol_feas=3e-8,tol_gap_rel=3e-8,
                      max_threads=1)
    else:
        problem.solve(solver=solver,verbose=False,eps=1e-6,max_iters=15000,time_limit_secs=seconds)
    print("model",gauge,winner,conditional,"mismatch",mismatch,"competitor",competitor,"status",problem.status,
          "value",problem.value,flush=True)
    result=dict(gauge=gauge,winner=winner,conditional=conditional,mismatch=mismatch,
                status=problem.status,value=problem.value,competitor=competitor)
    if q.value is not None:
        qq=q.value
        MM=U.value
        qmat=qq.reshape((p,3))
        beta_moment=YB.value
        true_energy=np.sum((qmat-refmat).T@(K@(qmat-refmat))*np.eye(3))
        detr={ "loss":float(loss.value), "lifted_energy":float(value.value),
              "unlifted_energy":float(true_energy),
              "unlifted_margin":float(loss.value-true_energy),
              "mismatch_vs_reference":float(1-qq@(data.mass[:,None]*refmat).ravel()),
              "mismatch_closest":min(float(1-qq@(data.mass[:,None]*t).ravel()) for t in references(data)),
              "skew_square":float(skew@MM@skew),
              "gauge_localizer":float(lam*(trace@qq)+radial_c*(trace@MM@rad_m)
                           -sum(g@MM@g for g in G.reshape(4,size))),
              "mean_head":[[float(G[a,b]@qq) for b in range(2)] for a in range(2)],
              "variance_eigs":np.linalg.eigvalsh(MM-np.outer(qq,qq))[-10:].tolist(),
              "q":qmat.tolist(),
              "min_pair":float(MM.min()),
              "min_psd":float(np.linalg.eigvalsh(z.value)[0]),
         }
        # Test winner rows regardless of whether present in the model.
        for mode,panels,ks in (("panel",np.arange(p),data.kernel/data.mass[:,None]),
                              ("probe",data.probe_panels,data.probe_kernel)):
            minima=[]
            for i,j in [(i,j) for i in range(3) for j in range(3) if i!=j]:
                row=3*panels+i
                ix=np.arange(p)*3
                delta=price[i]-price[j]
                minima.append(np.min(np.sum(ks*(MM[row[:,None],(ix+i)[None,:]]
                                                -MM[row[:,None],(ix+j)[None,:]]),axis=1)
                                     -beta_moment[row,:]@delta))
            detr[mode+"_winner_min"]=float(min(minima))
        same=sum(MM[(np.arange(p)*3+i)[:,None],(np.arange(p)*3+i)[None,:]] for i in range(3))
        for mode in ('swaps','ring'):
            losing=[float(np.sum((data.kernel-data.kernel[v[:,None],v[None,:]])*same))
                    for v in panel_permutations(data,mode)]
            detr[mode+'_min']=min(losing,default=0.)
            detr[mode+'_negative']=sum(x < -1e-8 for x in losing)
        if witness is not None:
            np.savez_compressed(witness,q=qq,U=MM,YB=beta_moment,
                pressure_var=pressure_var.value,Z=z.value, lift=lift, G=G,
                T=T, K=data.kernel, Kchi=K, Kloss=data.regret_kernel,
                probes=data.probe_kernel,probe_panels=data.probe_panels,
                prices=price,rad_m=rad_m,radial_c=radial_c,lam=lam,
                rate=data.rate,mass=data.mass,gap=float(problem.value))
        result.update(detr)
        print({k:detr[k] for k in ("loss","lifted_energy","unlifted_margin",
                                 "skew_square","gauge_localizer","panel_winner_min",
                                 "probe_winner_min","min_pair","min_psd")},flush=True)
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--rate",type=float,default=.9)
    parser.add_argument("--rings",type=int,default=2)
    parser.add_argument("--sectors",type=int,default=6)
    parser.add_argument("--degree",type=int,default=28)
    parser.add_argument("--seconds",type=float,default=40.)
    parser.add_argument("--mismatch",type=float)
    parser.add_argument("--models",nargs="*",default=["0:none:0","2:none:0","0:panel:0","2:panel:0","2:probe:0","2:both:1"])
    parser.add_argument("--output", type=Path)
    parser.add_argument("--no-psd",action="store_true")
    parser.add_argument("--competitor",choices=['none','swaps','ring','all'],default='none')
    parser.add_argument("--witness")
    parser.add_argument("--continuous-bank",type=Path)
    parser.add_argument("--d3",action="store_true")
    args=parser.parse_args()
    bank=(json.loads(args.continuous_bank.read_text())
          if args.continuous_bank is not None else None)
    data=build_data(args.rate,args.rings,args.sectors,args.degree)
    print("kernel panel mass max residual",np.max(np.abs(data.kernel.sum(axis=1)-data.mass)),
          "probe sum max residual",np.max(np.abs(data.probe_kernel.sum(axis=1)-1)),flush=True)
    ref=np.eye(3)[data.reference]
    print("simplex grid stability",np.sum(ref.T@(data.kernel@ref)*np.eye(3)),
          "canonical formula",1/3+3*(np.arccos(-args.rate)**2-np.arccos(args.rate/2)**2)/(4*pi*pi),flush=True)
    mismatch=args.mismatch if args.mismatch is not None else 2/len(data.mass)
    output=[]
    for mode in args.models:
        g,w,c=mode.split(":")
        name=None if args.witness is None else args.witness+'-'+mode.replace(':','-')+'.npz'
        output.append(solve(data,int(g),w,int(c),mismatch,args.seconds,
                            use_psd=not args.no_psd,competitor=args.competitor,witness=name,d3=args.d3,continuous_bank=bank))
        if args.output is not None:
            args.output.write_text(json.dumps(output, indent=2))

if __name__=="__main__":
    main()
