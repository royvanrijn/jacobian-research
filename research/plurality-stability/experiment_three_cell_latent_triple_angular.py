"""Floating-point estimate of the common-latent triple angular loss."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
import argparse
import json
from math import pi

import numpy as np
from scipy.special import roots_legendre

BASE=Path("research/plurality-stability")


def intervals(data):
    p=np.asarray([float(Fraction(x)) for x in data.get("single_label_mass",data.get("displacement"))])
    if "single_label_mass" in data:
        widths=np.column_stack((p,(1-p)/2,(1-p)/2))
    else:
        widths=1/3+np.column_stack((p,-p,np.zeros_like(p)))
    edges=np.asarray([float(Fraction(x)) for x in data["survival"]])
    with np.errstate(divide="ignore"):
        t=-np.log(edges)
    t[-1]=24.
    return t,widths


def test(job):
    name,data,rate,n_angles=job
    edges,p=intervals(data)
    hvar=1-rate
    tnode,tw=roots_legendre(12)
    t=(edges[1:]+edges[:-1])[:,None]/2+(edges[1:]-edges[:-1])[:,None]*tnode/2
    wg=(edges[1:]-edges[:-1])[:,None]*tw/2/hvar
    snode,sw=roots_legendre(12)
    zcuts=np.r_[0,np.geomspace(1e-4,.3,11),.5,.75,1,1.35,1.7,2.1,2.5,3,3.8,5,7,10]
    zs=(zcuts[1:]+zcuts[:-1])[:,None]/2+(zcuts[1:]-zcuts[:-1])[:,None]*snode/2
    zw=(zcuts[1:]-zcuts[:-1])[:,None]*sw/2*np.exp(-zs)
    angle=np.arange(n_angles)/n_angles
    cosine=np.cos(2*pi*angle)
    harmonic=np.arange(n_angles//2+1)
    coefficient=p[:,:,None]*np.sinc(p[:,:,None]*harmonic)
    cutoffs=sorted(set([max(1,int(s*n_angles)) for s in np.r_[np.geomspace(.005,.08,12),.10,.14,.21,.33,.5]]))
    # Trigger one low-radius width group and one high-radius group on nearby data levels.
    # For equal-pair profiles, process low x as well as high x.
    x=p[:,0]
    mid=np.maximum(np.abs(x-1/3),1e-7)
    groups=[]
    for q in (.002,.006,.014,.025,.05,.08,.12,.17,.22):
        low=x<=1/3-q
        high=x>=1/3+q
        regular=mid<q/3
        regular_wide=mid<q*.75
        for L,H in ((low,regular),(high,regular),(low,regular_wide),(high,regular_wide), (low,high),(high,low)):
            if L.any() and H.any():
                groups.append((L,H))
    # Remove identical choices and retain both high and low roles.
    unique={np.r_[L,H].tobytes():(L,H) for L,H in groups}
    groups=list(unique.values())
    assert groups
    masks=np.array([L for L,H in groups]+[H for L,H in groups],float)
    n=len(groups)
    total=0.
    max_gap=0.
    for zz,weight in zip(zs.ravel(),zw.ravel()):
        latent=(np.sqrt(t)-np.sqrt(rate*zz))**2/hvar
        kappa=(2*np.sqrt(rate*zz*t))/hvar
        full=np.sum(np.exp(-latent[:,:,None]+kappa[:,:,None]*(cosine-1))*wg[:,:,None],axis=1)
        best=0.
        for k in cutoffs:
            extracted=np.maximum(full-full[:,[k]],0.)
            transform=np.fft.rfft(extracted,axis=1)
            convolved=np.fft.irfft(transform[:,None,:]*coefficient,axis=2,n=n_angles)
            group = (masks @ convolved.reshape(len(p),-1)).reshape(2*n,3,n_angles)
            masses=group.mean(axis=2).sum(axis=1)
            normalized=np.divide(group,masses[:,None,None],out=np.zeros_like(group),where=masses[:,None,None]>1e-24)
            L,H=normalized[:n],normalized[n:]
            pair_lh=(L*H).sum(axis=1).mean(axis=1)
            pair_hh=(H*H).sum(axis=1).mean(axis=1)
            triple=(L*H*H).sum(axis=1).mean(axis=1)
            gap=np.maximum(0.,2*pair_lh+pair_hh-1-2*triple)
            highmass=masses[n:]
            gain=gap*highmass*np.minimum(highmass,masses[:n])
            best=max(best,np.max(gain))
            max_gap=max(max_gap,np.max(gap))
        total+=weight*best
    print(name,rate,n_angles,"groups",n,"triple loss",total,"best raw gap",max_gap,flush=True)
    return dict(name=name,rate=rate,n_angles=n_angles,triple_loss=total, max_gap=max_gap)


if __name__=="__main__":
    equal_files=("three_cell_equal_pair_aligned_refined_inputs.json","three_cell_equal_pair_aligned_inputs.json")
    data=[(n,json.loads((BASE/n).read_text())) for n in equal_files]
    joint=json.loads((BASE/"three_cell_compatible_polar_inputs.json").read_text())["witnesses"]
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles",type=int,default=256)
    parser.add_argument("--output",type=Path)
    options=parser.parse_args()
    order=options.angles
    assert order >= 128 and order % 2 == 0
    jobs=[(name,raw,rate,order) for name,raw in data for rate in (.97,.98)]
    jobs += [("opposite-transfer",raw,float(Fraction(raw["rate"])),order) for raw in joint]
    with ProcessPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(test,jobs))
    if options.output is not None:
        options.output.write_text(json.dumps(results,indent=2) + "\n")
