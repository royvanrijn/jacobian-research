"""Numerical pilot for spatially conditioned swaps of two independent copies."""
import argparse
import numpy as np
from scipy.special import gammainc, ndtri
from scipy.stats import qmc

U = np.array([[1.,0.],[-.5,np.sqrt(3)/2],[-.5,-np.sqrt(3)/2]])

def label(x, scenario):
    if scenario == "disk":
        return np.where((x*x).sum(1) < 2*np.log(1.5), 2, (x[:,1]>0).astype(int))
    theta = np.arctan2(x[:,1],x[:,0])
    if scenario == "six":
        theta = 2*theta
    if scenario == "defect":
        theta = np.where((x*x).sum(1) < 1., -theta, theta)
    return (np.floor((theta+np.pi/3)/(2*np.pi/3)).astype(int) % 3)

def competitor(x,z,a,b,probe):
    return np.where(np.sum((probe[a]-probe[b])*(x-z),axis=1)<0,b,a)

def means(rates,power,seeds):
    scenarios=["six","disk","defect","simplex"]
    output={(s,r,c):[] for s in scenarios for r in rates for c in ("probe","centroid")}
    for seed in range(seeds):
        n = ndtri(qmc.Sobol(8, scramble=True, seed=441+seed).random_base2(power))
        x,z,x0,z0 = n[:,0:2],n[:,2:4],n[:,4:6],n[:,6:8]
        for s in scenarios:
            a,b = label(x,s),label(z,s)
            centroid_directions = {
                "simplex": U,
                "defect": U * [1, 1 - 2*gammainc(1.5, 0.5)],
                "disk": np.array([[0, -1], [0, 1], [0, 0]]),
                "six": np.zeros_like(U),
            }
            methods = {"probe": U, "centroid": centroid_directions[s]}
            for c,weights in methods.items():
                swapped=competitor(x,z,a,b,weights)
                for r in rates:
                    xp=r*x+np.sqrt(1-r*r)*x0
                    zp=r*z+np.sqrt(1-r*r)*z0
                    ap,bp = label(xp,s),label(zp,s)
                    altered=competitor(xp,zp,ap,bp,weights)
                    change=np.mean((swapped==altered).astype(np.int8)-(a==ap))
                    output[s,r,c].append(change)
    for (s,r,c),scores in output.items():
        print(f"{s:7} {r:5.3f} {c:8} {np.mean(scores):+.8f} "
              f"{np.std(scores,ddof=1)/np.sqrt(seeds):.8f}",flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--power",type=int,default=19)
    parser.add_argument("--seeds",type=int,default=8)
    parser.add_argument("--rates",type=float,nargs="+",default=[.75,.79,.85,.9,.95])
    a=parser.parse_args()
    means(a.rates,a.power,a.seeds)
