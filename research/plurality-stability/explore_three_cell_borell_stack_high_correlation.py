"""Paired floating-point test of the full averaged stack value near rho=1."""

import argparse
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

from explore_three_cell_borell_stacking import cone_posterior, j


def stack_value(p,q,r,n):
    value=(-1+4*np.sum(j(p,q,r,n),axis=1))/3
    for i in range(3):
        for k in range(3):
            if k!=i:
                value+=j(p[:,i],q[:,k],-r,n)/3
    return value


def compare(rate,s,twist,exponent,seed,source,modes,grid,j_nodes):
    points=ndtri(qmc.Sobol(4,scramble=True,seed=seed).random_base2(exponent))
    x=points[:,:2]
    y=rate*x+np.sqrt(1-rate**2)*points[:,2:]
    xy=np.concatenate((x,y))
    p,q=np.split(cone_posterior(xy,s,0,source,modes,grid),2)
    same=stack_value(p,q,rate,j_nodes)
    mirror=xy*np.array([1.,-1.])
    posterior=cone_posterior(np.concatenate((xy,mirror)),s,twist,source,modes,grid)
    direct,reverse=np.split(posterior,2)
    p,q=np.split(direct,2)
    a,b=np.split(reverse,2)
    twisted=(stack_value(p,q,rate,j_nodes)+stack_value(a,b,rate,j_nodes))/2
    print(rate,s,seed,"simplex",np.mean(same),"twist",np.mean(twisted),
          "paired gap",np.mean(twisted-same),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--rates",nargs="+",type=float,default=(.97,.98,.99,.995,.999))
    p.add_argument("--times",nargs="+",type=float,default=(.75,1,1.25))
    p.add_argument("--twist",type=float,default=.035)
    p.add_argument("--exponent",type=int,default=16)
    p.add_argument("--seeds",nargs="+",type=int,default=(1031,2027))
    p.add_argument("--source",type=int,default=230)
    p.add_argument("--modes",type=int,default=49)
    p.add_argument("--grid",type=int,default=130)
    p.add_argument("--correlation-nodes",type=int,default=80)
    args=p.parse_args()
    for r in args.rates:
        for s in args.times:
            for k in args.seeds:
                compare(r,s,args.twist,args.exponent,k,args.source,args.modes,args.grid,
                        args.correlation_nodes)
