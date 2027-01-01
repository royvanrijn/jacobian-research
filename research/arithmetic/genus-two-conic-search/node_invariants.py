"""Invariants under projective equivalence for quartets of ordinary nodes."""
from itertools import combinations
from fractions import Fraction
from pathlib import Path
from prepare import mons, mono
from collections import defaultdict

def tangent(c,p):
    H=[[0]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for m,k in zip(mons(6),c):
                v=m[i]*(m[j]-(i==j))*k
                if v: H[i][j]+=v*mono(p,[m[t]-(i==t)-(j==t) for t in range(3)])
    return H

def det(p,a,b):
    return sum(p[i]*(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]) for i in range(3))

def signature(c,nodes):
    keys=[]
    for p in nodes:
        H=tangent(c,p)
        def B(x,y):
            return sum(x[i]*H[i][j]*y[j] for i in range(3) for j in range(3))
        cuts=[]
        for a,b in combinations([q for q in nodes if q!=p],2):
            if det(p,a,b):
                R=B(a,a)*B(b,b)
                U=B(a,b)**2
                assert R!=U
                cuts.append(Fraction(U,R-U))
        keys.append(tuple(sorted(cuts)))
    return tuple(sorted(keys))
def data(d):
    return list(map(int,(d/'form').read_text().split())),[tuple(map(int,l.split())) for l in (d/'nodes').read_text().splitlines()]
if __name__=='__main__':
    sig=defaultdict(list)
    for p in sorted(Path('runs').glob('m*/conics')):
        key=signature(*data(p.parent))
        sig[key].append(p.parent.name)
    print(len(sig),'signatures',sum(map(len,sig.values())),'models')
    print([a for a in sig.values() if len(a)>1][:10])
