import json,subprocess,sys,random,time
import numpy as np, galois
def ech_add(piv,v,tag=0):
    while v:
        h=v.bit_length()-1
        if h in piv: pv,pt=piv[h]; v^=pv; tag^=pt
        else: piv[h]=(v,tag); return True
    return False
def reduce_space(M):
    """M[i][j] = coordinates (bitmask over basis 0..n-1, basis 0 = 1) of b_i*b_j.
    Returns e, t, s, d and P[k][i] = row masks of the k-th generator of the matrix space on m/soc."""
    n=len(M)
    def prod(u,v):
        w=0
        for i in range(n):
            if u>>i&1:
                for j in range(n):
                    if v>>j&1: w^=M[i][j]
        return w
    mb=[1<<i for i in range(1,n)]
    # m^2 basis
    piv={}; m2=[]
    for a in mb:
        for b in mb:
            w=prod(a,b)
            if ech_add(piv,w): pass
    m2=[v for v,_ in piv.values()]; d=len(m2); e=(n-1)-d
    # coordinates w.r.t. an echelon basis of m^2: use pivots, order them
    order=sorted(piv)                       # pivot bit -> index
    pidx={h:k for k,h in enumerate(order)}
    def m2coords(w):
        c=0
        while w:
            h=w.bit_length()-1; pv,_=piv[h]; c^=1<<pidx[h]; w^=pv
        return c
    # note: coordinates w.r.t. basis {piv vectors}: valid since each step removes the top bit using the pivot vector
    # socle: x in m with x*b=0 for all b in m
    rows=[]
    for a in mb:
        img=0
        for jj,b in enumerate(mb): img|=prod(a,b)<<(jj*n)
        rows.append(img)
    # kernel of a -> img : echelon with tags
    pv2={}; ker=[]
    for k,img in enumerate(rows):
        v=img; tag=1<<k
        while v:
            h=v.bit_length()-1
            if h in pv2: a,b=pv2[h]; v^=a; tag^=b
            else: pv2[h]=(v,tag); break
        if not v: ker.append(tag)          # tag = combination of mb indices in the socle
    t=len(ker)
    # complement of socle in m (in mb-index coordinates)
    pk={}
    for v in ker: ech_add(pk,v)
    comp=[]
    for k in range(n-1):
        if ech_add(pk,1<<k): comp.append(1<<k)
    s=len(comp); assert s==n-1-t
    def vec(c):                             # mb-index mask -> element mask
        return sum((1<<(i+1)) for i in range(n-1) if c>>i&1)
    cv=[vec(c) for c in comp]
    Pc=[[m2coords(prod(cv[i],cv[j])) for j in range(s)] for i in range(s)]
    P=[[sum(((Pc[i][j]>>k)&1)<<j for j in range(s)) for i in range(s)] for k in range(d)]
    return e,t,s,d,P
def f2dist(s,d,P):
    inp='%d %d\n'%(s,d)+'\n'.join(' '.join('%x'%x for x in blk) for blk in P)+'\n'
    return list(map(int,subprocess.run(['./prof2'],input=inp,capture_output=True,text=True,check=True).stdout.split()))
def profile_from(n,e,dist):
    prof=[0]*(n+1); prof[0]=1; prof[1]=1; prof[2]=2*(2**e-1)
    for r,c in enumerate(dist):
        if r==0: assert c==1; continue
        prof[r+2]+=c*2**(e+1)
    return prof
_GF={}
def maxrank_ext(s,d,P,k,trials,rng):
    GF=_GF.setdefault(k,galois.GF(2**k))
    Parr=np.array([[[(P[kk][i]>>j)&1 for j in range(s)] for i in range(s)] for kk in range(d)],dtype=np.int64)
    best=0
    for _ in range(trials):
        z=np.array([rng.randrange(2**k) for _ in range(d)],dtype=np.int64)
        G=np.bitwise_xor.reduce(Parr*z[:,None,None],axis=0)
        best=max(best,int(np.linalg.matrix_rank(GF(G))))
        if best==s: break
    return best
