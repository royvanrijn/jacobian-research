import json,sys,random,itertools
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
G={ (x['Level'],x['Dim'],x['file']):x for x in json.load(open('/home/claude/kw/generic_rank.json'))}
def ech(vs):
    piv={}
    for v in vs:
        while v:
            h=v.bit_length()-1
            if h in piv: v^=piv[h]
            else: piv[h]=v; break
    return piv
def inspan(piv,v):
    while v:
        h=v.bit_length()-1
        if h in piv: v^=piv[h]
        else: return False
    return True
def kernel_tagged(imgs,tags):
    piv={}; ker=[]
    for img,tag in zip(imgs,tags):
        v=img
        while v:
            h=v.bit_length()-1
            if h in piv: a,b=piv[h]; v^=a; tag^=b
            else: piv[h]=(v,tag); break
        if not v: ker.append(tag)
    return ker
rng=random.Random(3); res=[]
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size']: continue
    M=r['M']; n=len(M); gen=g['generic']; s=g['size']; t=n-1-s; T=s-gen//2+t
    def prod(x,y):
        w=0
        for i in range(n):
            if x>>i&1:
                for j in range(n):
                    if y>>j&1: w^=M[i][j]
        return w
    m=[1<<i for i in range(1,n)]
    def cand(U,space=m):      # {x in span(space): x^2=0 and x*U=0}
        imgs=[prod(a,a)|sum(prod(a,b)<<((k+1)*n) for k,b in enumerate(U)) for a in space]
        return kernel_tagged(imgs,space)
    soc=cand(m) ; soc=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(m)) for a in m],m)
    # kernel span from sampled F_2 functionals of maximal slice rank
    Kpiv=ech(soc); hits=0
    for _ in range(4000):
        l=rng.getrandbits(n)
        imgs=[sum(((bin(l&M[i][j]).count('1')&1)<<j) for j in range(1,n)) for i in range(1,n)]
        ker=kernel_tagged(imgs,m)
        if (n-1)-len(ker)==gen:            # Gram rank on m equals generic rank
            hits+=1
            for v in ker:
                while v:
                    h=v.bit_length()-1
                    if h in Kpiv: v^=Kpiv[h]
                    else: Kpiv[h]=v; break
    J=list(Kpiv.values()); dK=len(J)
    assert all(prod(a,b)==0 for a in J for b in J)
    # radical closure
    while True:
        X=cand(J)
        R=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(X)) for a in X],X)   # x in X with x*X=0
        Rp=ech(J+R)
        if len(Rp)==len(J): break
        J=list(Rp.values())
    X=cand(J); y=len(ech(X))-len(J); k=T-len(J)
    info=dict(Level=r['Level'],Dim=n,tight=T,kernel_span=dK,core=len(J),need=k,free=y)
    # exhaustive count of isotropic k-subspaces of X/J when small
    count=None
    if k==0: count=1
    elif k==1: count=2**y-1
    else:
        Jp=ech(J); comp=[]
        P=dict(Jp)
        for x in X:
            v=x
            while v:
                h=v.bit_length()-1
                if h in P: v^=P[h]
                else: P[h]=v; comp.append(x); break
        yb=comp; assert len(yb)==y
        if y<=22:
            # pairwise product table on complement basis (products are well defined mod nothing: J*X=0)
            zero=[[prod(a,b)==0 for b in yb] for a in yb]
            pr=[[prod(a,b) for b in yb] for a in yb]
            def vprod(u,v):
                w=0
                for i in range(y):
                    if u>>i&1:
                        for j in range(y):
                            if v>>j&1: w^=pr[i][j]
                return w
            count=0; nodes=0; FOUND=[]
            def rec(W,pivs,minp):
                global count,nodes,FOUND
                nodes+=1
                if nodes>3_000_000: raise TimeoutError
                if len(W)==k: count+=1; FOUND.append(list(W)); return
                need=k-len(W)
                for p in range(minp-1,need-2,-1):      # pivot position p (0-based), must leave room for need-1 more below
                    free=[j for j in range(p+1,y) if j not in pivs]
                    for bits in range(1<<len(free)):
                        x=1<<p
                        for b,j in enumerate(free):
                            if bits>>b&1: x|=1<<j
                        if all(vprod(x,w)==0 for w in W):
                            rec(W+[x],pivs|{p},p)
            try:
                rec([],set(),y)
            except TimeoutError: count=None
    common=None
    if count and k>=1 and count>1 and k>1:
        def inter(A,B):
            # Zassenhaus: intersection of two subspaces of F_2^y
            rows=[(a<<y)|a for a in A]+[(b<<y) for b in B]; piv={}; out=[]
            for v in rows:
                while v>>y:
                    h=v.bit_length()-1
                    if h in piv: v^=piv[h]
                    else: piv[h]=v; break
                if v and not v>>y: out.append(v)
            return list(ech(out).values())
        cur=FOUND[0]
        for W in FOUND[1:]: cur=inter(cur,W)
        common=len(cur)
    elif k==1 and count>1: common=0
    info['common_extra']=common
    info['tight_ideals']=count; res.append(info)
    info['common_extra']=info.get('common_extra');print('level',r['Level'],'Dim',n,'| tight dim',T,'| kernel span+soc',dK,'| canonical core',len(J),'| still needed',k,'| free directions',y,'| tight ideals:',count,'| their common part beyond the core:',info.get('common_extra'),'of',k)
json.dump(res,open('/home/claude/kw/tight_ideals.json','w'))
