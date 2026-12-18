import json,sys,random
exec(open('certs.py').read().split("rng=random.Random(5)")[0])
rng=random.Random(99)
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size'] or CU[key]['kernel_span']==g['size']-g['generic']//2: continue
    M=r['M']; n=len(M); gen=g['generic']; s=g['size']; t=n-1-s; u=s-gen//2
    def prod(x,y):
        w=0
        for i in range(n):
            if x>>i&1:
                for j in range(n):
                    if y>>j&1: w^=M[i][j]
        return w
    m=[1<<i for i in range(1,n)]
    soc=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(m)) for a in m],m)
    found=set(); inter=None
    for _ in range(300):
        I=list(soc)
        while True:
            imgs=[prod(a,a)|sum(prod(a,b)<<((k+1)*n) for k,b in enumerate(I)) for a in m]
            C=kernel_tagged(imgs,m); pI=ech(I)
            if all(inspan(pI,c) for c in C): break
            while True:
                x=0
                for c in C:
                    if rng.random()<.5: x^=c
                if x and not inspan(pI,x): break
            I.append(x)
        if len(I)==u+t:
            # canonical form: fully reduced echelon
            p=ech(I); hs=sorted(p,reverse=True)
            for h in hs:
                for h2 in hs:
                    if h2!=h and p[h2]>>h&1: p[h2]^=p[h]
            found.add(tuple(sorted(p.values())))
        if len(found)>=40: break
    # intersection dimension of the ideals found
    def intersect(A,B):
        # dim of intersection via dim A + dim B - dim(A+B), return basis by brute force of small dims is costly; just dim
        return len(A)+len(B)-len(ech(list(A)+list(B)))
    fl=list(found)
    mind=min((intersect(fl[0],x) for x in fl[1:]),default=len(fl[0]))
    print('level',r['Level'],'Dim',n,'distinct maximal square-zero ideals found:',len(found),'| ideal dim',u+t,'| smallest pairwise intersection with the first',mind,'| kernel-span core + socle',CU[key]['kernel_span']+t)
