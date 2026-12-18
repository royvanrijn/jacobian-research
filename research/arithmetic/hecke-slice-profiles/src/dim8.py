import json,itertools
D={r['Level']:r for r in json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))}
def rank(rows,n):
    rows=list(rows); rk=0
    for c in range(n):
        p=next((i for i in range(rk,len(rows)) if rows[i]>>c&1),None)
        if p is None: continue
        rows[rk],rows[p]=rows[p],rows[rk]
        for i in range(len(rows)):
            if i!=rk and rows[i]>>c&1: rows[i]^=rows[rk]
        rk+=1
    return rk
def table(lv):
    M=D[lv]['M']; assert len(M)==8 and D[lv]['hilb']==[1,4,3]
    # basis: 0=1, 1..4 = V, 5..7 = W ; product of V basis lands in W (bits 5..7)
    T=[[ (M[i][j]>>5) for j in range(1,5)] for i in range(1,5)]
    assert all(M[i][j]&0b11111==0 for i in range(1,5) for j in range(1,5))
    assert all(M[i][j]==0 for i in range(1,8) for j in range(5,8))
    return T
def bil(T,u,v):
    w=0
    for i in range(4):
        if u>>i&1:
            for j in range(4):
                if v>>j&1: w^=T[i][j]
    return w
def span(vs):
    S={0}
    for v in vs: S|={s^v for s in S}
    return S
def tensor_test(T):
    out=[]
    for f in range(1,16):                       # hyperplane U = ker f
        U=[v for v in range(1,16) if bin(v&f).count('1')%2==0]
        if any(bil(T,u,v) for u in U for v in U): continue
        t=next(v for v in range(1,16) if bin(v&f).count('1')%2==1)
        if bil(T,t,t): continue
        Ub=[]; 
        for u in U:
            if u not in span(Ub): Ub.append(u)
        img=[bil(T,t,u) for u in Ub]
        if rank(img,3)==3: out.append((f,t,Ub,img))
    return out
def forms(T):
    res=[]
    for mu in range(1,8):
        G=[sum(((bin(T[i][j]&mu).count('1')&1)<<j) for j in range(4)) for i in range(4)]
        res.append((mu,G,rank(G,4)))
    return res
names={1:'w1',2:'w2',4:'w3'}
def wstr(w): return '0' if w==0 else '+'.join(names[b] for b in (1,2,4) if w&b)
for lv in (4481,27673,11321,25409,2071,4087,4415):
    T=table(lv); F=forms(T); tt=tensor_test(T)
    sq0=sum(1 for v in range(1,16) if bil(T,v,v)==0)
    print(lv,'ranks of the 7 forms:',sorted(r for _,_,r in F),' nonzero v with v^2=0:',sq0,' tensor witnesses:',len(tt))
    if tt and lv==25409:
        f,t,Ub,img=tt[0]; print('   witness: U basis',[format(u,'04b') for u in Ub],'t',format(t,'04b'),'t*U ->',[format(w,'03b') for w in img])
json.dump({str(lv):table(lv) for lv in (4481,11321)},open('/home/claude/kw/dim8_tables.json','w'))
# simplest presentation: search GL4 x GL3 for sparsest table
def gl(n):
    out=[]
    for rows in itertools.product(range(1,1<<n),repeat=n):
        if rank(rows,n)==n: out.append(rows)
    return out
GL4=gl(4); GL3=gl(3)
def transform(T,g,h):
    # new V basis vectors g[0..3] (bitmasks in old basis); W coordinates changed by h (new coord k = parity(h[k]&w))
    N=[[0]*4 for _ in range(4)]
    for i in range(4):
        for j in range(i,4):
            w=bil(T,g[i],g[j]); nw=sum(((bin(h[k]&w).count('1')&1)<<k) for k in range(3))
            N[i][j]=N[j][i]=nw
    return N
def best(T):
    bestkey=None;bestN=None
    for g in GL4:
        raw=[[bil(T,g[i],g[j]) for j in range(4)] for i in range(4)]
        nz=sum(1 for i in range(4) for j in range(i,4) if raw[i][j])
        if bestkey is not None and nz>bestkey[0]: continue
        for h in GL3:
            N=[[sum(((bin(h[k]&raw[i][j]).count('1')&1)<<k) for k in range(3)) for j in range(4)] for i in range(4)]
            key=(nz,sum(bin(N[i][j]).count('1') for i in range(4) for j in range(i,4)))
            if bestkey is None or key<bestkey: bestkey=key;bestN=N
    return bestkey,bestN
for lv in (4481,11321):
    key,N=best(table(lv))
    print(lv,'sparsest table (nonzero products, total weight)=',key)
    v=['a','b','c','d']
    print('   ', '; '.join('%s%s=%s'%(v[i],v[j],wstr(N[i][j])) for i in range(4) for j in range(i,4) if N[i][j]))
    print('    ranks',sorted(r for _,_,r in forms(N)), ' forms:',[(wstr(mu),r) for mu,_,r in forms(N)])
