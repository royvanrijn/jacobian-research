import sys,io,contextlib,itertools
LEVEL=int(sys.argv[1]); sys.argv=[sys.argv[0],str(LEVEL)]
buf=io.StringIO()
with contextlib.redirect_stdout(buf): exec(open('lfam.py').read())
y=len(yc)
def rk(rows):
    return len(ech(list(rows)))
def matmul(P,Q):            # column convention: P∘Q
    out=[]
    for col in Q:
        w=0
        for i in range(y):
            if col>>i&1: w^=P[i]
        out.append(w)
    return out
def matpow(P,e):
    R=[1<<i for i in range(y)]
    for _ in range(e): R=matmul(P,R)
    return R
# (1) freeness: operators induced by elements of m on V
def act(b): return [coords(prod(b,v)) for v in yc]
ops=[act(b) for b in m]; ops=[g for g in ops if any(g)]
best=None
for g in ops:
    e=1; P=g
    while any(P): P=matmul(g,P); e+=1
    # g^e = 0, g^(e-1) != 0
    r=rk(matpow(g,e-1))
    if best is None or e>best[0]: best=(e,r,rk(g))
print('level',LEVEL,'| V dim',y,'| k =',kc)
if best: print('   Hecke action: an operator T with T^%d = 0 and rank T^%d = %d  => %s'%(best[0],best[0]-1,best[1],'two Jordan blocks of size %d: free of rank 2'%best[0] if (best[0]==kc and best[1]==2 and y==2*kc) else 'not of the free rank-2 shape'))
else: print('   Hecke action: the maximal ideal acts by zero on V')
# (2) alternating forms on V: components of the product map
pairs=[(i,j) for i in range(y) for j in range(i+1,y)]
forms=list(ech([sum((((prod(yc[i],yc[j])>>b)&1)<<idx) for idx,(i,j) in enumerate(pairs)) for b in range(n)]).values())
def gram(f):
    G=[0]*y
    for idx,(i,j) in enumerate(pairs):
        if f>>idx&1: G[i]|=1<<j; G[j]|=1<<i
    return G                 # rows; symmetric with zero diagonal
print('   alternating forms: a space of dim',len(forms))
if len(forms)==2 and y==4:
    members=[forms[0],forms[1],forms[0]^forms[1]]
    ranks=[rk(gram(f)) for f in members]
    print('   ranks of the three nonzero members over F2:',ranks)
    nd=[f for f in members if rk(gram(f))==4]
    w0=nd[0]; w1=[f for f in members if f!=w0][0]
    G0=gram(w0); G1=gram(w1)
    # T with w1(x,y)=w0(Tx,y):  G1 = T^t G0  => T^t = G1 G0^{-1}; work with row matrices
    # invert G0 (rows) over F2
    def inv(G):
        A=[G[i]|(1<<(y+i)) for i in range(y)]
        for c in range(y):
            p=next(i for i in range(c,y) if A[i]>>c&1); A[c],A[p]=A[p],A[c]
            for i in range(y):
                if i!=c and A[i]>>c&1: A[i]^=A[c]
        return [a>>y for a in A]
    def rmul(A,B):          # row-matrix product A*B
        out=[]
        for a in A:
            w=0
            for i in range(y):
                if a>>i&1: w^=B[i]
            out.append(w)
        return out
    Tt=rmul(G1,inv(G0))
    for c in (0,1):
        S=[Tt[i]^((1<<i) if c else 0) for i in range(y)]
        S2=rmul(S,S)
        print('   T - %d: rank %d, square zero: %s'%(c,rk(S),not any(S2)))
    # planes isotropic for w0 that are T-stable vs the seven tight planes
    def iso(p,G): return all(bin(G[i]&v).count('1')%2==0 for u in p for v in p for i in [None] if False) 
    def val(G,u,v):
        s=0
        for i in range(y):
            if u>>i&1: s^=bin(G[i]&v).count('1')&1
        return s
    allpl=set()
    for a in range(1,16):
        for b in range(a+1,16):
            allpl.add(tuple(sorted({a,b,a^b})))
    def stable(pl):
        sp=ech(list(pl))
        for v in pl:
            # column action of T = transpose of Tt
            w=0
            for i in range(y):
                if bin(Tt[i]&v).count('1')&1: w|=1<<i     # (Tt applied as rows gives (T^t v)); compute T v via transpose
            pass
        return None
    l0=[pl for pl in allpl if val(G0,pl[0],pl[1])==0]
    l01=[pl for pl in l0 if val(G1,pl[0],pl[1])==0]
    tight=set(tuple(sorted({p[0],p[1],p[0]^p[1]})) for p in planes)
    print('   planes isotropic for w0:',len(l0),'| also for w1:',len(l01),'| equal to the tight family:',set(l01)==tight)
