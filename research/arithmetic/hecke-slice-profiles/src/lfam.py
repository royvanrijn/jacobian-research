import json,sys,random,subprocess,itertools,collections
exec(open('pencil.py').read().split("rng=random.Random(3); res=[]")[0])
LEVEL=int(sys.argv[1]) if len(sys.argv)>1 else 21737
r=[r for r in D if r['Level']==LEVEL and (r['Level'],r['Dim'],r['file']) in G and G[(r['Level'],r['Dim'],r['file'])]['generic']<G[(r['Level'],r['Dim'],r['file'])]['size']][0]
g=G[(r['Level'],r['Dim'],r['file'])]
M=r['M']; n=len(M); gen=g['generic']; s=g['size']; t=n-1-s; T=s-gen//2+t
def prod(x,y):
    w=0
    for i in range(n):
        if x>>i&1:
            for j in range(n):
                if y>>j&1: w^=M[i][j]
    return w
m=[1<<i for i in range(1,n)]
def cand(U,space=m):
    imgs=[prod(a,a)|sum(prod(a,b)<<((k+1)*n) for k,b in enumerate(U)) for a in space]
    return kernel_tagged(imgs,space)
soc=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(m)) for a in m],m)
rng=random.Random(3)
Kpiv=ech(soc)
for _ in range(4000):
    l=rng.getrandbits(n)
    imgs=[sum(((bin(l&M[i][j]).count('1')&1)<<j) for j in range(1,n)) for i in range(1,n)]
    ker=kernel_tagged(imgs,m)
    if (n-1)-len(ker)==gen:
        for v in ker:
            while v:
                h=v.bit_length()-1
                if h in Kpiv: v^=Kpiv[h]
                else: Kpiv[h]=v; break
J=list(Kpiv.values())
while True:
    X=cand(J); R=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(X)) for a in X],X)
    Rp=ech(J+R)
    if len(Rp)==len(J): break
    J=list(Rp.values())
def complement(sub,sup):
    P=dict(ech(sub)); comp=[]
    for x in sup:
        v=x
        while v:
            h=v.bit_length()-1
            if h in P: v^=P[h]
            else: P[h]=v; comp.append(x); break
    return comp
def run_iso(q,yb,k,lst=False):
    y=len(yb); inp='%d %d %d\n'%(q,y,k)+'\n'.join(' '.join('%x'%prod(a,b) for b in yb) for a in yb)+'\n'
    out=subprocess.run(['./iso4']+(['list'] if lst else []),input=inp,capture_output=True,text=True,check=True).stdout
    return out
X=cand(J); yb=complement(J,X); k=T-len(J)
print('level',LEVEL,'core',len(J),'free',len(yb),'needed',k)
lst=run_iso(2,yb,k,True).strip().split('\n')
ideals=[]
for line in lst:
    I=list(J)
    for vec in line.split():
        x=0
        for j,ch in enumerate(vec):
            if ch=='1': x^=yb[j]
        I.append(x)
    assert len(ech(I))==T and all(prod(a,b)==0 for a in I for b in I)
    ideals.append(I)
print('tight ideals over F2:',len(ideals))
def inter(A,B):
    rows=[(a<<n)|a for a in A]+[(b<<n) for b in B]; piv={}; out=[]
    for v in rows:
        while v>>n:
            h=v.bit_length()-1
            if h in piv: v^=piv[h]
            else: piv[h]=v; break
        if v and not v>>n: out.append(v)
    return list(ech(out).values())
C=ideals[0]
for I in ideals[1:]: C=inter(C,I)
print('common intersection C: dim',len(C),' (tight dim',T,')')
XC=cand(C); yc=complement(C,XC); kc=T-len(C)
print('quotient: dim of {v: v^2=0, vC=0}/C =',len(yc),'; planes of dim',kc)
omega=len(ech([sum(((prod(yc[i],yc[j])>>b)&1)<<idx for idx,(i,j) in enumerate([(i,j) for i in range(len(yc)) for j in range(i+1,len(yc))])) for b in range(n)])); print('alternating forms on the quotient span a space of dim',omega,'inside dim',len(yc)*(len(yc)-1)//2)
c2=int(run_iso(2,yc,kc)); print('isotropic %d-planes in the quotient over F2:'%kc,c2)
c4=int(run_iso(4,yc,kc)) if len(yc)<=9 else None; print('isotropic %d-planes in the quotient over F4:'%kc,c4)
if len(yb)<=9:
    full4=int(run_iso(4,yb,k)); print('all tight ideals over F4 (through the core only):',full4)
# configuration over F2 inside the quotient
Cp=ech(C)
def coords(v):      # coordinates in yc basis modulo C
    P=dict(Cp); # reduce v modulo C, then express in yc
    basis=[]; 
    piv={}
    for idx,b in enumerate(yc):
        w=b; tag=1<<idx
        # reduce modulo C first
        while w:
            h=w.bit_length()-1
            if h in P: w^=P[h]
            elif h in piv: a,bb=piv[h]; w^=a; tag^=bb
            else: piv[h]=(w,tag); break
    w=v; tag=0
    while w:
        h=w.bit_length()-1
        if h in P: w^=P[h]
        elif h in piv: a,bb=piv[h]; w^=a; tag^=bb
        else: return None
    return tag
planes=[]
for I in ideals:
    vs=[coords(x) for x in I]; assert None not in vs
    planes.append(list(ech([v for v in vs if v]).values()))
assert all(len(p)==kc for p in planes)
def idim(a,b): return len(a)+len(b)-len(ech(a+b))
pw=collections.Counter(idim(planes[i],planes[j]) for i in range(len(planes)) for j in range(i+1,len(planes)))
print('pairwise intersection dims of the planes:',dict(pw))
print('span of all planes: dim',len(ech([v for p in planes for v in p])),'of',len(yc))
if kc==2:
    y=len(yc); pl=[]
    for a,b in planes:
        v=0; idx=0
        for i in range(y):
            for j in range(i+1,y):
                if ((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1)): v|=1<<idx
                idx+=1
        pl.append(v)
    print('span of Pluecker coordinates: dim',len(ech(pl)),'(7 points; a linear plane would give 3)')
    pts=collections.Counter()
    for a,b in planes:
        for v in (a,b,a^b): pts[v]+=1
    print('nonzero vectors covered:',len(pts),'multiplicities',dict(collections.Counter(pts.values())))
