import sys,io,contextlib,itertools
LEVEL=int(sys.argv[1]); sys.argv=[sys.argv[0],str(LEVEL)]
buf=io.StringIO()
with contextlib.redirect_stdout(buf): exec(open('lfam.py').read())
y=len(yc)
def rk(rows): return len(ech(list(rows)))
# Hecke operators on V (column convention: op[j] = image of basis vector j)
def act(b): return [coords(prod(b,v)) for v in yc]
ops=[g for g in (act(b) for b in m) if any(g)]
def comp(P,Q): 
    out=[]
    for col in Q:
        w=0
        for i in range(y):
            if col>>i&1: w^=P[i]
        out.append(w)
    return out
# pick H with maximal nilpotency
def nil(g):
    e=1;P=g
    while any(P): P=comp(g,P); e+=1
    return e
H=max(ops,key=nil); k=nil(H)
# form space on V: functionals lambda -> Gram rows G[i] (bit j = lambda(yc_i*yc_j))
pairs=[(i,j) for i in range(y) for j in range(i+1,y)]
fvecs=list(ech([sum((((prod(yc[i],yc[j])>>b)&1)<<idx) for idx,(i,j) in enumerate(pairs)) for b in range(n)]).values())
def gram(f):
    Gm=[0]*y
    for idx,(i,j) in enumerate(pairs):
        if f>>idx&1: Gm[i]|=1<<j; Gm[j]|=1<<i
    return Gm
def flat(Gm): return sum(((Gm[i]>>j)&1)<<idx for idx,(i,j) in enumerate(pairs))
members=[]
for bits in range(1,1<<len(fvecs)):
    f=0
    for i in range(len(fvecs)):
        if bits>>i&1: f^=fvecs[i]
    members.append(f)
nd=[f for f in members if rk(gram(f))==y]
print('level',LEVEL,'| V dim',y,'| k',k,'| form space dim',len(fvecs),'| nondegenerate members:',len(nd),'of',len(members))
B=gram(nd[0])
def val(Gm,u,v):
    s=0
    for i in range(y):
        if u>>i&1: s^=bin(Gm[i]&v).count('1')&1
    return s
# forms B(H^i x, y)
Hp=[1<<i for i in range(y)]; span=[]; allin=True
fp=ech(fvecs)
for i in range(k):
    Gi=[sum((val(B,Hp[a],1<<b))<<b for b in range(y)) for a in range(y)]     # Gi[a] bit b = B(H^i e_a, e_b)
    sym=all(((Gi[a]>>b)&1)==((Gi[b]>>a)&1) for a in range(y) for b in range(y)); alt=all(not (Gi[a]>>a)&1 for a in range(y))
    f=flat(Gi); span.append(f); allin&=inspan(fp,f)
    print('   B(H^%d x,y): rank %d, alternating %s, lies in the form space: %s'%(i,rk(Gi),sym and alt,inspan(fp,f)))
    Hp=[sum((1<<r) for r in range(y) if (comp(H,[v])[0]>>r)&1) for v in Hp]
print('   these span dim',len(ech(span)),'of',len(fvecs),'=> pencil recovers the whole Hecke action:',len(ech(span))==len(fvecs) and allin)
if y==4:
    # pencil operator from the rank-2 member and comparison with H
    w1=[f for f in members if rk(gram(f))==2][0]; G1=gram(w1)
    same=all(val(G1,1<<a,1<<b)==val(B,comp(H,[1<<a])[0],1<<b) for a in range(y) for b in range(y))
    print('   rank-2 member equals B(Hx,y) for the Hecke operator H:',same)
