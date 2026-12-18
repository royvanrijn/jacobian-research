import json,sys,random,time
sys.path.insert(0,'.')
from reduce import reduce_space
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
G={ (x['Level'],x['Dim'],x['file']):x for x in json.load(open('/home/claude/kw/generic_rank.json'))}
def kernel(maps,s):
    """maps: list of s images (ints) for basis vectors e_0..e_{s-1}; return basis (masks) of the kernel."""
    piv={}; ker=[]
    for i in range(s):
        v=maps[i]; tag=1<<i
        while v:
            h=v.bit_length()-1
            if h in piv: a,b=piv[h]; v^=a; tag^=b
            else: piv[h]=(v,tag); break
        if not v: ker.append(tag)
    return ker
def in_span(basis,v):
    piv={}
    for b in basis:
        w=b
        while w:
            h=w.bit_length()-1
            if h in piv: w^=piv[h]
            else: piv[h]=w; break
    while v:
        h=v.bit_length()-1
        if h in piv: v^=piv[h]
        else: return False
    return True
def search(s,d,Pc,target,rng,restarts=400):
    def prod(x,y):
        w=0
        for i in range(s):
            if x>>i&1:
                for j in range(s):
                    if y>>j&1: w^=Pc[i][j]
        return w
    sq=[Pc[i][i] for i in range(s)]
    best=[]
    for _ in range(restarts):
        U=[]
        while True:
            maps=[]
            for i in range(s):
                img=sq[i]
                for k,u in enumerate(U): img|=prod(1<<i,u)<<((k+1)*d)
                maps.append(img)
            C=kernel(maps,s)
            ext=[c for c in C if not in_span(U,c)]
            if not ext: break
            # random element of C outside U
            while True:
                x=0
                for c in C:
                    if rng.random()<0.5: x^=c
                if x and not in_span(U,x): break
            U.append(x)
        if len(U)>len(best): best=U
        if len(best)>=target: break
    return best
rng=random.Random(7)
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size']: continue
    e,t,s,d,P=reduce_space(r['M'])
    Pc=[[sum(((P[k][i]>>j)&1)<<k for k in range(d)) for j in range(s)] for i in range(s)]
    target=s-g['generic']//2
    U=search(s,d,Pc,target,rng)
    print('level',r['Level'],'Dim',r['Dim'],'size',s,'generic',g['generic'],'needed square-zero dim',target,'found',len(U),'=> rank bound',2*(s-len(U)),'OK' if len(U)>=target else '')
# control: a few non-deficient algebras
print('controls (generic = size):')
c=0
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size'] and r['Dim'] in (8,16,18,24) and c<6:
        e,t,s,d,P=reduce_space(r['M'])
        Pc=[[sum(((P[k][i]>>j)&1)<<k for k in range(d)) for j in range(s)] for i in range(s)]
        U=search(s,d,Pc,s,rng,restarts=200)
        print('  level',r['Level'],'Dim',r['Dim'],'size',s,'largest square-zero subspace found',len(U),'(half =',s//2,')'); c+=1
