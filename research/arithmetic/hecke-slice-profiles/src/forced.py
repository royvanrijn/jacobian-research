import json,sys,random
exec(open('pencil.py').read().split("rng=random.Random(3); res=[]")[0])
TI={x['Level']:x for x in json.load(open('/home/claude/kw/tight_ideals.json'))}
CERT={c['level']:c for c in json.load(open('/home/claude/kw/singular_factor_certificates.json'))['certificates']}
rng=random.Random(2026); out=[]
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
    def cand(U):
        imgs=[prod(a,a)|sum(prod(a,b)<<((k+1)*n) for k,b in enumerate(U)) for a in m]
        return kernel_tagged(imgs,m)
    soc=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(m)) for a in m],m)
    J=list(ech(soc).values()); passes=0; first=None
    lams=[int(CERT[r['Level']]['functional_hex'],16)]+[rng.getrandbits(n) for _ in range(1500)]
    while True:
        passes+=1; before=len(J)
        X=cand(J)
        # rule 1: elements of X killing all of X
        R=kernel_tagged([sum(prod(a,b)<<(jj*n) for jj,b in enumerate(X)) for a in X],X)
        J=list(ech(J+R).values())
        X=cand(J)
        # complement basis of J in X
        P=dict(ech(J)); comp=[]
        for x in X:
            v=x
            while v:
                h=v.bit_length()-1
                if h in P: v^=P[h]
                else: P[h]=v; comp.append(x); break
        y=len(comp); k=T-len(J)
        if k>0 and y>0:
            pr=[[prod(a,b) for b in comp] for a in comp]
            add=[]
            for l in lams:
                rows=[sum(((bin(l&pr[i][j]).count('1')&1)<<j) for j in range(y)) for i in range(y)]
                ker=kernel_tagged(rows,[1<<i for i in range(y)])
                rk=y-len(ker)
                assert rk<=2*(y-k), (r['Level'],rk,y,k)
                if rk==2*(y-k):
                    for c in ker:
                        x=0
                        for i in range(y):
                            if c>>i&1: x^=comp[i]
                        add.append(x)
            J=list(ech(J+add).values())
        if first is None: first=len(J)
        if len(J)==before: break
    ti=TI[r['Level']]
    dimC=T if ti['tight_ideals']==1 else ti['core']+(ti['common_extra'] or 0)
    assert all(prod(a,b)==0 for a in J for b in J)
    out.append(dict(Level=r['Level'],Dim=n,tight=T,old_core=ti['core'],forced_core=len(J),common_intersection=dimC,exhaustive_over_extensions=(len(J)==dimC)))
    print('level',r['Level'],'Dim',n,'| tight',T,'| old core',ti['core'],'| after first pass',first,'| forced core',len(J),'| F2 common intersection',dimC,'| reaches it:',len(J)==dimC,'| tight ideals over F2:',ti['tight_ideals'])
json.dump(out,open('/home/claude/kw/forced_core.json','w'))
