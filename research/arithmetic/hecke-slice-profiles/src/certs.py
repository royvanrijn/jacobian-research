import json,sys,random
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
G={ (x['Level'],x['Dim'],x['file']):x for x in json.load(open('/home/claude/kw/generic_rank.json'))}
CU={ (x['Level'],x['Dim'],x['file']):x for x in json.load(open('/home/claude/kw/canonical_U.json'))}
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
def rank(rows):
    return len(ech(rows))
rng=random.Random(5); certs=[]
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size']: continue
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
    assert len(soc)==t
    # square-zero ideal: greedy from the socle, restart until target
    best=None
    for _ in range(600):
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
        if best is None or len(I)>len(best): best=I
        if len(best)>=u+t: break
    I=best; pI=ech(I)
    assert len(I)==u+t and all(prod(a,b)==0 for a in I for b in I)
    is_ideal=all(inspan(pI,prod(a,b)) for a in m for b in I)
    # functional with slice rank generic+2
    lam=None
    for _ in range(200000):
        l=rng.getrandbits(n)
        rows=[sum(((bin(l&M[i][j]).count('1')&1)<<j) for j in range(n)) for i in range(n)]
        if rank(rows)==gen+2: lam=l; break
    assert lam is not None
    # descriptors of A/I
    q=n-len(I)
    gens=len(I)-rank([prod(a,b) for a in m for b in I])          # dim I/mI
    certs.append(dict(level=r['Level'],source_file=r['file'],dim=n,embedding_dim=r['EmbDim'],nil_order=r['NilO'],socle_dim=t,matrix_size=s,generic_rank=gen,
        top_slice_rank=gen+2,type_bound=n-2,ideal_dim=len(I),ideal_is_ideal=is_ideal,ideal_min_generators=gens,quotient_dim=q,
        unique_by_kernel_span=(CU[key]['kernel_span']==u),kernel_span_dim=CU[key]['kernel_span'],
        functional_hex='%x'%lam,ideal_basis_hex=['%x'%v for v in I],multiplication_table_hex=[['%x'%x for x in row] for row in M]))
    print('level',r['Level'],'Dim',n,'top slice rank',gen+2,'of bound',n-2,'| ideal dim',len(I),'ideal:',is_ideal,'generators',gens,'| A/I dim',q,'| unique:',CU[key]['kernel_span']==u)
json.dump(dict(convention='Basis index 0 is the unit; an element or functional is a bit mask over basis indices (hex). multiplication_table_hex[i][j] is b_i*b_j. Checks: ideal_basis spans a subspace I of the maximal ideal containing the socle with I*I=0; the functional has slice rank top_slice_rank; any square-zero I gives top slice rank <= 2 + 2*(dim m - dim I).',certificates=certs),open('/home/claude/kw/singular_factor_certificates.json','w'))
print(len(certs),'certificates written')
