import json,sys,random,time
sys.path.insert(0,'.')
from reduce import reduce_space
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
G={ (x['Level'],x['Dim'],x['file']):x for x in json.load(open('/home/claude/kw/generic_rank.json'))}
def rank_and_kernel(rows,s):
    """rows: s row masks (s bits). returns rank and kernel basis (row vectors x with x*G=0)."""
    piv={}; ker=[]
    for i in range(s):
        v=rows[i]; tag=1<<i
        while v:
            h=v.bit_length()-1
            if h in piv: a,b=piv[h]; v^=a; tag^=b
            else: piv[h]=(v,tag); break
        if not v: ker.append(tag)
    return s-len(ker),ker
def span_add(piv,v):
    while v:
        h=v.bit_length()-1
        if h in piv: v^=piv[h]
        else: piv[h]=v; return True
    return False
rng=random.Random(11); out=[]
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size']: continue
    n=r['Dim']; e,t,s,d,P=reduce_space(r['M'])
    Pc=[[sum(((P[k][i]>>j)&1)<<k for k in range(d)) for j in range(s)] for i in range(s)]
    gen=g['generic']; u=s-gen//2
    # random F_2 points: look for rank = generic rank, collect kernels
    piv={}; cert=None; hits=0; tries=0
    while tries<20000 and (len(piv)<u or hits<50):
        tries+=1
        mu=rng.getrandbits(d)
        rows=[0]*s
        for k in range(d):
            if mu>>k&1:
                Pk=P[k]
                for i in range(s): rows[i]^=Pk[i]
        rk,ker=rank_and_kernel(rows,s)
        assert rk<=gen
        if rk==gen:
            hits+=1
            if cert is None: cert=mu
            for v in ker: span_add(piv,v)
    U=list(piv.values())
    def prod(x,y):
        w=0
        for i in range(s):
            if x>>i&1:
                for j in range(s):
                    if y>>j&1: w^=Pc[i][j]
        return w
    sqz=all(prod(a,b)==0 for a in U for b in U)
    out.append(dict(Level=r['Level'],file=r['file'],Dim=n,size=s,generic=gen,need=u,kernel_span=len(U),square_zero=sqz,
                    f2_point_of_generic_rank=('%x'%cert if cert is not None else None),params=d,max_rank_hits=hits,samples=tries,U=['%x'%v for v in U]))
    print('level',r['Level'],'Dim',n,'size',s,'generic',gen,'| dim U needed',u,'| span of kernels',len(U),'square-zero',sqz,'| unique U:',len(U)==u and sqz,'| F2 point of generic rank found:',cert is not None,'(%d of %d samples)'%(hits,tries))
json.dump(out,open('/home/claude/kw/canonical_U.json','w'))
