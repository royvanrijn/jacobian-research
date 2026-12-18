import json,sys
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
def dim(vs): return len(ech(vs))
def contains(piv,v):
    while v:
        h=v.bit_length()-1
        if h in piv: v^=piv[h]
        else: return False
    return True
def analyse(r):
    M=r['M']; n=len(M)
    def prod(u,v):
        w=0
        for i in range(n):
            if u>>i&1:
                for j in range(n):
                    if v>>j&1: w^=M[i][j]
        return w
    m=[1<<i for i in range(1,n)]
    powers=[m]
    while True:
        nxt=list(ech([prod(a,b) for a in powers[-1] for b in m]).values())
        if not nxt: break
        powers.append(nxt)
    def ann(I):   # {x in m : x*I = 0}
        piv={}; ker=[]
        for k,a in enumerate(m):
            img=0
            for jj,b in enumerate(I): img|=prod(a,b)<<(jj*n)
            v=img; tag=a
            while v:
                h=v.bit_length()-1
                if h in piv: x,y=piv[h]; v^=x; tag^=y
                else: piv[h]=(v,tag); break
            if not v: ker.append(tag)
        return ker
    soc=ann(m); t=len(soc); s=n-1-t
    out=[]
    for j in range(1,len(powers)+1):
        I=ann(powers[j-1])                      # Ann(m^j), an ideal
        sqz=all(prod(a,b)==0 for a in I for b in I)
        out.append((j,len(I)-t,sqz))
    return s,out
for r in D:
    key=(r['Level'],r['Dim'],r['file']); g=G[key]
    if g['generic']==g['size']: continue
    s,out=analyse(r); target=s-g['generic']//2
    hit=[(j,u) for j,u,sqz in out if sqz and u>=target]
    best=max([(u,j) for j,u,sqz in out if sqz],default=None)
    print('level',r['Level'],'Dim',r['Dim'],'size',s,'needed',target,'| largest square-zero Ann(m^j): dim mod soc',best[0] if best else None,'at j=',best[1] if best else None,'| explains:',bool(hit))
