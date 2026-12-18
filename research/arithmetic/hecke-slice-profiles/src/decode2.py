# Decode Kilford-Wiese stored local algebras over GF(2) (residue degree 1) and check invariants.
import json, sys, itertools, math, time
def monos_of_degree(e,d,order):
    L=[t for t in itertools.product(range(d+1),repeat=e) if sum(t)==d]
    L.sort(reverse=True)            # lex descending: x1^d first
    if order=='lexasc': L.reverse()
    if order=='revvars': L=sorted(L,key=lambda t:t[::-1],reverse=True)
    return L
class Ech:
    def __init__(s): s.piv={}
    def nf(s,v):
        res=0
        while v:
            h=v.bit_length()-1
            p=s.piv.get(h)
            if p is None: res|=1<<h; v^=1<<h
            else: v^=p
        return res
    def add(s,v):
        while v:
            h=v.bit_length()-1
            p=s.piv.get(h)
            if p is None: s.piv[h]=v; return True
            v^=p
        return False
def decode(rec,order='lexdesc',verbose=False):
    e,N=rec['EmbDim'],rec['NilO']
    mon=[]; idx={}
    bydeg={}
    for d in range(N+1):
        bydeg[d]=monos_of_degree(e,d,order)
        for t in bydeg[d]: idx[t]=len(mon); mon.append(t)
    def mulvec(t,v):
        out=0
        while v:
            h=v.bit_length()-1; v^=1<<h
            u=tuple(a+b for a,b in zip(t,mon[h]))
            j=idx.get(u)
            if j is not None: out^=1<<j
        return out
    lowmons=[t for d in range(N+1) for t in bydeg[d]]
    J=Ech(); S=[idx[t] for t in bydeg[1]]
    rel={(d,i):v for d,i,v in rec['rels']}
    used=0; bad=[]
    def inSpan(m):
        E=Ech()
        for s in S: E.add(J.nf(1<<s))
        return not E.add(J.nf(1<<m)) if True else None
    for d in range(2,N+1):
        Sred=None
        for i,t in enumerate(bydeg[d],1):
            m=idx[t]
            if (d,i) in rel:
                v=rel[(d,i)]; used+=1
                if len(v)!=len(S): bad.append((d,i,len(v),len(S))); return None,bad
                r=1<<m
                for c,sidx in zip(v,S):
                    if c!='0':
                        assert c=='1'; r^=1<<sidx
                mind=min(sum(mon[h]) for h in range(r.bit_length()) if r>>h&1)
                for dd in range(0,N-mind+1):
                    for tt in bydeg[dd]:
                        J.add(mulvec(tt,r))
                Sred=None
            else:
                if Sred is None:
                    Sred=Ech()
                    for s in S: Sred.add(J.nf(1<<s))
                w=J.nf(1<<m)
                if Sred.add(w): S.append(m)
    if used!=len(rel): bad.append(('unused',len(rel)-used))
    B=[idx[(0,)*e]]+S
    return (mon,idx,J,B,bydeg),bad
def structure(dec,e,N):
    mon,idx,J,B,bydeg=dec
    n=len(B)
    nfB=[J.nf(1<<b) for b in B]
    # coordinates: echelon with tracking
    rows=[]  # (vec, combo)
    piv={}
    for k,v in enumerate(nfB):
        c=1<<k
        while v:
            h=v.bit_length()-1
            if h in piv: pv,pc=piv[h]; v^=pv; c^=pc
            else: piv[h]=(v,c); break
        if not v: return None
    def coords(v):
        c=0
        while v:
            h=v.bit_length()-1
            if h not in piv: return None
            pv,pc=piv[h]; v^=pv; c^=pc
        return c
    def mul(a,b):
        u=tuple(x+y for x,y in zip(mon[a],mon[b])); j=idx.get(u)
        return 0 if j is None else J.nf(1<<j)
    M=[[coords(mul(B[i],B[j])) for j in range(n)] for i in range(n)]
    if any(x is None for r in M for x in r): return None
    return M
def lin_rank(vs):
    E=Ech(); return sum(E.add(v) for v in vs)
def invariants(M):
    n=len(M)
    def prod(u,v):
        w=0
        for i in range(n):
            if u>>i&1:
                for j in range(n):
                    if v>>j&1: w^=M[i][j]
        return w
    basis=[1<<i for i in range(n)]
    # associativity / commutativity
    ok=all(M[i][j]==M[j][i] for i in range(n) for j in range(n)) and all(prod(prod(a,b),c)==prod(a,prod(b,c)) for a in basis for b in basis for c in basis) if n<=24 else True
    m=basis[1:]                       # maximal ideal: basis elements other than 1 (all nilpotent monomials)
    powers=[m]; dims=[lin_rank(m)]
    while dims[-1]>0 and len(dims)<80:
        nxt=[prod(a,b) for a in powers[-1] for b in m]
        E=Ech(); nb=[v for v in nxt if E.add(v)]
        powers.append(list(E.piv.values())); dims.append(len(E.piv))
    nil=len(dims)-1
    emb=dims[0]-dims[1]
    # socle: {u in m : u*b=0 for all b in m}  -> kernel of linear map u -> (u*b)_b
    rows=[]
    for i in range(1,n):
        img=0
        for jj,j in enumerate(range(1,n)):
            img|=M[i][j]<<(jj*n)
        rows.append(img)
    soc=(n-1)-lin_rank(rows)
    return dict(assoc=ok,nil=nil,emb=emb,soc=soc,hilb=[1]+[dims[k]-dims[k+1] for k in range(len(dims)-1)])
if __name__=='__main__':
    recs=json.load(open('/home/claude/kw/records.json'))
    order=sys.argv[1] if len(sys.argv)>1 else 'lexdesc'
    lim=int(sys.argv[2]) if len(sys.argv)>2 else 4000
    sel=[r for r in recs if r['p']==2 and r['ResD']==1 and r['AlgFieldDeg']==1]
    okc=0;fail=0;skip=0;out=[]
    t0=time.time()
    for r in sel:
        e,N=r['EmbDim'],r['NilO']
        size=math.comb(N+e,e)
        if size>lim: skip+=1; continue
        dec,bad=decode(r,order)
        if dec is None: fail+=1; print('LENFAIL',r['Level'],r['Dim'],e,N,bad[:2]); continue
        M=structure(dec,e,N)
        if M is None: fail+=1; print('STRUCTFAIL',r['Level']); continue
        inv=invariants(M)
        good=(len(M)==r['Dim'] and inv['assoc'] and inv['nil']==N and inv['emb']==e and inv['soc']-1==r['GorDef'] and not bad)
        if good: okc+=1; out.append(dict(Level=r['Level'],file=r['file'],Dim=r['Dim'],EmbDim=e,NilO=N,GorDef=r['GorDef'],hilb=inv['hilb'],M=M))
        else: fail+=1; print('MISMATCH',r['Level'],'Dim',r['Dim'],'got',len(M),'e',e,'N',N,inv,bad[:2])
    print(order,'ok',okc,'fail',fail,'skipped(size)',skip,'of',len(sel),'time %.1fs'%(time.time()-t0))
    json.dump(out,open('/home/claude/kw/decoded_gf2_%s.json'%order,'w'))
