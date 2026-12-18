# Independent computation of local factors of the weight-2 Hecke algebra of Gamma_0(N) mod 2, via PARI modular forms.
import sys,json,time,itertools
sys.path.insert(0,'/home/claude/kw/scripts')
from cypari import pari
from reduce import reduce_space,f2dist,profile_from
pari.allocatemem(2*10**9)
def hecke_mats_mod2(N,primes):
    t0=time.time()
    import os
    cache='/home/claude/kw/modsym/mats_%d.json'%N
    if os.path.exists(cache):
        c=json.load(open(cache))
        if all(str(l) in c['mats'] for l in primes):
            return c['d'],{l:[int(x,16) for x in c['mats'][str(l)]] for l in primes},0.0
    pari('mf=mfinit([%d,2],1)'%N); d=int(pari('mfdim(mf)'))
    idx=N
    for q in [int(x) for x in pari('factor(%d)[,1]'%N)]: idx=idx//q*(q+1)
    B=idx//6+2                                    # Sturm bound for weight 2 is index/6
    pari('C=mfcoefs(mf,%d)'%(B+3)); pari('C=C[2..matsize(C)[1],]')     # rows n>=1
    pari('A=matrixqz(C,-2)')                      # columns: saturated integral q-expansion basis
    pari('U=matinverseimage(C,A)'); pari('Ui=U^(-1)')
    mats={}
    for l in primes:
        pari('H=Ui*mfheckemat(mf,%d)*U'%l)
        assert int(pari('denominator(H)'))==1, 'Hecke matrix not integral'
        Hm=pari('H%2')
        # columns are images of basis vectors; store as list of column bitmasks
        cols=[]
        for j in range(1,d+1):
            v=0
            col=Hm[j-1]
            for i in range(d):
                if int(col[i])&1: v|=1<<i
            cols.append(v)
        mats[l]=cols
    json.dump(dict(N=N,d=d,mats={str(k):['%x'%c for c in v] for k,v in mats.items()}),open('/home/claude/kw/modsym/mats_%d.json'%N,'w'))
    return d,mats,time.time()-t0
def apply(cols,v):
    w=0; i=0
    while v:
        if v&1: w^=cols[i]
        v>>=1; i+=1
    return w
def kernel_of(cols,space):
    """kernel of the map restricted to span(space): returns basis vectors (in ambient coordinates)."""
    piv={}; ker=[]
    for b in space:
        img=apply(cols,b); tag=b
        while img:
            h=img.bit_length()-1
            if h in piv: a,t=piv[h]; img^=a; tag^=t
            else: piv[h]=(img,tag); break
        if not img: ker.append(tag)
    return ker
def gen_kernel(cols,shift,space,d):
    """generalised kernel of (H+shift) on span(space)."""
    c=[cols[j]^((1<<j) if shift else 0) for j in range(d)]
    cur=[]
    K=kernel_of(c,space)
    while len(K)>len(cur):
        cur=K
        # kernel of c^2, c^4, ...: compose
        c=[apply(c,c[j]) for j in range(d)]
        K=kernel_of(c,space)
    return cur
def blocks_resdeg1(d,mats,primes):
    out=[]
    def rec(space,i,eig):
        if not space: return
        if i==len(primes): out.append((eig,space)); return
        l=primes[i]
        for a in (0,1):
            rec(gen_kernel(mats[l],a,space,d),i+1,eig+[a])
    rec([1<<i for i in range(d)],0,[])
    return out
def ech(vs):
    piv={}
    for v in vs:
        while v:
            h=v.bit_length()-1
            if h in piv: v^=piv[h]
            else: piv[h]=v; break
    return piv
def local_algebra(d,mats,primes,eig,space):
    """structure constants of the algebra generated on the block by the nilpotent operators H_l + a_l."""
    n=len(space)
    # coordinates on the block
    piv={}
    for k,b in enumerate(space):
        v=b; tag=1<<k
        while v:
            h=v.bit_length()-1
            if h in piv: a,t=piv[h]; v^=a; tag^=t
            else: piv[h]=(v,tag); break
    def coords(v):
        c=0
        while v:
            h=v.bit_length()-1; a,t=piv[h]; v^=a; c^=t
        return c
    gens=[]
    for l,a in zip(primes,eig):
        cols=[mats[l][j]^((1<<j) if a else 0) for j in range(d)]
        g=[coords(apply(cols,b)) for b in space]          # n columns, each an n-bit mask
        if any(g): gens.append(g)
    def mul(P,Q): return [apply(P,q) for q in Q]
    def flat(P): return sum(c<<(i*n) for i,c in enumerate(P))
    E={}; mats_=[]
    def add(P):
        v=flat(P); 
        while v:
            h=v.bit_length()-1
            if h in E: v^=E[h][0]
            else: E[h]=(v,); mats_.append(P); return True
        return False
    for g in gens: add(g)
    i=0
    while i<len(mats_):
        for g in gens: add(mul(g,mats_[i]))
        i+=1
    basis=[[1<<j for j in range(n)]]+mats_          # identity + nilpotent basis
    dimA=len(basis)
    # coordinates of a matrix in the basis
    fb=[flat(P) for P in basis]; pv={}
    for k,f in enumerate(fb):
        v=f; tag=1<<k
        while v:
            h=v.bit_length()-1
            if h in pv: a,t=pv[h]; v^=a; tag^=t
            else: pv[h]=(v,tag); break
    def mc(P):
        v=flat(P); c=0
        while v:
            h=v.bit_length()-1; a,t=pv[h]; v^=a; c^=t
        return c
    M=[[mc(mul(basis[i],basis[j])) for j in range(dimA)] for i in range(dimA)]
    return dimA,len(gens),M
def hilbert(M):
    n=len(M)
    def prod(u,v):
        w=0
        for i in range(n):
            if u>>i&1:
                for j in range(n):
                    if v>>j&1: w^=M[i][j]
        return w
    m=[1<<i for i in range(1,n)]; cur=m; dims=[len(ech(m))]
    while dims[-1]:
        cur=list(ech([prod(a,b) for a in cur for b in m]).values()); dims.append(len(cur))
    return [1]+[dims[i]-dims[i+1] for i in range(len(dims)-1)]
if __name__=='__main__':
    N=int(sys.argv[1]); nprimes=int(sys.argv[2]) if len(sys.argv)>2 else 12
    primes=[int(x) for x in pari('primes(%d)'%nprimes)]
    d,mats,t=hecke_mats_mod2(N,primes)
    print('level',N,'dim S_2 =',d,'| Hecke matrices for primes up to',primes[-1],'in %.0fs'%t)
    res=[]
    for eig,space in blocks_resdeg1(d,mats,primes):
        dimA,ng,M=local_algebra(d,mats,primes,eig,space)
        H=hilbert(M); n=len(M)
        if n<3:
            print('  eigenvalues',''.join(map(str,eig)),'| block dim',len(space),'| algebra dim',dimA,'| Hilbert',H,'| Gorenstein (dimension %d)'%n)
            res.append(dict(level=N,eigen=eig,block_dim=len(space),algebra_dim=dimA,hilbert=H,socle=1,M=M)); continue
        e,tt,s,dd,P=reduce_space(M)
        line=dict(level=N,eigen=eig,block_dim=len(space),algebra_dim=dimA,hilbert=H,socle=tt,M=M)
        if dd<=27:
            dist=f2dist(s,dd,P); line['profile']=profile_from(n,e,dist)
        res.append(line)
        print('  eigenvalues',''.join(map(str,eig)),'| block dim',len(space),'| algebra dim',dimA,'| Hilbert',H,'| socle',tt,'| Gorenstein' if tt==1 else '| NOT Gorenstein','| profile',line.get('profile'))
    json.dump(res,open('/home/claude/kw/modsym/level_%d.json'%N,'w'))
