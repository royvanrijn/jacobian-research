# Mod-2 local Hecke factors at level N from PARI modular symbols.
# mode "lattice": exact T/2T via the lattice T.v (uses all primes up to the Sturm bound).
# mode "symbols": action on integral +1 cuspidal symbols mod 2 (few primes; faithfulness not guaranteed).
import sys,json,time
sys.path.insert(0,'/home/claude/kw/scripts'); sys.path.insert(0,'/home/claude/kw/modsym')
from cypari import pari
import hecke2
from hecke2 import blocks_resdeg1,local_algebra,hilbert
from reduce import reduce_space,f2dist,profile_from
pari.allocatemem(3*10**9)
def cols_mod2(name,d):
    Hm=pari('%s%%2'%name); cols=[]
    for j in range(d):
        col=Hm[j]; v=0
        for i in range(d):
            if int(col[i])&1: v|=1<<i
        cols.append(v)
    return cols
def run(N,mode,nsplit=12):
    t0=time.time()
    pari('M=msinit(%d,2,1); S=mscuspidal(M)'%N); d=int(pari('msdim(S)'))
    small=[int(x) for x in pari('primes(%d)'%nsplit)]
    mats={}
    if mode=='symbols':
        for l in small:
            pari('H=mshecke(M,%d,S)'%l); mats[l]=cols_mod2('H',d)
    else:
        idx=N
        for q in [int(x) for x in pari('factor(%d)[,1]'%N)]: idx=idx//q*(q+1)
        B=idx//6+1
        pari('pr=primes([2,%d]); HH=vector(#pr,i,mshecke(M,pr[i],S));'%B)
        pari('''applyT(n,x)={my(f=factor(n),y=x); for(i=1,matsize(f)[1], my(p=f[i,1],r=f[i,2],k=primepi(p),a=y,b=HH[k]*y,c);
               for(j=2,r, c=HH[k]*b-if(%d%%p,p,0)*a; a=b; b=c); y=b); y};'''%N)
        pari('v=vectorv(%d,i,random(7)-3); W=matrix(%d,%d,i,j,0); for(n=1,%d, W[,n]=applyT(n,v));'%(d,d,B,B))
        pari('L=mathnf(W)'); r=int(pari('matsize(L)[2]'))
        assert r==d, ('lattice rank',r,d)
        pari('Li=L^(-1)')
        for l in small:
            pari('C=Li*HH[primepi(%d)]*L'%l)
            assert int(pari('denominator(C)'))==1
            mats[l]=cols_mod2('C',d)
    print('level',N,'| dim',d,'| mode',mode,'| %.0fs'%(time.time()-t0),flush=True)
    res=[]
    for eig,space in blocks_resdeg1(d,mats,small):
        dimA,ng,Mt=local_algebra(d,mats,small,eig,space); H=hilbert(Mt); n=len(Mt)
        line=dict(level=N,mode=mode,eigen=eig,block_dim=len(space),algebra_dim=dimA,hilbert=H,M=Mt)
        if n>=3:
            e,tt,s,dd,P=reduce_space(Mt); line['socle']=tt
            if dd<=27:
                dist=f2dist(s,dd,P); line['profile']=profile_from(n,e,dist); line['gram_dist']=dist
        else: line['socle']=1
        res.append(line)
        print('  block dim',len(space),'| algebra dim',dimA,'| Hilbert',H,'| socle',line['socle'],'| profile',line.get('profile'),flush=True)
    json.dump(res,open('/home/claude/kw/modsym/ms_%d_%s.json'%(N,mode),'w'))
if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2])
