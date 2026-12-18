# Stage B: from the Hecke vectors, build T/2T exactly (2-adically) and extract the F_2-rational local factors.
import sys,json,time,os
sys.path.insert(0,'/home/claude/kw/scripts'); sys.path.insert(0,'/home/claude/kw/modsym')
from cypari import pari
from hecke2 import blocks_resdeg1,local_algebra,hilbert
from reduce import reduce_space,f2dist,profile_from
pari.allocatemem(5000*10**6)
def log(*a): print(*a,flush=True)
N=int(sys.argv[1]); K=int(sys.argv[2]) if len(sys.argv)>2 else 256
work='/home/claude/kw/modsym/work_%d'%N; meta=json.load(open(work+'/meta.json')); D=meta['D']; B=meta['B']; small=meta['small']; g=D-1
t0=time.time()
pari('W=matrix(%d,%d)'%(D,B))
for fn in ('low.gp','out_0.gp','out_1.gp'): pari('read("%s/%s")'%(work,fn))
pari('read("%s/keep.gp")'%work)
assert int(pari('sum(n=1,%d,W[,n]==0)'%B))==0,'missing columns'
log('loaded %.0fs'%(time.time()-t0))
# functional vanishing on the cuspidal subspace: left eigenvector of T_3 for the eigenvalue 4
pari('H3=KEEP[2]; eisf=matker((H3-4)~);'); assert int(pari('matsize(eisf)[2]'))==1
pari('eisf=eisf[,1]; eisf=eisf/content(eisf);')
assert int(pari('(eisf~*W)==0')), 'eisf does not kill the lattice'
i0=int(pari('my(b=0,bv=10^9); for(i=1,%d, if(eisf[i]!=0 && valuation(eisf[i],2)<bv, bv=valuation(eisf[i],2); b=i)); b'%D))
log('Eisenstein functional found; dropped coordinate',i0,'%.0fs'%(time.time()-t0))
pari('Wp=W[^%d,]; L=mathnfmodid(Wp,2^%d);'%(i0,K)); assert int(pari('matsize(L)[2]'))==g
e=int(pari('valuation(matdet(L),2)')); log('2-adic HNF done: index 2^%d'%e,'%.0fs'%(time.time()-t0))
assert e<=K-1, 'precision too low: rerun with larger K'
pari('sp=select(i->L[i,i]!=1,[1..%d]);'%g)
assert int(pari('my(ok=1); for(i=1,%d, if(L[i,i]==1, for(j=i+1,%d, if(L[i,j]!=0, ok=0)))); ok'%(g,g))), 'unexpected HNF shape'
log('rows with nontrivial pivot:',pari('#sp'))
KK=2*K+8
pari('q=2^%d; c=vector(%d,j, my(jj=if(j<%d,j,j+1)); lift(Mod(-eisf[jj]/eisf[%d],q)));'%(KK,g,i0,i0))
pari('crow=(c*L)%%q; Lfull=matrix(%d,%d,i,j, if(i<%d, L[i,j], if(i==%d, crow[j], L[i-1,j])));'%(D,g,i0,i0))
pari('''solveL(Y)={my(X=Y%%q); forstep(t=#sp,1,-1, my(i=sp[t], r=X[i,]); if(i<%d, r=r-L[i,i+1..%d]*X[i+1..%d,]); r=r%%q;
          if(r%%L[i,i]!=0, error("not divisible")); X[i,]=r/L[i,i]); X};'''%(g,g,g))
def cols_mod2(name,d):
    Hm=pari('%s%%2'%name); cols=[]
    for j in range(d):
        col=Hm[j]; v=0
        for i in range(d):
            if int(col[i])&1: v|=1<<i
        cols.append(v)
    return cols
mats={}
for k,l in enumerate(small):
    pari('Y=((KEEP[%d]*Lfull)%%q)[^%d,]; C=solveL(Y);'%(k+1,i0)); mats[l]=cols_mod2('C',g)
log('regular representation mod 2 ready %.0fs'%(time.time()-t0))
res=[]
for eig,space in blocks_resdeg1(g,mats,small):
    dimA,ng,Mt=local_algebra(g,mats,small,eig,space); H=hilbert(Mt); n=len(Mt)
    line=dict(level=N,eigen=eig,block_dim=len(space),algebra_dim=dimA,hilbert=H,M=Mt)
    if n>=3:
        ee,tt,s,dd,P=reduce_space(Mt); line['socle']=tt
        if dd<=27:
            dist=f2dist(s,dd,P); line['profile']=profile_from(n,ee,dist); line['gram_dist']=dist
    else: line['socle']=1
    res.append(line)
    log('  block dim',len(space),'| algebra dim',dimA,'| Hilbert',H,'| socle',line['socle'],'| profile',line.get('profile'))
json.dump(res,open('/home/claude/kw/modsym/msB_%d.json'%N,'w'))
log('finished %.0fs'%(time.time()-t0))
