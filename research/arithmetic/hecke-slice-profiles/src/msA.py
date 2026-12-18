# Stage A: Hecke vectors W[,n] = T_n v (n <= Sturm bound) on the full +1 symbol space; two workers for the large primes.
import sys,json,time,subprocess,os
from cypari import pari
pari.allocatemem(1800*10**6)
def log(*a): print(*a,flush=True)
N=int(sys.argv[1]); nsplit=12
t0=time.time(); work='/home/claude/kw/modsym/work_%d'%N; os.makedirs(work,exist_ok=True)
assert pari('isprime(%d)'%N)
pari('M=msinit(%d,2,1)'%N); D=int(pari('msdim(M)')); B=(N+1)//6+1
small=[int(x) for x in pari('primes(%d)'%nsplit)]; cut=max(43,small[-1]); assert B//(cut+1)<=cut
log('level',N,'symbol space dim',D,'Sturm bound',B,'%.0fs'%(time.time()-t0))
pari('setrand(7); u=vectorv(%d,i,random(7)-3); W=matrix(%d,%d); KEEP=List();'%(D,D,B))
pari('''step(p,B)={my(H=mshecke(M,p)); if(denominator(H)!=1, error("non-integral"));
        for(m=1,B\\p, my(ok=1,f); if(m>1, f=factor(m); if(f[matsize(f)[1],1]>p, ok=0));
           if(ok, W[,p*m]=H*W[,m]-if(m%p==0, p*W[,m\\p], 0)));
        H};''')
pari('H3=mshecke(M,3); W[,1]=H3*u-4*u;')
for p in [int(x) for x in pari('primes([2,%d])'%cut)]:
    if p in small: pari('listput(KEEP,step(%d,%d))'%(p,B))
    else: pari('step(%d,%d)'%(p,B))
log('primes up to',cut,'done %.0fs'%(time.time()-t0))
mmax=B//(cut+1)+1
with open(work+'/base.gp','w') as f: f.write('BASE=%s;\n'%str(pari('vector(%d,m,W[,m])'%mmax)))
with open(work+'/low.gp','w') as f:
    for n in range(1,B+1):
        if int(pari('W[,%d]!=0'%n)): f.write('W[,%d]=%s;\n'%(n,str(pari('W[,%d]'%n))))
with open(work+'/keep.gp','w') as f: f.write('KEEP=%s;\n'%str(pari('Vec(KEEP)')))
json.dump(dict(N=N,D=D,B=B,small=small),open(work+'/meta.json','w'))
bigp=[int(x) for x in pari('primes([%d,%d])'%(cut+1,B))]
procs=[]
for r in (0,1):
    json.dump(dict(primes=bigp[r::2]),open(work+'/job_%d.json'%r,'w'))
    procs.append(subprocess.Popen([sys.executable,'-I','/home/claude/kw/modsym/msworker.py',str(N),str(B),str(r),work],stdout=open(work+'/log_%d.txt'%r,'w'),stderr=subprocess.STDOUT))
del pari
for p in procs: assert p.wait()==0,'worker failed'
log('stage A finished %.0fs'%(time.time()-t0))
