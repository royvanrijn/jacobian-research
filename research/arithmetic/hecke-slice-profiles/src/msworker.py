# Worker: for the given primes p, compute T_p on the full +1 symbol space and output W[,p*m] = T_p * w_m for m <= B/p.
import sys,json,time
from cypari import pari
N=int(sys.argv[1]); B=int(sys.argv[2]); part=sys.argv[3]; work=sys.argv[4]
pari.allocatemem(2600*10**6)
job=json.load(open('%s/job_%s.json'%(work,part)))
pari('M=msinit(%d,2,1)'%N)
pari('read("%s/base.gp")'%work)          # defines BASE = vector of column vectors w_1..w_mmax
t0=time.time()
with open('%s/out_%s.gp'%(work,part),'w') as f:
    for i,p in enumerate(job['primes']):
        pari('H=mshecke(M,%d)'%p)
        assert int(pari('denominator(H)'))==1
        for m in range(1,B//p+1):
            f.write('W[,%d]=%s;\n'%(p*m,str(pari('H*BASE[%d]'%m))))
        f.flush()
        if i%10==0: print(part,'prime',p,'%d/%d'%(i+1,len(job['primes'])),'%.0fs'%(time.time()-t0),flush=True)
print(part,'done %.0fs'%(time.time()-t0),flush=True)
