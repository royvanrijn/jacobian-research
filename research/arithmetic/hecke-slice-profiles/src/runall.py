import json,subprocess,collections,sys,time
from concurrent.futures import ThreadPoolExecutor
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
maxd=int(sys.argv[1])
def run(r):
    M=r['M']; n=len(M); s=str(n)+'\n'+'\n'.join(' '.join('%x'%x for x in row) for row in M)+'\n'
    return list(map(int,subprocess.run(['./prof'],input=s,capture_output=True,text=True,check=True).stdout.split()))
sel=[r for r in D if r['Dim']<=maxd]
t0=time.time()
with ThreadPoolExecutor(2) as ex: profs=list(ex.map(run,sel))
res=[dict(Level=r['Level'],file=r['file'],Dim=r['Dim'],EmbDim=r['EmbDim'],NilO=r['NilO'],hilb=r['hilb'],profile=p) for r,p in zip(sel,profs)]
json.dump(res,open('/home/claude/kw/profiles_gf2.json','w'))
print(len(res),'profiles in %.0fs'%(time.time()-t0))
