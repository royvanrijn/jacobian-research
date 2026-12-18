import json,sys,time,random,collections
sys.path.insert(0,'.')
from reduce import *
D=json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))
rng=random.Random(20261218)
rows=[]
t0=time.time()
for r in D:
    n=r['Dim']; e,t,s,d,P=reduce_space(r['M'])
    gen=maxrank_ext(s,d,P,16,12,rng)            # generic rank (random points over GF(2^16))
    row=dict(Level=r['Level'],file=r['file'],Dim=n,EmbDim=e,NilO=r['NilO'],hilb=r['hilb'],soc=t,size=s,params=d,generic=gen)
    if d<=27:
        dist=f2dist(s,d,P); row['f2max']=max(i for i,c in enumerate(dist) if c); row['dist']=dist
    rows.append(row)
json.dump(rows,open('/home/claude/kw/generic_rank.json','w'))
print('done %d in %.0fs'%(len(rows),time.time()-t0))
full=[x for x in rows if x['generic']==x['size']]
print('generic rank = size (determinant not identically zero):',len(full),'of',len(rows))
defi=[x for x in rows if x['generic']<x['size']]
print('determinant identically zero:',len(defi))
for x in sorted(defi,key=lambda x:(x['Dim'],x['Level'])):
    print('  level',x['Level'],x['file'],'Dim',x['Dim'],'e',x['EmbDim'],'NilO',x['NilO'],'H',x['hilb'],'size',x['size'],'generic',x['generic'],'F2 max',x.get('f2max'))
gap=[x for x in rows if 'f2max' in x and x['f2max']<x['generic']]
print('F2 max below generic rank (field too small):',[(x['Level'],x['Dim'],x['f2max'],x['generic']) for x in gap])
miss=[x for x in rows if 'f2max' in x and x['f2max']<x['size']]
print('F2 misses bound:',len(miss),' of which identically singular:',sum(x['generic']<x['size'] for x in miss))
print('not enumerated over F2 (params>27):',[(x['Level'],x['Dim'],x['params'],x['size'],x['generic']) for x in rows if 'f2max' not in x])
