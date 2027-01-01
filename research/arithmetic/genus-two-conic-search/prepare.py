"""Read reduced GP models, generate split conics and verify the node locus."""
from pathlib import Path
from ast import literal_eval
import subprocess as sp
import sys
import numpy as np
from math import gcd
def mons(d):
    return [(d-t,t-j,j) for t in range(d+1) for j in range(t+1)]
def dot(u,v):
    return sum(a*b for a,b in zip(u,v))
def mono(v,u):
    return v[0]**u[0]*v[1]**u[1]*v[2]**u[2]
def evalf(c,v):
    return dot(c,[mono(v,u) for u in mons(6)])
def nodecheck(c,nodes):
    # Three partial derivatives, multiplied up to degree 14.
    # A full rank modulo p up to the four forced dimensions certifies
    # that the projective singular scheme has length four.
    assert len(set(nodes))==4
    for v in nodes: assert gcd(*v)==1 and next(x for x in v if x)>0
    cols=mons(14)
    ix={t:k for k,t in enumerate(cols)}
    p=1000003
    A=[]
    for i in range(3):
        F={tuple(e[j]-int(j==i) for j in range(3)):z*e[i] for e,z in zip(mons(6),c) if e[i]}
        assert all(sum(z*mono(v,u) for u,z in F.items())==0 for v in nodes)
        for t in mons(9):
            row=[0]*len(ix)
            for u,z in F.items():row[ix[tuple(x+y for x,y in zip(t,u))]]=z
            A.append(row)
    A=np.array(A,dtype=np.int64)%p
    k=0
    for j in range(len(ix)):
        nz=np.flatnonzero(A[k:,j])
        if not len(nz): continue
        i=k+nz[0]
        A[[k,i]]=A[[i,k]]
        ii=k+1+np.flatnonzero(A[k+1:,j])
        if len(ii):
            m=(A[ii,j]*pow(int(A[k,j]),-1,p))%p
            A[ii,j:]=(A[ii,j:]-m[:,None]*A[k,j:])%p
        k+=1
    assert k==len(ix)-4,k
def get_model(n):
    name=f'm{n:04d}'
    f=Path('models/out/model_'+name+'_red.gp')
    d={l.split(' = ')[0]:literal_eval(l.split(' = ')[1][:-1]) for l in f.read_text().splitlines() if l.startswith(('c =','sing =','trit =','nodelines =','PAIR ='))}
    nodes=[tuple(s) for s in d['sing']]
    lines=d['trit']+d['nodelines']
    c=d['c']
    table=Path('models/lat/sel_E.txt')
    if table.exists():
        info=table.read_text().splitlines()[n-1].split()
        assert info[0]=='4' and sorted(map(int,info[3:5]))==sorted(d['PAIR'][:2])
        assert 2*len(lines)==int(info[10]),(name,len(lines),info)
    else:
        assert (d['PAIR'],len(lines))=={87:([74,119,1],34),1676:([241,518,1],32)}[n]
    assert len(c)==28 and all(isinstance(z,int) for z in c)
    nodecheck(c,nodes)
    return name,c,nodes,lines
def write(p,rows):
    p.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
def prepare(n):
    name,c,nodes,lines=get_model(n)
    out=Path('runs')/name
    out.mkdir(exist_ok=True)
    write(out/'form',[c]);write(out/'nodes',nodes);write(out/'lines',lines)
    with (out/'mod').open('w') as stream:
        sp.run(['./sieve',out/'form'],stdout=stream,check=True)
    with (out/'lift.log').open('w') as log:
        sp.run(['python3','lift.py',out/'form','41',out/'mod',out/'nodes','-K','35','-o',out/'lift'],stderr=log,check=True)
    qs=sorted(set(tuple(map(int,l.split('|')[0].split())) for l in (out/'lift').read_text().splitlines()))
    assert qs
    write(out/'conics',qs)
    print(name,len(lines),max(map(abs,c)),len(qs),flush=True)
if __name__=='__main__': prepare(int(sys.argv[1]))
