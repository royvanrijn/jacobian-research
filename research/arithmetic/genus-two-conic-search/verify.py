"""Verify the finite lower bounds, projective maps and four-node configurations."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import argparse
import csv
import json
import re
import subprocess
from math import gcd,isqrt
from itertools import combinations
from prepare import nodecheck, evalf, dot, mons, mono
from node_invariants import signature

def trim(a):
    while a and not a[-1]:
        a.pop()
    return a

def remainder(a,b,p):
    a=trim([x%p for x in a])
    while len(a)>=len(b):
        m=a[-1]*pow(b[-1],-1,p)
        for i,c in enumerate(reversed(b)):
            a[-i-1]=(a[-i-1]-m*c)%p
        trim(a)
    return a

def gcd_degree(a,b,p):
    a=trim([x%p for x in a])
    b=trim([x%p for x in b])
    while b:
        a,b=b,remainder(a,b,p)
    return len(a)-1

def smooth_mod(f,p):
    return f[-1]%p!=0 and gcd_degree(f,[i*v for i,v in enumerate(f) if i],p)==0

def factor_degrees(f,p):
    """Count degrees dividing k by gcd with X^(p^k)-X, then subtract proper divisors."""
    assert smooth_mod(f,p)
    result=[]
    for k in range(1,len(f)):
        e=p**k
        r=[1]
        for bit in bin(e)[2:]:
            a=[0]*(2*len(r)-1)
            for i,b in enumerate(r):
                for j,c in enumerate(r):
                    a[i+j]+=b*c
            r=remainder(([0] if bit=='1' else [])+a,f,p)
        r+=[0,0]
        r[1]-=1
        left=gcd_degree(f,r,p)-sum(j for j in result if k%j==0)
        assert left>=0 and left%k==0
        result.extend([k]*(left//k))
    assert sum(result)==len(f)-1
    return result

def signed_points(row):
    f=row['f']
    seen=set()
    for x,z in row['x']:
        assert gcd(x,z)==1 and (z>0 or z==0 and x==1)
        assert (x,z) not in seen
        seen.add((x,z))
        rhs=sum(c*x**i*z**(6-i) for i,c in enumerate(f))
        y=isqrt(rhs)
        assert y*y==rhs
        yield x,y,z
        if y: yield x,-y,z

def validate(r,m):
    a,b,c=r['line']
    u,v=r['U'],r['V']
    s=r['s']
    f=r['f']
    assert gcd(a,b,c)==1 and s>0
    assert dot((a,b,c),u)==dot((a,b,c),v)==0
    assert any(u[i]*v[j]!=u[j]*v[i] for i,j in combinations(range(3),2))
    assert len(f)==7 and len(trim(f[:])) in (6,7)
    assert any(smooth_mod(trim(f[:]),p) for p in (41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113))
    # Both sides have degree at most six. Seven evaluations certify equality.
    for t in range(7):
        assert evalf(m['form'],[a*t+b for a,b in zip(u,v)])==s*s*sum(w*t**i for i,w in enumerate(f))
    points=list(signed_points(r))
    assert len(points)==r['count']
    assert sum(max(abs(x),z)<=100000 for x,y,z in points)==r['small']
    return points

def check_crossings(form,line):
    """Each point has three distinct smooth conics with exact splitting data."""
    data=Path('crossings.txt').read_text().splitlines()
    assert len(data)==9
    for i,p in enumerate([(79,47,111),(23,79,162),(664,112,371)]):
        assert dot(line,p)==0 and evalf(form,p)>0
        seen=set()
        for row in data[3*i:3*i+3]:
            q,g,h=[list(map(Fraction,col.split())) for col in row.split('|')]
            assert (len(q),len(g),len(h))==(6,10,15)
            a,b,c,d,e,f=q
            assert 4*a*d*f+b*c*e-a*e*e-d*c*c-f*b*b
            assert dot(q,[mono(p,u) for u in mons(2)])==0
            scalar=next(v for v in q if v)
            seen.add(tuple(v/scalar for v in q))
            prod=defaultdict(Fraction)
            for u,v,k in [(q,h,2),(g,g,3)]:
                for m,r in zip(mons(k),u):
                    for n,s in zip(mons(6-k),v):
                        prod[tuple(x+y for x,y in zip(m,n))]+=r*s
            assert [prod[m] for m in mons(6)]==form
        assert len(seen)==3

def points_mod(f,p):
    assert smooth_mod(f,p)
    values=[sum(c*x**i for i,c in enumerate(f)) for x in range(p)]
    return sum((y*y-v)%p==0 for y in range(p) for v in values+[f[6]])

def summary(models,sections):
    assert len(models)==1024
    indices={str(i['name']) for i in models}
    assert len(indices)==1024
    configs=set()
    for m in models:
        ns=[tuple(p) for p in m['nodes']]
        assert len(m['form'])==28 and max(map(abs,m['form']))<10**9
        nodecheck(m['form'],ns)
        configs.add(signature(m['form'],ns))
    assert len(configs)==len(models)
    print(len(configs),'pairwise distinct projective signatures with four nodes')
    by_name={m['name']:m for m in models}
    groups=defaultdict(list)
    seen=set()
    for row in sections:
        key=(row['model'],tuple(row['line']))
        assert key not in seen
        seen.add(key)
        validate(row,by_name[row['model']])
        groups[row['model'],row['method']].append(row['count'])
    for method in ('runs','extra'):
        sub=[m for m in models if method in m]
        for m in sub:
            hits=groups[m['name'],method]
            assert m[method][-2:]==[len(hits),max(hits,default=0)]
        print(method,len(sub),'models, totals',list(map(sum,zip(*(m[method][:5] for m in sub)))),
              'maximum',max(m[method][-1] for m in sub))
    assert sum(m['runs'][4]+m.get('extra',[0]*6)[4] for m in models)==len(sections)
    print('All',len(sections),'point sets verified')
    expected={'m1676':([77,683,-344],[53,41,107],59),
              'm0087':([40,157,-9],[37,41,113],57)}
    leaders=[r for r in sections if r['count']>=570]
    assert len(leaders)==2 and {r['model'] for r in leaders}==set(expected)
    for r in leaders:
        line,primes,n=expected[r['model']]
        assert r['line']==line and r['count']==570 and len(r['x'])==285
        assert [factor_degrees(r['f'],p) for p in primes]==[[6],[1,5],[1,1,1,1,2]]
        assert points_mod(r['f'],41)==n
        print(r['model'],line,570,'points, factor degrees verified at',primes,'#C(F_41) =',n)
    check_crossings(by_name['m1676']['form'],expected['m1676'][0])
    print('Three triple conic crossings verified on the height-683 line')
    return leaders

def records(file):
    return [json.loads(l) for l in Path(file).read_text().splitlines()]

def check_deeper(r,output):
    rows=[tuple(map(int,re.findall(r'-?\d+',l.split('#')[0]))) for l in output.splitlines()]
    expected={p for p in signed_points(r) if max(abs(p[0]),p[2])<=5000000}
    assert len(rows)==len(expected)==552 and set(rows)==expected
    print(r['model'],'matches all 552 points returned at height 5,000,000')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions are required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--csv',help='write the signed projective points on the two leaders')
    parser.add_argument('--deeper',metavar='G2RP',help='run the upstream point search again at height 5,000,000')
    args=parser.parse_args()
    leaders=summary(records('models.jsonl'),records('sections.jsonl'))
    if args.deeper:
        for r in leaders:
            cmd=[args.deeper,' '.join(map(str,r['f'])),'5000000','-t','6']
            check_deeper(r,subprocess.check_output(cmd,text=True))
    if args.csv:
        with open(args.csv,'x',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(['model','X','Y','Z'])
            for r in leaders:
                for p in signed_points(r): w.writerow([r['model'],*p])
