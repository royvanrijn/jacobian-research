"""Directed polar gains for the registered local auxiliary swaps."""

from bisect import bisect_left

from flint import arb, acb, acb_mat, ctx
from fractions import Fraction as Q
from pathlib import Path
import math,json,sys
ctx.prec=106
PI=arb.pi()
def ar(q):
 q=Q(q)
 return arb(q.numerator)/q.denominator
def check(name, rate, compare_direct=False):
 rec=json.loads(Path(__file__).with_name(f"three_cell_local_auxiliary_swap_{name}.json").read_text())
 r=ar(rate); d=1-r*r; N=210
 p=[(Q(a),Q(b),list(map(Q,v)),Q(w)) for a,b,v,w in rec["panels"]]
 E=[tuple(map(Q,z)) for z in rec["E"]]
 F=[tuple(map(Q,z)) for z in rec["F"]]
 i,j=rec["labels"]
 expected=Q(rec["mass"])
 assert 0<=i<3 and 0<=j<3 and i!=j and expected>0
 assert p[0][0]==0 and p[-1][1]==1
 assert all(first[1]==second[0] for first,second in zip(p,p[1:]))
 assert all(a<b and len(v)==3 and min(v)>=0 and sum(v)==1 for a,b,v,w in p)
 assert sum((b-a)*(d-c) for a,b,c,d in E)==expected
 assert sum((b-a)*(d-c) for a,b,c,d in F)==expected
 assert all(sum((b-a)*v[k] for a,b,v,w in p)==Q(1,3) for k in range(3))

 # Ignore boundary contacts, then check disjoint rectangles in each union.
 for region in (E,F):
  events=[]
  for index,(a,b,c,end) in enumerate(region):
   assert 0<=a<b<=1 and 0<=c<end<=1
   events.extend(((a,1,c,end,index),(b,0,c,end,index)))
  active=[]
  for _,start,c,end,index in sorted(events):
   piece=(c,end,index)
   place=bisect_left(active,piece)
   if start:
    assert place==0 or active[place-1][1]<=c
    assert place==len(active) or end<=active[place][0]
    active.insert(place,piece)
   else:
    assert active.pop(place)==piece
  assert not active
 for J,k in [(E,i),(F,j)]:
  for a,b,c,f in J:
   _,__,v,w=next(row for row in p if row[0]<=a<b<=row[1])
   z=(c-(w+sum(v[:k])))%1
   assert Q(0)<=c<f<=1 and (v[k]==1 or z+f-c<=v[k])
 # Combine adjacent angular cells at fixed radial slab.
 def group(J):
  g={}
  for a,b,c,d in J:g.setdefault((a,b),[]).append((c,d))
  for key,A in g.items():
   out=[]
   for c,d in sorted(A):
    if out and out[-1][1]==c:out[-1]=(out[-1][0],d)
    else:
     assert not out or out[-1][1]<c
     out.append((c,d))
   g[key]=out
  return g
 g=group(E);h=group(F)
 groups=[g,h]
 for k in [i,j]:
  W={}
  for a,b,v,w in p:
   l=w+sum(v[:k]); z=v[k]
   if z!=0:W[(a,b)]=[(l,l+z)]
  groups.append(W)
 allu={x for A in groups for ab in A for x in ab}
 allv={x for A in groups for pp in A.values() for vv in pp for x in vv}
 print("radial/angle boundaries",len(allu),len(allv),flush=True)
 def survival(y):
  if y==0:return [arb(0)]*(N+1)
  if y==1:return [arb(1)]*(N+1)
  x=-ar(y).log()/d
  e=(-x).exp()
  pe=e
  po=2*x.sqrt()*e/PI.sqrt()
  Ee=e
  Oo=x.sqrt().erfc()+po
  out=[Ee,Oo]
  for k in range(2,N+1,2):
   pe*=x/ar(Q(k,2)); Ee+=pe; out.append(Ee)
   if k+1<=N:
    po*=x/ar(Q(k+1,2));Oo+=po;out.append(Oo)
  return out
 Sr={u:survival(u) for u in allu}
 def trig(v):
  z=acb(0,-2*PI*ar(v)).exp()
  pr=acb(1);out=[pr]
  for m in range(1,N+1):
   pr*=z;out.append(pr)
  return out
 A={v:trig(v) for v in allv}
 def moment(AA):
  G=[];P=[]
  for (a,b),lg in AA.items():
   G.append([acb(x-y) for x,y in zip(Sr[b],Sr[a])])
   m0=sum(d-c for c,d in lg)
   F=[acb(ar(m0))]
   for m in range(1,N+1):
    v=sum(A[c][m]-A[d][m] for c,d in lg)
    F.append(v/acb(0,2*PI*m))
   P.append(F)
  return acb_mat(G).transpose()*acb_mat(P)
 e,f,fi,fj=[moment(G) for G in groups]
 # Entries with negative angular m are conjugates.
 cost=arb(0);diff=arb(0); bs=arb(0)
 for n in range(N+1):
  pref=d*(r**n)*(ar(1+Q(n,2)).gamma()**2)
  for m in range(n%2,n+1,2):
   weight=pref/(math.factorial((n-m)//2)*math.factorial((n+m)//2))
   if m>0: weight*=2
   ed=e[n,m]-f[n,m]; es=e[n,m]+f[n,m]; w=fi[n,m]-fj[n,m]
   cost+=weight*(ed*w.conjugate()).real
   diff+=weight*(ed*ed.conjugate()).real
   bs+=weight*(es*es.conjugate()).real
 tail=(1+r)*r**(N+1)
 low=diff/2+((r.asin()/PI)*bs)-cost-tail
 if compare_direct:
  assert cost-tail>diff+tail,(name,diff,cost)
 return low.lower()

def run(name):
 lo=Q(".892")
 hi=Q(".920")
 subdivisions=14 if name=="root" else 7
 curvature=6 if name=="root" else 10
 floor=Q(5,1000000) if name=="root" else Q(66,1000000)
 step=(hi-lo)/subdivisions
 for index in range(subdivisions+1):
  rate=lo+step*index
  gain=check(name,rate,compare_direct=(rate==hi))
  assert gain>ar(floor),(name,rate,gain)
 print(name,"directed endpoint floor",floor,"whole-band lower",floor-curvature*step**2/8,flush=True)

if __name__=="__main__":
 for name in ("root","corridor"):
  run(name)
