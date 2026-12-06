"""Directed oriented-centroid winner gate outside the three width hulls."""
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import json

from flint import arb,ctx
from check_three_cell_d900_joint_moment_0920 import directions
from three_cell_d900_labelled_radial import moments, ac, dot

ctx.prec=220
DATA=Path(__file__).with_name("three_cell_d900_width_hulls_0920.json")
profile=json.loads(DATA.read_text())["anchors"]
def convert(p):
    return [((Fraction(a),Fraction(b)),[Fraction(t)for t in l],[Fraction(t)for t in h])for a,b,l,h in p]
old=convert(profile["fit215"])
A,B=Fraction(1,12),Fraction(1,4)
amplitude=Fraction(9,100)
half=(B-A)/64
breaks=sorted({y for ab,p,r in old for y in ab}|{A+k*half for k in range(65)})
W=[]
for a,b in zip(breaks,breaks[1:]):
    mid=(a+b)/2
    (_, _),p,q=next(row for row in old if row[0][0]<=mid<=row[0][1])
    assert p==q
    if A<mid<B:
        s=amplitude*(-1)**int((mid-A)//half)
        p=[p[0],p[1]+s,p[2]-s]
    assert min(p)>0 and sum(p)==1
    W.append((a,b,p))
assert all(sum((b-a)*p[i]for a,b,p in W)==Fraction(1,3)for i in range(3))

def total_variation(rows):
    prev=None
    res=Fraction(0)
    for (a,b),p,q in rows:
        l,r=max(a,A),min(b,B)
        if l>=r:continue
        low=((b-l)*(p[1]-p[2])+(l-a)*(q[1]-q[2]))/(b-a)
        high=((b-r)*(p[1]-p[2])+(r-a)*(q[1]-q[2]))/(b-a)
        if prev is not None:res+=abs(low-prev)
        res+=abs(high-low)
        prev=high
    return res
TV=total_variation(old)+max(total_variation(convert(a))for a in profile.values())
l1=2*amplitude*(B-A)-half*TV
weighted=(-2*ac(B).log()).sqrt()*ac(l1*l1/(2*(B-A)))
assert l1>Fraction(7,1000) and weighted>ac(Fraction(33,100000))

Ds=[[ac(f)for f in c]for c in directions()]
def primitive(y):
    if not y:return [arb(0)]*2
    t=-ac(y).log()
    lag=[arb(1),1-t]
    for n in range(1,len(Ds[0])):
        lag.append(((2*n+1-t)*lag[n]-n*lag[n-1])/(n+1))
    u=[ac(y)*(lag[i+1]-lag[i])for i in range(len(Ds[0]))]
    return [dot(row,u)for row in Ds]
pr=[primitive(y)for y in breaks]
d900=[[arb(0) for _ in range(3)] for _ in range(2)]
for k,(_,_,p) in enumerate(W):
    for j in range(2):
        for i in range(3):
            d900[j][i]+=ac(p[i])*(pr[k+1][j]-pr[k][j])
x1,y1,x2,y2 = d900[0][0],-d900[0][2],d900[1][0],-d900[1][2]
assert arb(".208")<x1<arb(".229") and arb(".106")<y1<arb(".125")
assert arb(0)<x2 and y2<arb(".140") and y2-arb(5)/9*x2>arb("-.230")

# Check the newer cyclic finite-width region, whose CB6 condition
# already retains every radial degree through 40 on all its bands.
PACKET=Path(__file__).with_name("three_cell_d900_transport_winner_tube_0920.json")
cyclic=json.loads(PACKET.read_text())["outside_reference"]["panels"]
other=[]
upper=Fraction(1)
for lower,px,_ in cyclic:
    lower=Fraction(lower)
    other.append((lower,upper,list(map(Fraction,px))))
    upper=lower
assert upper==0
other.reverse()
union=sorted({y for x,y,_ in W+other}|{Fraction(0)})
norm2=Fraction(0)
P=[[arb(0) for _ in range(3)] for _ in range(20)]
def lag_primitive(y):
    if not y:return [arb(0)]*20
    t=-ac(y).log()
    lag=[arb(1),1-t]
    for n in range(1,20):
        lag.append(((2*n+1-t)*lag[n]-n*lag[n-1])/(n+1))
    return [ac(y)*(lag[i+1]-lag[i])for i in range(20)]
F=[lag_primitive(y) for y in union]
for k,(a,b) in enumerate(zip(union,union[1:])):
    mid=(a+b)/2
    p=next(w for lo,hi,w in W if lo<=mid<=hi)
    q=next(w for lo,hi,w in other if lo<=mid<=hi)
    ds=[u-v for u,v in zip(p,q,strict=True)]
    norm2+=(b-a)*sum(u*u for u in ds)
    for j in range(20):
        for i in range(3):
            P[j][i]+=ac(ds[i])*(F[k+1][j]-F[k][j])
head_distance=sum(z*z for row in P for z in row).sqrt()
assert norm2>Fraction(49,2000)**2 and head_distance>arb(".02")
print("outside cyclic width ball and CB6 radial head: L2",ac(norm2).sqrt().str(16),
      "degree-40 distance",head_distance.str(16))

r=ac(Fraction(23,25))+arb(0,arb("0.00001").upper())
assert r>0 and r<1
d=1-r*r
assert r/d.sqrt()*(2/arb.pi()).sqrt()<2
K=arb(1)/d
R=arb(".39")
Bessel=R*r*arb(2).sqrt()/d
pref=(-r*r*R*R/(2*d)).exp()/d
order=44
I0=[];I1=[];E=[]
for j in range(order+1):
    if j%2==0:
        u=(Bessel/2)**j/(factorial(j//2)**2)
        v=arb(0)
    else:
        u=arb(0)
        v=(Bessel/2)**j/(factorial(j//2)*factorial(j//2+1))
    I0.append(u)
    I1.append(v)
    E.append(Bessel**j/factorial(j)-u-2*v)
tail_first=Bessel**(order+1)/factorial(order+1)*(1+arb(order+1)/2).gamma()/K**(1+arb(order+1)/2)
ratio=(Bessel/K.sqrt())*(1+arb(order+1)/2).sqrt()/(order+2)
assert ratio<1
tail=tail_first/(1-ratio)
q0=qR=Up=D=arb(0)
C=[arb(0),arb(0)]
orientation=[arb(1),arb(0)]
def arc_pair(p):
    x=[ac(t) for t in p]
    start=(x[2]-x[0])/3
    c0=2*arb.pi()*(start+x[0]/2)
    c2=2*arb.pi()*(start+1-x[2]/2)
    a0=(arb.pi()*x[0]).sin()/arb.pi()
    a2=(arb.pi()*x[2]).sin()/arb.pi()
    return [a0*c0.cos()-a2*c2.cos(),a0*c0.sin()-a2*c2.sin()],a0+a2
raw=[]
for lo,hi,p in W:
    b=(-ac(lo).log()).sqrt() if lo else None
    a=(-ac(hi).log()).sqrt()
    Ia=moments(a,b,1)
    dio=ac(p[0]-p[2])
    arc,cap=arc_pair(p)
    for j in range(2):C[j]+=arc[j]*Ia[1]
    vals=moments(K.sqrt()*a,K.sqrt()*b if b is not None else None,order)
    vals=[u/K**(1+arb(k)/2)for k,u in enumerate(vals)]
    q0+=dio*vals[0]/d
    qR+=pref*dio*dot(vals,I0)
    Up+=pref*cap*dot(vals,E)
    raw.append((arc,2*pref*dot(vals,I1)))
# A fixed rational unit orientation in the physical centroid frame.
# Take the nearest rational point on the circle from a dyadic stereographic parameter.
qn=1519
q=ac(Fraction(qn,1024))
orientation=[(1-q*q)/(1+q*q),2*q/(1+q*q)]
assert dot(orientation,C)>arb(".30")
for a,u in raw:D+=dot(a,orientation)*u
qR+=arb(0,(pref*tail).upper())
Up+=pref*2/arb.pi()*tail
D-=2*pref*2/arb.pi()*tail
assert q0-qR>arb(".13") and Up<arb(".23") and D-dot(orientation,C)>arb("-.02")
eps=arb(".02")
delta=arb(".01")
p0=arb(".90")
core=(1-(-eps*eps/2).exp())*ac(W[-1][2][2])
assert core>arb("1e-11")
outerlo=(-(R+delta)**2/2).exp()
outerhi=(-(R-delta)**2/2).exp()
for a,b,p in W:
    if ac(b)>outerlo and ac(a)<outerhi:assert ac(p[0])>p0
margin=arb(".13")-arb(".23")-(p0*arb.pi()).cos()*arb(".28")-2*(eps+delta)
assert margin>arb(".10")
print("outside all width hulls L1 >",float(l1),"weighted square >",weighted.str(16))
print("profile head",*(v.str(16)for v in (x1,y1,x2,y2)))
print("orientation stereographic integer",qn,"centroid contrast",dot(orientation,C).str(16))
print("core label3",core.str(16),"q0−qR",(q0-qR).str(16),"oriented dipole",D.str(16),"higher cap",Up.str(16))
print("labelled dipole minus centroid projection",(D-dot(orientation,C)).str(16))
print("winner gate margin >",(margin).str(15))


# Rotate the outer circles by a half turn without changing any widths.
cut = Fraction(1, 4)
assert cut in breaks
rotated_centroid = [arb(0), arb(0)]
rotated_dipole = arb(0)
for (lo, hi, _), (contrast, kernel_moment) in zip(W, raw, strict=True):
    sign = -1 if hi <= cut else 1
    outer = (-ac(lo).log()).sqrt() if lo else None
    inner = (-ac(hi).log()).sqrt()
    radial_moment = moments(inner, outer, 1)[1]
    for j in range(2):
        rotated_centroid[j] += sign * contrast[j] * radial_moment
    rotated_dipole += sign * dot(contrast, orientation) * kernel_moment
rotated_dipole -= 2 * pref * 2 / arb.pi() * tail
centroid_norm = sum(v*v for v in rotated_centroid).sqrt()
assert centroid_norm < arb(".120")
assert rotated_dipole > arb(".285")
price_cap = (arb(".23") + arb(".06") - arb(".13")) / (-(p0*arb.pi()).cos())
assert price_cap < arb(".17")
gram_cap = ac(Fraction(224, 225))*arb(".17")**2 + ac(Fraction(2, 225))
assert gram_cap < arb(".038")
assert rotated_dipole**2 - gram_cap > arb(".043")
print("Rotated centroid norm", centroid_norm.str(16),
      "damped projection lower", rotated_dipole.lower().str(16),
      "shared first-residue Gram cap", gram_cap.str(16), flush=True)
