"""Certify a radial-only annular winner region over the lower band."""
from fractions import Fraction as Q
from math import factorial
from flint import arb, ctx
from three_cell_d900_labelled_radial import ac, moments
from check_three_cell_d900_annular_winner_gate_0920 import (
    W, directions, dot, head_distance, l1, norm2, weighted,
)

ctx.prec = 150
threshold = Q(11,12)
minority_lo = 1 - Q(1,100000)
minority_hi = 1 - Q(1,200000)
breaks = sorted({q for a,b,_ in W for q in (a,b)} | {threshold,minority_lo,minority_hi})
baseline = W[-1][2]
assert all(p == baseline for a,b,p in W if a >= threshold)
repair = [p*(1-threshold)/(minority_hi-minority_lo) for p in baseline[1:]]
assert sum(repair) < Q(1,100)
profile = []
for a,b in zip(breaks,breaks[1:]):
    if a >= threshold:
        tail = repair if a >= minority_lo and b <= minority_hi else [Q(0)]*2
        w = [1-sum(tail),*tail]
    else:
        w = next(p for lo,hi,p in W if lo <= a and b<=hi)
    assert min(w)>=0 and sum(w)==1
    profile.append((a,b,w))
assert all(sum((b-a)*p[i]for a,b,p in profile)==Q(1,3)for i in range(3))

e = arb(".005")
R = arb(".39")
dr = arb(".01")
assert ac(minority_lo) > (-e*e/2).exp()
assert repair[0]>0 and repair[1]>0
# In fact the outer annulus is genuinely pure on this example.
lo = (-(R+dr)**2/2).exp()
hi = (-(R-dr)**2/2).exp()
for a,b,p in profile:
    if ac(b)>lo and ac(a)<hi:
        assert p[0]==1
logmix = ((-ac(minority_lo).log())/(-ac(minority_hi).log())).log()/2
assert logmix < arb(".347")

# Preserve the old width-hull lower bound, which was supported on y in [1/12, 1/4].
width_hull_l1 = arb(".02727644")
width_hull_weighted = arb(".00371654")
assert ac(l1)>width_hull_l1 and weighted>width_hull_weighted
normchange_sq = Q(0)
for a,b,p in profile:
    if a>=threshold: normchange_sq+=(b-a)*sum((x-y)**2 for x,y in zip(p,baseline,strict=True))
normchange=ac(normchange_sq).sqrt()
assert normchange<arb(".00002")
assert ac(norm2).sqrt()-normchange>arb(".3384") and head_distance-normchange>arb(".1767")

x=[]
for a,b,p in profile:
    if x and p==x[-1][2]:x[-1]=(x[-1][0],b,p)
    else:x.append((a,b,p))
# Laguerre physical D900 probes of the actual modified profile.
Ds=[[ac(f)for f in c]for c in directions()]
def primitive(y):
    if not y:return [arb(0)]*2
    t=-ac(y).log()
    lag=[arb(1),1-t]
    for n in range(1,len(Ds[0])):
        lag.append(((2*n+1-t)*lag[n]-n*lag[n-1])/(n+1))
    u=[ac(y)*(lag[i+1]-lag[i])for i in range(len(Ds[0]))]
    return [dot(row,u)for row in Ds]
D=[[arb(0) for _ in range(3)] for _ in range(2)]
for a,b,p in x:
    va,vb=primitive(a),primitive(b)
    for j in range(2):
        for i in range(3):
            D[j][i]+=ac(p[i])*(vb[j]-va[j])
x1,y1,x2,y2 = D[0][0],-D[0][2],D[1][0],-D[1][2]
assert arb(".208")<x1<arb(".229") and arb(".106")<y1<arb(".125")
assert arb(0)<x2 and y2<arb(".140") and y2-arb(5)/9*x2>arb("-.230")

# Certified Fourier-mean score from positive even Bessel expansion.
order=32
radial = [(-ac(y).log()).sqrt() if y else None for y in [x[0][0],*[b for _,b,_ in x]]]
min_margin,max_upper,min_drop=arb(1),arb(0),arb(1)
for k in range(60):
    center = ac(Q(892,1000)+Q(2*k+1,4000))
    r = center
    d=1-r*r
    sqh=d.sqrt()
    K=1/d
    B=R*r*arb(2).sqrt()/d
    pref=(-r*r*R*R/(2*d)).exp()/d
    bessel0=[(B/2)**j/(factorial(j//2)**2) for j in range(0,order+1,2)]
    n=order+2
    first=(B/2)**n/(factorial(n//2)**2)*(1+arb(n)/2).gamma()/K**(1+arb(n)/2)
    ratio=(B*sqh/2)**2/(n//2+1)
    assert ratio<1
    tail=pref*first/(1-ratio)
    drops=[arb(0),arb(0)]
    for j,(_,_,p) in enumerate(x):
        a,b=radial[j+1],radial[j]
        vals=moments(a/sqh,b/sqh if b is not None else None,order)
        vals=[vals[n]*d**(1+arb(n)/2)for n in range(0,order+1,2)]
        base=vals[0]/d-pref*dot(vals,bessel0)
        for ell in (0,1):drops[ell]+=base*ac(p[0]-p[ell+1])
    drops=[z-arb(0,tail.upper()) for z in drops]
    r = center + arb(0,ac(Q(1,4000)).upper())
    d=1-r*r
    sqh=d.sqrt()
    rlip = R/sqh*(2/arb.pi()).sqrt() + 8*r/(arb(1).exp()*d)
    drops=[z-rlip.upper()/4000 for z in drops]
    L=r/sqh*(2/arb.pi()).sqrt()
    H=4*r*r*(-arb(1)/2).exp()/(d*(2*arb.pi()).sqrt())
    eta=arb(".22")
    cap=L*(e+dr)+arb.pi()**2/3*(L*(R+dr)+H*(R+dr)**2)*eta**3
    assert cap < arb(".087")
    min_drop=min(min_drop,min(z.lower()for z in drops))
    min_margin=min(min_margin,min(z.lower()for z in drops)-cap.upper())
    max_upper=max(max_upper,cap.upper())
assert min_drop > arb(".1019") and min_margin > arb(".028")
print("width core rearrangement L2",normchange.str(16),"centred log link",logmix.str(16))
print("physical D900 heads",*(z.str(16)for z in (x1,y1,x2,y2)))
print("rate [.892,.922] covers 60 slabs; mean drop lower",min_drop.str(16),
      "winner cap",max_upper.str(16),"strict gap",min_margin.str(16))
