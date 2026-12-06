"""Directed replay of the D900 .920 grouped triangle and total-variation obstruction."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import json
import numpy as np
from flint import arb, arb_mat, ctx
from check_three_cell_d900_joint_moment_0920 import directions

ctx.prec=220
PACKET = Path(__file__).with_name("three_cell_d900_triangle_obstruction_0920.json")
J=16
K=8
N=14
S=1<<34
groups=np.array([0,1,2,3,4,5,6,7,8,9,10,10,11,11,12,13,13,13,13,13,13])
C=(0,1,2,Fraction(63,20),Fraction(49,10))
def q(v):
    v=Fraction(v)
    return arb(v.numerator)/v.denominator

def lag(j,ell,x):
    return sum((q(Fraction((-1)**k*comb(j+ell,j-k),factorial(k)))*x**k for k in range(j+1)),arb(0))

def gauss_powers(a,b,degree):
    ea,eb=(-a*a).exp(),(-b*b).exp()
    r=[ea-eb,arb.pi().sqrt()*(b.erf()-a.erf())/2+a*ea-b*eb]
    for k in range(2,degree+1):
        r.append(a**k*ea-b**k*eb+q(Fraction(k,2))*r[k-2])
    return r[:degree+1]

def pol_times(a,b):
    ans=[arb(0) for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            ans[i+j]+=x*y
    return ans

def power(p,n):
    r=[arb(1)]
    for _ in range(n):
        r=pol_times(r,p)
    return r

def pol_integral(poly,intvec):
    return sum((p*x for p,x in zip(poly,intvec,strict=True)),arb(0))

order=4
probe_directions=directions()
heads=[(m,l) for m in range(1,K) for l in range(m%2,m+1,2)]
xi=[(1-(arb.pi()*j/order).cos())/2 for j in range(order+1)]
bernstein=[]
masses=[]
coeffs=[[] for _ in range(2+len(heads))]
state_panels=[]
for a,b in zip(C,C[1:]):
    a,b=q(a),q(b)
    mass_integrals=gauss_powers(a,b,order)
    panel_bernstein=[]
    for j in range(order+1):
        p=pol_times(power([-a/(b-a),1/(b-a)],j),power([b/(b-a),-1/(b-a)],order-j))
        panel_bernstein.append([comb(order,j)*v for v in p])
    bernstein.extend(panel_bernstein)
    masses.extend(pol_integral(p,mass_integrals) for p in panel_bernstein)
    state_panels.append((a,b))
    mat=arb_mat([[comb(order,j)*t**j*(1-t)**(order-j) for j in range(order+1)] for t in xi])
    inv=mat.inv()
    vals=[[] for _ in coeffs]
    for t in xi:
        x=a+(b-a)*t
        for ell,d in enumerate(probe_directions):
            vals[ell].append(sum((q(v)*lag(j+1,0,x*x) for j,v in enumerate(d) if v),arb(0)))
        for k,(m,l) in enumerate(heads):
            j=(m-l)//2
            vals[k+2].append((arb(factorial(j))/factorial(j+l)).sqrt()*x**l*lag(j,l,x*x))
    for c,w in zip(coeffs,vals,strict=True):
        vec=inv*arb_mat([[v] for v in w])
        c.extend(vec[j,0] for j in range(order+1))
masses.append((-q(C[-1])**2).exp())
for c in coeffs:c.append(arb(0))
m=[sum((x for x,g in zip(masses,groups) if g==i),arb(0)) for i in range(N)]

data=json.loads(PACKET.read_text())
assert isinstance(data,list) and all(type(v) is int and 0 <= v <= S for v in data)
ids=np.full((N,N,J),-1,dtype=int)
nv=0
for a,b,k in product(range(N),range(N),range(J)):
    if ids[a,b,k]<0:
        ids[a,b,k]=ids[b,a,-k%J]=nv
        nv+=1
assert nv==len(data)
# Fhat is exact integer/(96*S). Mixing adds strict inequalities.
raw=np.array(data,dtype=np.int64)[ids]
mixed=(31*3*16)*raw+(16*S+3*S*(np.arange(J)==0)-3*(S//J))
den=32*3*16*S
assert (mixed==mixed.transpose((1,0,2))[:,:,[(-k)%J for k in range(J)]]).all()
hat_mean=[[q(Fraction(int(mixed[a,b].sum()),den*J))for b in range(N)]for a in range(N)]
err=[sum((x*p for x,p in zip(row,m)),arb(0))-arb(1)/3 for a,row in enumerate(hat_mean)]
avg=sum((x*p for x,p in zip(err,m,strict=True)),arb(0))
adjust=[[-u-v+avg for v in err]for u in err]
assert all(abs(x) < arb("0.00000001") for z in adjust for x in z)
assert mixed.min() > den//1000 and mixed.max() < den-den//1000
assert all(mixed[g,g,0] > den//3+den//1000 for g in range(N))
mx=max(int( np.max(mixed[:,:,k,None,None]+mixed[None,:,:,(np.arange(J)-k)%J]-mixed[:,None,:,:]))for k in range(J))
assert mx < den-den//1000
f=[[[q(Fraction(int(mixed[a,b,k]),den))+adjust[a][b] for k in range(J)] for b in range(N)] for a in range(N)]
tvslack=arb(1)
for w,(a,b) in enumerate(state_panels):
    for i in range(order+1):
        for j in range(i+1,min(i+4,order+1)):
            u=w*(order+1)+i
            v=w*(order+1)+j
            cut=((comb(order,i)*masses[v])/(comb(order,j)*masses[u]))**(arb(1)/(j-i))
            cut=a+(b-a)*cut/(1+cut)
            z=gauss_powers(a,cut,order)
            tv=pol_integral(bernstein[u],z)/masses[u]-pol_integral(bernstein[v],z)/masses[v]
            g,h=groups[u],groups[v]
            D=max(abs(int(mixed[g,c,k])-int(mixed[h,c,k]))for c,k in product(range(N),range(J)))
            z=tv-arb(D)/den-arb("0.00000002")
            assert z>0
            tvslack=tvslack.min(z)

weighted=[[sum((a*b for a,b,kk in zip(masses,c,groups,strict=True) if kk==g),arb(0)) for g in range(N)]for c in coeffs]
def gram(v,w,k=0):
    angl=[arb(1)]*J if k==0 else [2*(2*arb.pi()*k*j/J).cos()/((arb.pi()*k/J).sin()/(arb.pi()*k/J))**2 for j in range(J)]
    ret=sum((v[a]*w[b]*sum((x*y for x,y in zip(f[a][b],angl,strict=True)),arb(0))/J
             for a,b in product(range(N),repeat=2)),arb(0))
    return ret-sum(v)*sum(w)/3 if k==0 else ret
a,b=weighted[:2]
g11,g22,g12=gram(a,a),gram(b,b),gram(a,b)
assert arb("0.077") < g11 < arb("0.078")
assert arb("0.001") < g22 < arb("0.002")
assert arb("0.008") < g12 < arb("0.010")
# Realize this two-vector Gram by four head coordinates in the physical region.
y1=arb(".115")
x1=(y1+(2*g11-3*y1*y1).sqrt())/2
u=(x1,y1-x1,-y1)
bvec=((u[2]-u[1])/arb(3).sqrt(),(u[0]-u[2])/arb(3).sqrt(),(u[1]-u[0])/arb(3).sqrt())
basis=( (g22-g12*g12/g11)/g11 ).sqrt()
x2=g12*x1/g11+basis*bvec[0]
y2=g12*y1/g11-basis*bvec[2]
assert arb(".208") < x1 < arb(".229")
assert arb(".106") < y1 < arb(".125")
assert arb(0) < x2 < arb(".666")
assert arb("-.230")+q(Fraction(5,9))*x2 < y2 < arb(".140")
rate=arb(23)/25
value=sum(((K-m)*rate**m*gram(v,v,l) for (m,l),v in zip(heads,weighted[2:],strict=True)),arb(0))
aa,bb=(-rate).acos(),(rate/2).acos()
target=3*(K*(aa**2-bb**2)-rate*(2*aa/(1-rate**2).sqrt()+bb/(1-rate**2/4).sqrt()))/(4*arb.pi()**2)
assert value>target+arb(".18")
quad=((1,0),(4,6),(13,0),(13,10))
clique_defect=1-sum((f[a][b][(j-i)%J] for (a,i),(b,j) in combinations(quad,2)),arb(0))
assert clique_defect>arb(".17")
v=[5,-44,-21,-12,-12,-12,-12,-12,-12,-12,-12,-12,-12,-12]
angular_direction=sum((v[a]*v[b]*f[a][b][k]*(6*arb.pi()*k/J).cos()/J
                       for a,b,k in product(range(N),range(N),range(J))),arb(0))
assert angular_direction < -180
print("objective",value.str(18),"threshold",target.str(18),"margin",(value-target).str(18))
print("G11,G22,G12",*(x.str(18) for x in (g11,g22,g12)))
print("physical heads",*(x.str(18) for x in (x1,y1,x2,y2)))
print("minimum TV slack",tvslack.str(18),"minimum triangle slack after exact balance",
      (arb(1)-arb(mx)/den-arb(".00000003")).str(18))
print("four-state clique violation",clique_defect.str(18),"frequency-three Gram quadratic",angular_direction.str(18))
