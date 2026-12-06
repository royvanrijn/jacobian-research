
"""Directed parity leakage test on the .920 low-positive D900 ray."""
import json
import sys
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial
from flint import acb, arb, ctx
from check_three_cell_d900_transport_winner_tube_0920 import degree_weights, exact_coeffs, norm_sq, profile, real
from check_three_cell_radial_purity_extension import simplex
from check_three_cell_d900_joint_moment_0920 import directions

N = 5
M = 256
CENTER = Q(23,25)
LOW,HIGH = CENTER-Q("1e-4"),CENTER+Q("1e-4")
ETA,ZETA = real(Q(1,250)),real(Q(3,250))

def radial_energy(rows):
    edge = [Q(1),*(s for s,_,_ in rows)]
    m=[a-b for a,b in zip(edge[:-1],edge[1:],strict=True)]
    profiles = [widths for _,widths,_ in rows]
    exact_norm=sum(u*sum(x*x for x in p)for u,p in zip(m,profiles,strict=True))
    t=[-real(e).log()for e in edge[:-1]]
    older=[arb(1)for _ in t]
    previous=[1-s for s in t]
    vector=[[real(Q(1,3))]*3]
    for j in range(1,M//2+1):
        if j>1:
            newer=[((2*j-1-s)*l-(j-1)*k)/j for s,l,k in zip(t,previous,older,strict=True)]
            older,previous=previous,newer
        primitive=[real(u)*(a-b) for u,a,b in zip(edge[:-1],older,previous,strict=True)] + [arb(0)]
        delta=[b-a for a,b in zip(primitive[:-1],primitive[1:],strict=True)]
        vector.append([(-1)**j*sum(d*real(q[i])for d,q in zip(delta,profiles,strict=True))for i in range(3)])
    return real(exact_norm),vector

def polynomial(coeff,freq,i):
    coef=[acb(0) for _ in range(N+1)]
    for j in range((N-freq)//2+1):
        value=coeff[freq+2*j][freq+j][i]
        normal=(arb(factorial(j))/arb(factorial(j+freq))).sqrt()
        for k in range(j+1):
            coef[freq+2*k]+=(-1)**(j+k)*normal*value*comb(j+freq,j-k)/factorial(k)
    return coef

def horner(coeff,x):
    val=acb(0)
    for a in reversed(coeff):
        val=val*x+a
    return val

def poly_der(coeff):
    return [j*a for j,a in enumerate(coeff)if j>0]

def odd_palette_lower(h,nu,ntheta):
    freqs=list(range(1,N+1,2))
    coeff=[[polynomial(h,l,i)for i in range(3)] for l in freqs]
    derivative=[[poly_der(p) for p in pp] for pp in coeff]
    dtheta=arb.pi()/ntheta
    poles=[]
    for j in range(ntheta):
        th=arb(2*j+1)/ntheta
        poles.append([acb((l*th).cos_pi(),(l*th).sin_pi())for l in freqs])
    lower=arb(0)
    for k in range(nu):
        left,right=arb(3*k)/nu,arb(3*(k+1))/nu
        entire=left.union(right)
        mid=(left+right)/2
        du=(right-left)/2
        at_mid=[[horner(p,mid)for p in pp] for pp in coeff]
        bounds=[]
        for i in range(3):
            uder=sum(abs(horner(dp[i],entire)).upper()for dp in derivative)
            ader=sum(l*abs(horner(p[i],entire)).upper()for l,p in zip(freqs,coeff,strict=True))
            bounds.append((2*(du*uder+dtheta*ader)).upper())
        variation=sum(v*v for v in bounds).sqrt().upper()
        subtotal=arb(0)
        for angles in poles:
            midpoint=[2*sum((z*A[i]).real for z,A in zip(angles,at_mid,strict=True))for i in range(3)]
            spread=max(v.upper()for v in midpoint)-min(v.lower()for v in midpoint)
            near=sum(a*a for a in midpoint)-max(arb(0),spread-arb(1)/2)
            dist=max(arb(0),max(arb(0),near.lower()).sqrt().lower()-variation)
            subtotal+=dist*dist
        lower+=((-left*left).exp()-(-right*right).exp())*subtotal/ntheta
    return lower.lower()


def real_angular(block):
    j=(len(block)-1)//2+1
    s2=arb(2).sqrt()
    return [[s2*x.real for x in row] for row in block[j:]]+[[s2*x.imag for x in row]for row in block[j:]]

def inner2(a,b):
    return sum(x*y for ra,rb in zip(a,b,strict=True)for x,y in zip(ra,rb,strict=True))

def raising(block,dim):
    m=len(block)-1
    out=[[acb(0) for i in range(3)] for p in range(m+2)]
    w=acb(1) if dim==0 else acb(0,1)
    for p,row in enumerate(block):
        a,b=[acb(0,m-2*p)*(arb(j)/2).sqrt() for j in (m-p+1,p+1)]
        for i,z in enumerate(row):
            out[p][i]+=a*w*z
            out[p+1][i]+=b*w.conjugate()*z
    return out

def verify_formal_mp1(rows,h,R,ratio):
    r=real(CENTER)
    stop=N//2
    inner=lambda a,b: sum((x.conjugate()*y).real for rx,ry in zip(a,b,strict=True)for x,y in zip(rx,ry,strict=True))
    G=[[real(Q(i==j,3)) for j in range(3)]for i in range(3)]
    edge=Q(1)
    for ell,width,_ in rows:
        for i in range(3):
            for j in range(3):
                G[i][j]-=real((edge-ell)*width[i]*width[j])
        edge=ell
    for i in range(3):
        for j in range(3):
            G[i][j]+=sum(a[i]*a[j]for a in R[:stop+1])
            G[i][j]-=sum((a[i].conjugate()*a[j]).real for block in h for a in block)
    B=[(1/arb(2).sqrt(),-1/arb(2).sqrt(),arb(0)),(1/arb(6).sqrt(),1/arb(6).sqrt(),-2/arb(6).sqrt())]
    C=[[ratio*sum(u[i]*G[i][j]*v[j]for i in range(3)for j in range(3))for v in B]for u in B]
    assert C[0][0]>0
    a=C[0][0].sqrt()
    b=C[1][0]/a
    assert C[1][1]-b*b>0
    c=(C[1][1]-b*b).sqrt()
    factor=[(B[0][i]*a+B[1][i]*b,B[1][i]*c)for i in range(3)]
    fields=[]
    residual=[]
    for j in (0,1):
        up=[raising(block,j)for block in h]
        Cknown=sum((1-r)*r**m*inner(h[m+1],A)for m,A in enumerate(up[:-1]))
        Cknown+=(1-r)*r**N*sum(x*y.real for x,y in zip(R[(N+1)//2],up[N][(N+1)//2],strict=True))
        residual.append(-Cknown/((1-r)*r**N))
        fields.append([[sum(x*y[a]for x,y in zip(row,factor,strict=True))
                        for a in (0,1)] for row in real_angular(up[N])])
    a,b,c=inner2(fields[0],fields[0]),inner2(fields[0],fields[1]),inner2(fields[1],fields[1])
    det=a*c-b*b
    assert det>0
    mu=((c*residual[0]-b*residual[1])/det, (a*residual[1]-b*residual[0])/det)
    X=[[mu[0]*x+mu[1]*y for x,y in zip(a,b,strict=True)]for a,b in zip(*fields,strict=True)]
    assert len(X)>=6
    U=[[sum(x[i]*x[j]for x in X)for j in (0,1)]for i in (0,1)]
    gap0,gap1=1-U[0][0],1-U[1][1]
    assert gap0>0 and gap1>0 and gap0*gap1-U[0][1]**2>0
    largest=(U[0][0]+U[1][1]+((U[0][0]-U[1][1])**2+4*U[0][1]**2).sqrt())/2
    assert largest<real(".611")
    print("formal MP1 leading-block fraction",float(ratio.lower()),float(ratio.upper()),
          "minimum-norm solution squared operator norm upper",float(largest.upper()),flush=True)
def main(path):
    ctx.prec=512
    rows=profile(json.loads(path.read_text()))
    h=exact_coeffs(rows,N)
    wh=degree_weights(h)
    D,R=radial_energy(rows)
    ww=[sum(z*z for z in v)for v in R]
    r=real(LOW).union(real(HIGH))
    rad_sum=sum(r**(2*m)*w for m,w in enumerate(ww)if 2*m>N)
    base=sum(r**m*w for m,w in enumerate(wh))+rad_sum
    Eupper=1-sum(wh)-sum(ww[N//2+1:])
    Efull=Eupper-(D-sum(ww))
    delta=base+r**(N+1)*Eupper-simplex(r)
    q=[r**j-r**(N+1) for j in range(M+1)]
    q[N+1]=arb(0)
    uh=2*sum(q[j]*q[j]*wh[j]for j in range(1,N+1)).upper().sqrt()
    ur=2*sum(q[2*j]*q[2*j]*w for j,w in enumerate(ww)if 2*j>N).upper().sqrt()
    print("head and radial derivatives",float(uh.upper()),float(ur.upper()), flush=True)
    diff=delta+uh*ETA+q[1]*ETA**2+ur*ZETA
    Fplus=(diff/(r**(N+1)*(1-r))).upper()
    print("rates",LOW,HIGH,"delta upper",float(delta.upper()),"Fplus",float(Fplus),flush=True)

    assert Fplus<real(".054841")
    ctx.prec=80
    geom=odd_palette_lower(h,96,144)
    assert geom.sqrt()>ETA
    after=(geom.sqrt()-ETA)**2
    print("palette lower",float(geom),"after radius",float(after.lower()),
          "margin",float((after-Fplus).lower()),flush=True)
    assert after>real(".061010") and after-Fplus>real(".006169")

    ctx.prec=512
    c=real(CENTER)
    rad_sum=sum(c**(2*m)*w for m,w in enumerate(ww)if 2*m>N)
    base=sum(c**m*w for m,w in enumerate(wh))+rad_sum
    rad_tail=D-sum(ww)
    assert rad_tail>0
    slack_high=(base+Efull*c**(N+1)-simplex(c)).lower()
    slack_low=(base+c**(M+1)*rad_tail+Efull*c**(N+3)-simplex(c)).upper()
    print("formal full-radial energy slack",float(slack_high),float(slack_low),flush=True)
    assert slack_high>0 and slack_low<0
    low=(simplex(c)-base-c**(M+1)*rad_tail).lower()/Efull
    high=(simplex(c)-base).upper()/Efull
    ratio=(low.union(high)-c**(N+3))/(c**(N+1)-c**(N+3))
    assert 0<ratio<1
    verify_formal_mp1(rows,h,R,ratio)

    pairs=[]
    for d in directions():
        vals=[sum((-1)**m*real(w)*R[m][i]for m,w in enumerate(d,1))for i in range(3)]
        pairs.append(vals)

    assert real(".21799")<pairs[0][0]<real(".21801")
    assert real(".10999")<-pairs[0][2]<real(".11001")
    assert real(".10116")<pairs[1][0]<real(".10118")
    assert real(".05136")<-pairs[1][2]<real(".05138")
    print("D900 first pairs",[[float(z.mid())for z in v]for v in pairs],flush=True)

if __name__=="__main__":
    main(Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).with_name("three_cell_d900_antipodal_energy_0920.json"))
