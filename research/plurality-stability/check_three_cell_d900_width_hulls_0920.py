"""Directed replay of the connected low-ray width hulls."""
import json
from pathlib import Path
from fractions import Fraction as Q
from flint import arb, arb_mat, ctx
from check_three_cell_signed_two_mode_no_go_995 import gamma_half_tail
from check_three_cell_d900_anchored_width_neighborhood_0920 import simplex
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_radial_residual_price import laguerre_values

INPUT=Path(__file__).with_name("three_cell_d900_width_hulls_0920.json")
LO, HI=Q(".892"),Q(".925")
RATE_POINTS=(LO,Q(".9085"),HI)
M=136
N=190

def A(x):
    return arb(x.numerator)/x.denominator if isinstance(x,Q) else arb(x)

def step_surrogate(rows):
    edges=[Q(0)]
    widths=[]
    error=Q(0)
    for lo,hi,v,w in rows:
        pieces=1 if v==w else 64
        error+=(hi-lo)*sum(abs(a-b) for a,b in zip(v,w,strict=True))/(4*pieces)
        for i in range(pieces):
            edges.append(lo+(hi-lo)*Q(i+1,pieces))
            widths.append(tuple(a+(b-a)*Q(2*i+1,2*pieces) for a,b in zip(v,w,strict=True)))
    return edges,widths,error

class Shells:
    def __init__(self,edges,exponent):
        self.ends=[-A(v).log()*exponent for v in edges[1:-1]]
        exponential=[(-x).exp() for x in self.ends]
        self.tails=[exponential.copy(),[gamma_half_tail(x) for x in self.ends]]
        self.steps=[
            [x*e for x,e in zip(self.ends,exponential,strict=True)],
            [4*x*x.sqrt()*e/(3*arb.pi().sqrt()) for x,e in zip(self.ends,exponential,strict=True)],
        ]

    def next(self,n):
        seed=n%2
        tail=[arb(0),*self.tails[seed],arb(1)]
        out=[b-a for a,b in zip(tail[:-1],tail[1:],strict=True)]
        self.tails[seed]=[old+add for old,add in zip(self.tails[seed],self.steps[seed],strict=True)]
        step=2/arb(n+4)
        self.steps[seed]=[e*x*step for x,e in zip(self.ends,self.steps[seed],strict=True)]
        return out

def aligned(rate,edges,widths):
    d=1-rate*rate
    pi=arb.pi()
    shells=Shells(edges,1/d)
    table=arb_mat([
       [x for x in map(A,v)] + [A(x*m).sin_pi()/(m*pi) for m in range(1,M+1) for x in v]
       for v in widths
    ])
    rate_power=d
    total=arb(0)
    parity=[arb(1),pi/4]
    for n in range(M+1):
        m0=n%2
        shell=shells.next(n)
        row=arb_mat(1,len(shell),shell)*table
        b=parity[m0]
        for m in range(m0,n+1,2):
            total+=rate_power*b*(1 if m==0 else 2)*sum(row[0,3*m+i]**2 for i in range(3))
            b*=arb(n-m)/(n+m+2)
        if m0:
            parity[1]*=arb((n+2)**2)/((n+1)*(n+3))
        rate_power*=rate
    return (total+(1+rate)*rate**(M+1)).upper()

def common_coeffs(profs):
    edges=sorted({e for _,rows in profs for a,b,_,_ in rows for e in (a,b)})
    all_coeff=[]
    for _,rows in profs:
        j=0
        coefficients=[]
        for l,u in zip(edges[:-1],edges[1:],strict=True):
            while l>=rows[j][1]:
                j+=1
            lo,hi,v,w=rows[j]
            assert lo<=l<u<=hi
            slope=tuple((b-a)/(hi-lo) for a,b in zip(v,w,strict=True))
            coefficients.append((tuple(a-b*lo for a,b in zip(v,slope,strict=True)),slope))
        all_coeff.append(coefficients)
    return edges,all_coeff

def dirichlet(edges,coeff,center,l,u):
    d=1-u*u
    c=l/(1-l*l)
    exponent=c+1/(1+u)
    ratio=c/exponent
    shells=[Shells(edges,exponent+k) for k in range(3)]
    variance_data=[]
    mean_data=[]
    count=len(coeff)
    for data in coeff:
        md, vd=[],[]
        for (v,w),(x,y) in zip(data,center,strict=True):
            a=tuple(z-r for z,r in zip(v,x,strict=True))
            b=tuple(z-r for z,r in zip(w,y,strict=True))
            md.append((*a,*b))
            vd.append((sum(x*x for x in a),2*sum(x*y for x,y in zip(a,b,strict=True)),sum(y*y for y in b)))
        mean_data.append(md)
        variance_data.append(vd)
    # A matrix column holds one profile and one label (split by y power).
    mean=[arb_mat([[A(mean_data[j][k][3*s+i]) for j in range(count) for i in range(3)]
                   for k in range(len(edges)-1)]) for s in range(2)]
    second=[arb_mat([[A(variance_data[j][k][s]) for j in range(count)]
                     for k in range(len(edges)-1)]) for s in range(3)]
    scales=[exponent/(exponent+k) for k in range(3)]
    powers=[[s,s*s.sqrt()] for s in scales]
    pref=[1/(2*d*exponent**2),ratio*arb.pi()/(4*d*exponent**2)]
    result=[arb(0) for _ in coeff]
    for n in range(N+1):
        parity=n%2
        rows=[]
        for k in range(3):
            values=shells[k].next(n)
            rows.append(arb_mat(1,len(values),[powers[k][parity]*v for v in values]))
            powers[k][parity]*=scales[k]
        m=rows[0]*mean[0]+rows[1]*mean[1]
        sq=rows[0]*second[0]+rows[1]*second[1]+rows[2]*second[2]
        for j in range(count):
            result[j]+=pref[parity]*(sq[0,j]-sum(m[0,3*j+i]**2 for i in range(3)))
        pref[parity]*=ratio**2*arb(n+2)/(n+1)
    start=N+1
    # The sum of the three conditional variances is at most 2.
    tail=ratio**start*((start+1)/(1-ratio)+ratio/(1-ratio)**2)/(d*exponent**2)
    assert tail < A(Q("1e-6")),tail
    return [v+arb(0,tail.upper()) for v in result]

def physical(rows):
    directions_=directions()
    moments=[[arb(0)]*64 for _ in range(3)]
    for lo,hi,a,b in rows:
        slope=tuple((q-p)/(hi-lo) for p,q in zip(a,b,strict=True))
        intercept=tuple(p-v*lo for p,v in zip(a,slope,strict=True))

        def primitive(s,scale):
            if s==0:
                return [arb(0)]*65
            y=A(s)**scale
            values=laguerre_values(-scale*A(s).log(),64)
            return [-y]+[y*(values[j-1]-values[j]) for j in range(1,65)]

        e1,f1=primitive(lo,1),primitive(hi,1)
        e2,f2=primitive(lo,2),primitive(hi,2)
        step=[a-b for a,b in zip(e1,f1,strict=True)]
        raw=[a-b for a,b in zip(e2,f2,strict=True)]
        # L_n(t/2)=2^{-n} sum binom(n,j) L_j(t).
        from math import comb
        second=[sum(comb(n,j)*raw[j] for j in range(n+1))/2**(n+1) for n in range(1,65)]
        for i in range(3):
            for j in range(64):
                moments[i][j]+=A(intercept[i])*step[j+1]+A(slope[i])*second[j]
    return [sum(A(v)*m for v,m in zip(col,moments[i],strict=True))
            for col in directions_ for i in (0,1)]

def main():
    ctx.prec=150
    packet=json.loads(INPUT.read_text())
    assert tuple(map(Q,packet["rate_points"]))==RATE_POINTS
    profs={
        name:[(Q(a),Q(b),tuple(map(Q,v)),tuple(map(Q,w))) for a,b,v,w in rows]
        for name,rows in packet["anchors"].items()
    }
    l,u=map(A,(LO,HI))
    d=1-u*u
    pi=arb.pi()
    curvature=3/(2*pi*pi)*(1/d+pi*u/(d*d.sqrt())+pi*u/(8*(1-u*u/4)**(arb(3)/2)))
    assert curvature<11
    chord=A(Q(11,8)*(RATE_POINTS[1]-RATE_POINTS[0])**2)
    opening={}
    heads={}
    for name,p in profs.items():
        assert p[0][0]==0 and p[-1][1]==1
        assert all(lo<hi for lo,hi,_,_ in p)
        assert all(lo==previous for (lo,_,_,_),(_,previous,_,_) in zip(p[1:],p[:-1],strict=True))
        assert all(len(v)==3 and min(v)>=0 and sum(v)==1 for _,_,a,b in p for v in (a,b))
        assert all(sum((hi-lo)*(a[i]+b[i])/2 for lo,hi,a,b in p)==Q(1,3) for i in range(3))
        edges,widths,error=step_surrogate(p)
        margin=min((simplex(A(r))-aligned(A(r),edges,widths)).lower()
                   for r in RATE_POINTS)-A(error)-chord
        opening[name]=margin.lower()
        a,b,c,z=physical(p)
        heads[name]=(a,a+b,c,c+z)
        assert A(Q(".208"))<a<A(Q(".229")) and A(Q(".106"))<a+b<A(Q(".125"))
        assert 0<c and c+z<A(Q(".14")) and c+z-A(Q(5,9))*c>A(Q("-.230"))
        print("anchor",name,"absolute deficit",margin.lower(),
              "physical head",[float(x.mid()) for x in heads[name]],flush=True)

    for region in packet["regions"]:
        names=region["anchors"]
        alpha=tuple(map(Q,region["center"]))
        assert sum(alpha)==1 and min(alpha)>=0
        edges,coeff=common_coeffs([(name,profs[name]) for name in names])
        center=[tuple(tuple(sum(a*z[k][j][i] for a,z in zip(alpha,coeff,strict=True))
                             for i in range(3)) for j in range(2)) for k in range(len(edges)-1)]
        penalty=dirichlet(edges,coeff,center,l,u)
        hull=min((opening[name]-q).lower() for name,q in zip(names,penalty,strict=True))
        assert hull>A(Q(region["ordinary_deficit"])),hull
        print("whole width hull directed deficit",region["name"],hull,flush=True)
        if "ordinary_l1_radius" in region:
            ordinary=hull-A(Q(region["ordinary_l1_radius"]))
            assert ordinary>A(Q(region["ordinary_tube_deficit"]))
            print("ordinary L1 tube margin",ordinary.lower(),flush=True)
        if "winner_weighted_squared_radius" in region:
            coef=8*pi*u/(2*pi*(1-u*u)).sqrt()*A(Q(2,3))
            winner=hull-coef*A(Q(region["winner_weighted_squared_radius"]))
            assert winner>A(Q(region["winner_deficit"]))
            print("quadratic winner tube margin",winner.lower(),flush=True)

    points=[heads[q] for q in packet["physical_simplex"]]
    determinant=arb_mat([[x-y for x,y in zip(p,points[0],strict=True)] for p in points[1:]]).det()
    assert abs(determinant)>A(Q("9.86e-7"))
    print("four-dimensional physical simplex determinant",determinant,flush=True)
    edges,(fit,q0)=common_coeffs([("fit208",profs["fit208"]),("q0",profs["q0"])])
    distance=Q(0)
    for lo,hi,(v,w),(x,y) in zip(edges[:-1],edges[1:],fit,q0,strict=True):
        ds=tuple(a-b for a,b in zip(v,x,strict=True))
        de=tuple(a-b for a,b in zip(w,y,strict=True))
        distance+=sum(a*a*(hi-lo)+a*b*(hi*hi-lo*lo)+b*b*(hi**3-lo**3)/3
                      for a,b in zip(ds,de,strict=True))
    assert distance>Q(".00095")
    print("exact fit208 squared L2 from original AL17 anchor",float(distance),flush=True)


if __name__=="__main__":
    main()
