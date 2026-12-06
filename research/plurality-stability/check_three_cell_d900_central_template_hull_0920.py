"""Verify the attained obstruction to the full oriented two-phase template hull."""
from fractions import Fraction as Q
import argparse
import json
from itertools import permutations
from math import factorial
from pathlib import Path

from flint import arb,ctx
from check_three_cell_d900_angular_rank_one_0920 import angular_row_mass,ROOT as F
from check_three_cell_d900_joint_moment_0920 import R
from check_three_cell_d900_positive_corridor_0920 import radial_difference
from check_three_cell_d900_positive_radial_residual_0920 import weighted_mass
from check_three_cell_d900_positive_upper_right_0920 import law_head,verified_radial_row
from check_three_cell_radial_angular_prices import enclose

def orbits(base):
    L=[]
    for p in base:
        for sigma in permutations(range(3)):
            # Apply the price to the permuted observed head and use its
            # original-label template expressed via the inverse permutation.
            inv=tuple(sigma.index(i)for i in range(3))
            cost=dict(p["price"])
            cost["eta"]=[[v[j]for j in inv]for v in cost["eta"]]
            cost["probes"]=[[[v[j]for j in inv]for v in b]for b in cost["probes"]]
            L.append(dict(p,template=[[v[j]for j in inv]for v in p["template"]],
                          price=cost,phase_price=[[w[j]for j in inv]for w in p["phase_price"]]))
    return L


def normalize_head(law):
    den=law["denominator"]
    p={**law,"denominator":48,
       "law":[[[w,[Q(48*k,den)for k in x]]for w,x in ring]for ring in law["law"]]}
    h=law_head(p)
    return h[:4]+tuple(h[4+3*j+i]/angular_row_mass(Q(".92"),186,j+1).sqrt()
                       for j in range(2)for i in range(3))


def price(p,h):
    theta=tuple(tuple(map(Q,u))for u in p["theta"])
    e=tuple(tuple(enclose(Q(j,2**24))for j in u)for u in p["price"]["eta"])
    b=tuple((x,y-x,-y)for x,y in (h[:2],h[2:4]))
    v=enclose(Q(p["intercept"]))
    v+=sum(enclose(theta[i][j])*sum(a*c for a,c in zip(x,y,strict=True))
           for i,x in enumerate(b)for j,y in enumerate(b))
    v+=sum(sum(a*c for a,c in zip(x,y,strict=True))for x,y in zip(e,b,strict=True))
    for m in (1,2):
        mass=angular_row_mass(R,186,m)
        v+=mass*sum(enclose(Q(p["alpha"]))*x*x+enclose(Q(z,2**24))*x
                    for x,z in zip(h[4+3*(m-1):4+3*m],p["phase_price"][m-1],strict=True))
    return v


def finite_angular_matrices(edge,order=186):
    d=1-R**2
    arg=tuple(-enclose(e).log()/enclose(d)for e in edge[:-1])
    out=[]
    for n in range(order+1):
        a=1+arb(n)/2
        g=a.gamma()
        T=[t.gamma_upper(a)/g for t in arg]+[arb(0)]
        out.append((tuple(u-v for u,v in zip(T[:-1],T[1:],strict=True)),enclose(d*R**n)*g*g))
    return out


def dist(p,q,mat):
    assert p["edges"]==q["edges"]
    energy=radial_difference(p,q)
    low=arb(0)
    tail=arb(0)
    for m in range(1,19):
        u=tuple(tuple(Q(a-b,2**24)for a,b in zip(x,y,strict=True))
                for x,y in zip(p["price"]["probes"][m-1],q["price"]["probes"][m-1],strict=True))
        norms=tuple(enclose(sum(a*a for a in v))for v in u)
        col=tuple(tuple(map(enclose,x))for x in zip(*u,strict=True))
        dd=[arb(0)]*len(norms)
        term=arb(0)
        for n in range(m,len(mat),2):
            row,b=mat[n]
            coef=2*b/(arb.pi()*m)**2/(factorial((n-m)//2)*factorial((n+m)//2))
            dd=[x+coef*y for x,y in zip(dd,row,strict=True)]
            term-=coef*sum(sum(a*b for a,b in zip(v,row,strict=True))**2 for v in col)
        dsum=sum(a*b for a,b in zip(dd,norms,strict=True))
        term+=dsum
        if m<=2:
            var=dsum-sum(sum(a*b for a,b in zip(v,dd,strict=True))**2 for v in col)/sum(dd)
            term-=enclose(Q(p["alpha"]))*var
        low+=term
        tail+=2*enclose((1+R)*R**len(mat))/(m*arb.pi())**2*enclose(sum(max(v*v for v in j)for j in zip(*u,strict=True)))
    return (energy+low).union(energy+low+tail)


def replay(law):
    ctx.prec=350
    h=normalize_head(law)
    for v,l,u in zip(h[:4],(".172",".166",".081",".081"),(".201",".196",".1955",".23"),strict=True):
        assert enclose(Q(l))<v<enclose(Q(u))
    assert h[2]+enclose(Q(".64"))*h[3]>enclose(Q(".078"))
    assert h[2]-enclose(Q(".65"))*h[3]<enclose(Q(".196"))
    p=[json.loads((F/f"three_cell_d900_two_phase_{x}_price_0920.json").read_text())for x in ("west","top","apex")]
    ps=orbits(p)
    mat=finite_angular_matrices(tuple(map(Q,law["edges"])))
    U=tuple(price(q,h)for q in ps)
    lam=((0,Q(".4579")),(2,Q(".1863")),(6,Q(".3558")))
    assert sum(w for i,w in lam)==1
    H={}
    for i,w in lam:
        for j in range(len(ps)):
            key=tuple(sorted((i,j)))
            if i==j:
                H[key]=arb(0)
            elif key not in H:
                H[key]=dist(ps[i],ps[j],mat)
    grad=tuple(u-sum(enclose(w)*H[tuple(sorted((i,j)))]for i,w in lam)for j,u in enumerate(U))
    phi=sum(enclose(w)*U[i]for i,w in lam)-sum(
        enclose(w*v)*H[tuple(sorted((i,j)))]for i,w in lam for j,v in lam)/2
    lo=phi+min(x.lower()for x in grad)-sum(enclose(w)*grad[i]for i,w in lam)
    assert lo>enclose(Q(".01938"))
    print("full 18-template convex hull price lower",float(lo.lower()),"head",
          [float(v.mid())for v in h[:4]],"tangent value",float(phi.mid()),flush=True)
    radial=[]
    ed=tuple(map(Q,law["edges"]))
    weights=tuple(a-b for a,b in zip(ed[:-1],ed[1:],strict=True))
    den=law["denominator"]
    z=tuple(tuple(sum(Q(w)*Q(p[i],den)for w,p in k)-Q(1,3)for i in range(3))for k in law["law"])
    assert all(sum(r)==0 for r in z) and all(sum(p*r[i]for p,r in zip(weights,z,strict=True))==0 for i in range(3))
    for i,w in lam:
        radial.append(radial_difference(dict(ps[i],template=z),ps[i]))
    assert min(v.lower()for v in radial)>enclose(Q(".0214"))
    print("radial debit at the three used templates",[(i,float(v.lower()),float(v.upper()))
          for (i,w),v in zip(lam,radial,strict=True)],flush=True)



def aligned_interlaced_gain(law,expected_upper=Q("-.07")):
    """Compare the aligned gain in the limit of ordinary interlacing."""
    ctx.prec=350
    edges=tuple(map(Q,law["edges"]))
    rho=Q(".92")
    den=law["denominator"]
    atoms=tuple(tuple((Q(w),tuple(Q(x,den)for x in p))for w,p in ring)
                for ring in law["law"])
    z=tuple(tuple(enclose(sum(w*p[i]for w,p in ring)-Q(1,3))for i in range(3))for ring in atoms)
    mat=finite_angular_matrices(edges)
    total=arb(0)
    for n in range(0,len(mat),2):
        weights,coef=mat[n]
        zbar=tuple(sum(w*p[i]for w,p in zip(weights,z,strict=True))for i in range(3))
        total+=coef*sum(a*a for a in zbar)/(factorial(n//2)**2)
    for m in range(1,33):
        h=tuple(tuple(sum(enclose(w)*enclose(m*a[i]).sin_pi()for w,a in ring)
                      for i in range(3))for ring in atoms)
        ref=enclose(Q(m,3)).sin_pi()
        for n in range(m,len(mat),2):
            weights,coef=mat[n]
            Y=tuple(sum(w*p[i]for w,p in zip(weights,h,strict=True))for i in range(3))
            total+=2*coef*(sum(a*a for a in Y)-3*ref*ref)/((m*arb.pi())**2*
                         factorial((n-m)//2)*factorial((n+m)//2))
    tail=enclose((1+rho)*rho**len(mat))
    for n in range(33,len(mat)):
        m=33+(n-33)%2
        _,coef=mat[n]
        tail+=coef/(factorial((n-m)//2)*factorial((n+m)//2))
    assert total+tail<enclose(expected_upper)
    print("aligned gain upper for the interlaced width law",float((total+tail).upper()),flush=True)


def exact_field(law,m=32):
    den=law["denominator"]
    atoms=tuple(tuple((Q(w),tuple(Q(x,den)for x in p))for w,p in ring)
                for ring in law["law"])
    zero=tuple(tuple(sum(w*p[i]for w,p in ring)-Q(1,3)for i in range(3))for ring in atoms)
    out=[zero]
    for k in range(1,m+1):
        ref=enclose(Q(k,3)).sin_pi()
        out.append(tuple(tuple(sum(enclose(w)*enclose(k*a[i]).sin_pi()for w,a in ring)-ref
                               for i in range(3))for ring in atoms))
    return out


def full_debit(p,F,M):
    energy=radial_difference(dict(p,template=F[0]),p)
    assert len(p["price"]["probes"])==18
    high=len(F)-1
    d0=len(M)
    tail=arb(0)
    for m in range(1,high+1):
        tmpl=p["price"]["probes"][m-1] if m<=18 else [(0,0,0)]*len(F[0])
        u=tuple(tuple(x-enclose(Q(y,2**24))for x,y in zip(v,w,strict=True))
                for v,w in zip(F[m],tmpl,strict=True))
        norms=tuple(sum(a*a for a in v)for v in u)
        col=tuple(zip(*u,strict=True))
        dd=[arb(0)]*len(norms)
        term=arb(0)
        for n in range(m,d0,2):
            row,b=M[n]
            coef=2*b/(arb.pi()*m)**2/(factorial((n-m)//2)*factorial((n+m)//2))
            dd=[x+coef*y for x,y in zip(dd,row,strict=True)]
            term-=coef*sum(sum(a*b for a,b in zip(v,row,strict=True))**2 for v in col)
        dsum=sum(a*b for a,b in zip(dd,norms,strict=True))
        term+=dsum
        if m<=2:
            var=dsum-sum(sum(a*b for a,b in zip(v,dd,strict=True))**2 for v in col)/sum(dd)
            term-=enclose(Q(p["alpha"]))*var
        energy+=term
        tail+=2*enclose((1+R)*R**d0)/(m*arb.pi())**2*sum(max(v.abs_upper()**2 for v in j)for j in col)
    # Zero templates beyond the retained angular sum. Each centered sine
    # has absolute value at most two and each Dirichlet form is at most
    # its row. At each polar degree use the first omitted gamma ratio.
    omitted=enclose((1+R)*R**d0)
    for n in range(high+1,d0):
        m=high+1+(n-high-1)%2
        _,coef=M[n]
        omitted+=coef/(factorial((n-m)//2)*factorial((n+m)//2))
    tail+=24*omitted/(arb.pi()**2*high)
    return (energy+tail).upper()


def replay_averaged_debit(law):
    ctx.prec=350
    h=normalize_head(law)
    for v,l,u in zip(h[:4],(".172",".166",".05",".08"),(".201",".196",".15",".23"),strict=True):
        assert enclose(Q(l))<v<enclose(Q(u))
    assert h[2]+enclose(Q(".64"))*h[3]>enclose(Q(".078"))
    assert h[2]-enclose(Q(".65"))*h[3]<enclose(Q(".196"))
    p=[json.loads((F/f"three_cell_d900_two_phase_{x}_price_0920.json").read_text())for x in ("west","top","apex")]
    ps=orbits(p)
    mm=finite_angular_matrices(tuple(map(Q,law["edges"])))
    F0=exact_field(law)
    retained=tuple(price(q,h)-full_debit(q,F0,mm)for q in ps)
    lower=min(v.lower()for v in retained)
    print("minimum price on panel-averaged fields",float(lower),"head",[float(v.mid())for v in h[:4]],
          "attained by price number",min(range(18),key=lambda j:float(retained[j].lower())),flush=True)
    assert lower>enclose(Q(".00884"))
    radial,angular=interlacing_debit(law,p[0],mm)
    assert radial>enclose(Q(".0919")) and radial<enclose(Q(".091901"))
    assert angular>enclose(Q(".08273")) and angular<enclose(Q(".08275"))
    print("additional interlacing diagonal debit",radial.str(16),angular.str(16),flush=True)


def interlacing_debit(law,price,polar):
    edges=tuple(map(Q,law["edges"]))
    knots=tuple(-enclose(x).log()for x in edges[:-1])
    c,e=map(Q,(price["c"],price["tail"]))
    theta=tuple(tuple(map(Q,u))for u in price["theta"])
    rows=verified_radial_row(c,e,theta)
    den=law["denominator"]
    atoms=tuple(tuple((Q(w),tuple(Q(x,den)for x in v))for w,v in atom)
                for atom in law["law"])
    radial=arb(0)
    for panel,a,b in zip(atoms,knots,knots[1:]+(None,),strict=True):
        variance=sum(sum(w*x[i]**2 for w,x in panel)
                     -sum(w*x[i]for w,x in panel)**2 for i in range(3))
        assert variance>=0
        if variance:
            mass=sum(dt*weighted_mass(a,b,enclose(lo),None if hi is None else enclose(hi),origin)
                     for lo,hi,dt,origin in rows)
            radial+=enclose(variance)*mass
    angular=arb(0)
    extra=arb(0)
    high=32
    alpha=Q(price["alpha"])
    for m in range(1,high+1):
        variances=[]
        for panel in atoms:
            row=tuple((enclose(w),tuple(enclose(m*x).sin_pi()for x in v))for w,v in panel)
            variances.append(sum(sum(w*x[i]**2 for w,x in row)
                                 -sum(w*x[i]for w,x in row)**2 for i in range(3)))
        for n in range(m,len(polar),2):
            weights,coef=polar[n]
            coef=2*coef/((m*arb.pi())**2*factorial((n-m)//2)*factorial((n+m)//2))
            if m<=2:
                coef*=enclose(1-alpha)
            angular+=coef*sum(a*b for a,b in zip(weights,variances,strict=True))
        extra+=6*enclose((1+R)*R**len(polar))/(m*arb.pi())**2
    tail=enclose((1+R)*R**len(polar))
    for n in range(high+1,len(polar)):
        m=high+1+(n-high-1)%2
        _,coef=polar[n]
        tail+=coef/(factorial((n-m)//2)*factorial((n+m)//2))
    extra+=6*tail/(arb.pi()**2*high)
    return enclose(c-e)*radial,angular.union(angular+extra)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("hull","averaged"))
    args=parser.parse_args()
    source=Path(__file__).with_name("three_cell_d900_central_template_hull_0920.json")
    data=json.loads(source.read_text())
    if args.case in (None,"hull"):
        replay(data["hull_law"])
        aligned_interlaced_gain(data["hull_law"])
    if args.case in (None,"averaged"):
        replay_averaged_debit(data["panel_averaged_law"])


if __name__=="__main__":
    main()
