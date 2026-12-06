"""Directed radial rows for the labelled .920 dual certificate."""
from fractions import Fraction
from itertools import product
from math import comb, factorial

from flint import arb, arb_mat, arb_poly

GROUPS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 10, 11, 11, 12)
HEAD = [(m, ell) for m in range(1, 8) for ell in range(m % 2, m + 1, 2)]


def ac(x):
    q=Fraction(x)
    return arb(q.numerator)/q.denominator


def dot(a,b):
    return sum((u*v for u,v in zip(a,b,strict=True)),arb(0))


def tail(a,n=14):
    if a is None:
        return [arb(0)]*(n+1)
    z=(-a*a).exp()
    out=[z,a*z+arb.pi().sqrt()*a.erfc()/2]
    for k in range(2,n+1):
        out.append(a**k*z+ac(Fraction(k,2))*out[k-2])
    return out[:n+1]


def moments(a,b,n=14):
    return [u-v for u,v in zip(tail(a,n),tail(b,n),strict=True)]


def width_intervals(profile):
    # The reference fit208 in the common width hull packet is a step law.
    rows = [(Fraction(a), Fraction(b), list(map(Fraction, v)), list(map(Fraction, w)))
            for a, b, v, w in profile]
    assert all(v == w and min(v) > 0 and sum(v) == 1 for _, _, v, w in rows)
    assert rows[0][0] == 0 and rows[-1][1] == 1
    assert all(a < b for a, b, _, _ in rows)
    assert all(left[1] == right[0] for left, right in zip(rows, rows[1:]))
    e = [b for _, b, _, _ in reversed(rows)] + [Fraction(0)]
    rows = [v for _, _, v, _ in reversed(rows)]
    assert all(sum((e[i]-e[i+1])*row[j] for i, row in enumerate(rows)) == Fraction(1, 3)
               for j in range(3))
    physical=[None if y==0 else (-ac(y).log()).sqrt() for y in e]
    cuts=[arb(0),arb(1),arb(2),ac(Fraction(63,20))]
    pfull=[]
    for i,pt in enumerate(rows):
        a,b=physical[i:i+2]
        bounds=[a]+[u for u in cuts if a<u and (b is None or u<b)]+[b]
        for lo,hi in zip(bounds,bounds[1:]):
            panel=sum(lo is u or lo>u for u in cuts[1:])
            assert all((u is lo or u is hi or u<lo or (hi is not None and hi<u))for u in cuts[1:])
            pfull.append((lo,hi,panel,[ac(z)for z in pt]))
    return pfull


def basis(H,W):
    raw=[]
    for j in range(4):
        rows=[[arb(0)for _ in range(8)]for _ in range(14)]
        if j==3:
            rows[13][0]=arb(1)
        else:
            a,b=[(arb(0),arb(1)),(arb(1),arb(2)),(arb(2),ac(Fraction(63,20)))][j]
            u=arb_poly([-a/(b-a),1/(b-a)])
            for k in range(5):
                idx=GROUPS[5*j+k]
                pol=comb(4,k)*u**k*(1-u)**(4-k)
                for i,t in enumerate(pol.coeffs()):
                    rows[idx][i]+=t
        raw.append(rows)
    masses=[sum((dot(v[a],moments(lo,hi,7))
                for v,(lo,hi) in zip(raw,[(arb(0),arb(1)),(arb(1),arb(2)),(arb(2),ac(Fraction(63,20))),(ac(Fraction(63,20)),None)])),arb(0))
            for a in range(14)]
    assert all(u>0 for u in masses)
    assert abs(sum(masses)-1)<arb('1e-60')
    polys=[]
    Hm=arb_mat([[ac(v) for v in r]for r in H])
    Wm=arb_mat([[ac(v) for v in r]for r in W])
    for P in raw:
        P=arb_mat([[c/m for c in r]for r,m in zip(P,masses,strict=True)])
        mon=arb_mat([[arb(int(i==j+1))for i in range(8)] for j in range(7)])
        rem=mon-Hm.transpose()*P
        Q=Wm.transpose()*rem
        polys.append((P,rem,arb_mat(P.tolist()+Q.tolist())))
    return masses,polys,Hm,Wm


def signed_integ(poly,a,b,target=arb('1e-31')):
    if b is None:
        out=signed_integ(poly,a,arb(12),target)
        remainder=dot([abs(t)for t in poly],tail(arb(12),len(poly)-1))
        return out+arb(0,remainder.upper())
    mid=(a+b)/2
    radius=(b-a)/2
    centered=arb_poly(poly)(arb_poly([mid,1])).coeffs()
    err=sum((abs(v)*radius**k for k,v in enumerate(centered[1:],1)),arb(0))
    val=centered[0]+arb(0,err.upper())
    m=moments(a,b,len(poly)-1)
    if val>0:
        return dot(poly,m)
    if val<0:
        return -dot(poly,m)
    cost=(abs(val)*m[0]).upper()
    if cost<target:
        return arb(0,cost)
    assert a<mid<b
    return signed_integ(poly,a,mid,target)+signed_integ(poly,mid,b,target)


def physical_probes():
    ans=[]
    for m,ell in HEAD:
        j=(m-ell)//2
        norm=ac(Fraction(factorial(j),factorial(j+ell))).sqrt()
        a=[arb(0)]*8
        for k in range(j+1):
            a[ell+2*k]=norm*ac(Fraction((-1)**k*comb(j+ell,j-k),factorial(k)))
        ans.append(a)
    return ans


def directed_radial_data(packet, profile):
    H = packet['project']
    W = packet['normalize']
    scaling = packet['covariance_scales']
    assert len(H) == 14 and len(W) == 7 and len(scaling) == 42
    assert all(len(row) == 7 for row in H+W) and all(Fraction(v) > 0 for v in scaling)
    mass,polys,Hm,Wm=basis(H,W)
    winv=Wm.inv()
    steps=width_intervals(profile)
    polys_c=[F.tolist()for _,_,F in polys]
    poly_rem=[R.tolist()for _,R,_ in polys]
    cov=[[arb(0)for _ in range(42)]for _ in range(42)]
    widths=[[arb(0)for _ in range(3)]for _ in range(14)]
    colors=[[1/arb(2).sqrt(),1/arb(6).sqrt()],[-1/arb(2).sqrt(),1/arb(6).sqrt()],[arb(0),-2/arb(6).sqrt()]]
    cm=arb_mat(colors)
    direct=[[[arb(0)for _ in range(3)] for _ in range(1)]for _ in HEAD]
    probes=physical_probes()
    row_h=[]
    for a in probes:
        # x^j = sum_i Phi_i H_ij + sum_b Psi_b W^{-1}_{bj}.
        v=arb_mat([[x] for x in a[1:]])
        vr=Hm*v
        for i in range(14):vr[i,0]+=a[0]*mass[i]
        vc=winv*v
        row_h.append([vr[i,0]for i in range(14)]+[vc[i,0] for i in range(7)])
    abs_mass=[arb(0)for _ in HEAD]
    abs_var=[arb(0)for _ in HEAD]
    hh=[[[dot(a[1:],[R[i][k]for i in range(7)])
           for k in range(8)]for a in probes]for R in poly_rem]
    for lo,hi,g,p in steps:
        I=moments(lo,hi)
        C=arb_mat([[p[i]*(int(i==j)-p[j])for j in range(3)]for i in range(3)])
        G=cm.transpose()*C*cm
        P,_,F=polys[g]
        sm=F*arb_mat([[I[i+j]for j in range(8)]for i in range(8)])*F.transpose()
        for a,b,i,j in product(range(21),range(21),range(2),range(2)):
            cov[2*a+i][2*b+j]+=sm[a,b]*G[i,j]
        for a in range(14):
            im=dot(polys_c[g][a],I[:8])
            for i in range(3):
                widths[a][i]+=im*p[i]
        factor=(1-dot(p,p)).sqrt()
        for j,q in enumerate(probes):
            hv=signed_integ(hh[g][j],lo,hi)
            abs_mass[j]+=hv
            abs_var[j]+=factor*hv
            if HEAD[j][1]==0:
                v=dot(q,I[:8])
                for i in range(3):
                    direct[j][0][i]+=v*(p[i]-arb(1)/3)
    for p in widths:
        assert abs(sum(p)-1)<arb('1e-60')
    assert all(abs(dot(mass,[p[i]for p in widths])-arb(1)/3)<arb('1e-59')for i in range(3))
    w=arb(23)/25
    const=sum(((8-m)*w**m*dot(a[0],a[0]) for (m,l),a in zip(HEAD,direct,strict=True) if not l),arb(0))
    total_scale=[ac(v)for v in scaling]
    first_legendre=[1,-20,90,-140,70]
    leg=(3/(2*arb.pi())*signed_integ(first_legendre,arb(0),arb(1)))**2
    budgets=[(3*a/(2*arb.pi()))**2 for a in abs_mass]
    corr=[a*a for a in abs_var]
    Sscaled=[[cov[i][j]*total_scale[i]*total_scale[j]for j in range(42)]for i in range(42)]
    return {
        "dyadic_covariance_scales": scaling,
        "mass": mass,
        "width_table": widths,
        "covariance": cov,
        "covariance_scaled": Sscaled,
        "head_probes": row_h,
        "legendre_cap": leg,
        "residual_sine_caps": budgets,
        "residual_variance_caps": corr,
        "radial_objective_const": const
    }
