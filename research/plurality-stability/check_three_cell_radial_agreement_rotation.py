"""Directed radial Mehler agreement bounds from certified rational LP prices."""
import json
import lzma
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx


def outward(x):
    return arb(x.numerator)/x.denominator


def normal_density(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def simplex(r):
    a = (-r).acos()
    b = (r/2).acos()
    return arb(1)/3+3*(a*a-b*b)/(4*arb.pi()**2)


def bernstein_panel(l,u):
    left,right=outward(l),outward(u)
    gap=outward(u-l)
    z,w=(-left*left/2).exp(),(-right*right/2).exp()
    mass=z-w
    raw_first=left*z-right*w+(arb.pi()/2).sqrt()*(
        (right/arb(2).sqrt()).erf()-(left/arb(2).sqrt()).erf())
    raw_second=(left*left+2)*z-(right*right+2)*w
    first=(raw_first-left*mass)/gap
    second=(raw_second-2*left*raw_first+left*left*mass)/gap**2
    return mass-2*first+second,2*(first-second),second


def nodal_objective(cells, rate, cutoff):
    step=cutoff/cells
    xs=[outward(j*step/2) for j in range(2*cells+1)]
    count=len(xs)
    w=[arb(0)]*count
    for j in range(cells):
        left=j*step
        for offset,mass in enumerate(bernstein_panel(left,left+step)):
            w[2*j+offset]+=mass
    assert min(w)>0
    d=1-rate**2
    K=arb_mat(count,count,[
        (-(rate**2)*(x*x+y*y)/(2*d)).exp()*(rate*x*y/d).bessel_i(0)/d
        for x in xs for y in xs
    ])
    stencil=arb_mat(count,count)
    for i in range(count):
        stencil[i,i]=1 if i%2==0 else 2
        if i%2:
            stencil[i,i-1]=stencil[i,i+1]=-arb(1)/2
    controls=stencil*K*stencil.transpose()
    w.append((-outward(cutoff)**2/2).exp())
    assert sum(w).contains(1)
    return w,controls


def interpolation_error(cells, rate, cutoff):
    h=outward(cutoff/cells)
    T=outward(cutoff)
    d=1-rate**2
    kappa=rate**2/d
    third=kappa**(arb(3)/2)*(8*normal_density(arb(3).sqrt())+2*normal_density(arb(0)))
    inner=3*h**3*(h*h/2).exp()/128
    outer=2*h**3*(T*h).exp()/96
    single=outer+inner*(1-(-h*h/2).exp())
    peano=max(inner.upper(),outer.upper())
    return 2*(-T*T/2).exp()+2*single*third+6*peano**2*(kappa+rate/d)**3


def mixing_debit(rate,M):
    first=(16/arb.pi()**2)*M*M*(1+(2/(3*M)).log())
    return rate**2*M+(rate-rate**2)*first


def verify_row(row,transfer_cap):
    lower, upper=(outward(Fraction(row[key])) for key in ("low","high"))
    scale=row["scale"]
    cells=row["cells"]
    cutoff=Fraction(row["cutoff"])
    assert type(scale) is int and scale>0 and type(cells) is int and cells>0
    weights,controls=nodal_objective(cells,upper,cutoff)
    n=len(weights)
    assert len(row["balance"])==n and all(type(v) is int for v in row["balance"])
    balance=[arb(v)/scale for v in row["balance"]]
    result=sum(balance)/3
    res={}
    for i in range(n):
        for j in range(i,n):
            coefficient=controls[i,j]*weights[i]*weights[j] if j<n-1 else arb(0)
            if i==j:
                res[i,j]=coefficient-balance[i]*weights[i]
            else:
                res[i,j]=2*coefficient-balance[i]*weights[j]-balance[j]*weights[i]
    for i,j,k,v in row["triangles"]:
        assert all(type(t) is int for t in (i,j,k,v))
        assert 0<=i<j<k<n and v>=0
        price=arb(v)/scale
        res[i,j]-=price
        res[j,k]-=price
        res[i,k]+=price
        result+=price
    for (i,j),coefficient in res.items():
        minimum=arb(1)/3 if i==j else arb(0)
        result+=max(coefficient.upper(),(minimum*coefficient).upper())
    error=interpolation_error(cells,upper,cutoff)
    gap=simplex(lower)-result-error
    print("band",row["low"],row["high"],"finite upper",float(result.upper()),
          "interpolation error",float(error.upper()),"stability gap",float(gap.lower()),flush=True)
    direct_cap=outward(Fraction(row["direct_cap"]))
    direct_gap=gap-mixing_debit(upper,direct_cap)
    assert direct_gap>0, (row["low"],row["high"],direct_gap)
    if row["transfer"]:
        assert transfer_cap>0 and direct_cap>=transfer_cap
        slope=(1-result-error-mixing_debit(upper,transfer_cap))/lower.acos()
        print("  transfer quotient lower",float(slope.lower()),flush=True)
        assert slope>outward(Fraction(2409,5000)), (row["low"],row["high"],slope)
        assert outward(Fraction(2409,5000))-3/(2*arb.pi())>outward(Fraction(1,250))


if __name__=="__main__":
    ctx.prec=192
    path=Path(__file__).with_name("three_cell_radial_agreement_rotation.json.xz")
    data=json.loads(lzma.decompress(path.read_bytes()))
    transfer_cap=outward(Fraction(data["transfer_cap"]))
    start=Fraction(data["transfer_start"])
    end=Fraction(data["transfer_end"])
    assert 0<start<end<1 and 2*end*end-1>=start
    current=start
    for row in data["rows"]:
        lower,upper=(Fraction(row[key]) for key in ("low","high"))
        assert lower==current and lower<upper
        assert type(row["transfer"]) is bool
        if row["transfer"]:
            assert upper<=end
        else:
            assert lower>=end
        verify_row(row,transfer_cap)
        current=upper
    assert end in [Fraction(row["high"]) for row in data["rows"] if row["transfer"]]
    print("Uniform rotation-chain mixing cap",data["transfer_cap"],"from",data["transfer_start"],"to 1.")
