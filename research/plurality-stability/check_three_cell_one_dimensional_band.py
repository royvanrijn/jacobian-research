"""Directed one-dimensional upper bounds from ordered agreement triangles."""

import json
import lzma
from fractions import Fraction
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_three_cell_phase_rate_transport import simplex
from check_three_cell_radial_angular_prices import enclose


INPUT = Path(__file__).with_name("three_cell_one_dimensional_band.json.xz")
CUTOFF = Fraction(7, 2)


def normal_density(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def normal_cdf(x):
    return (1+(x/arb(2).sqrt()).erf())/2


def bernstein_panel(l,u):
    left, right = enclose(l), enclose(u)
    gap = enclose(u-l)
    density_left, density_right = normal_density(left), normal_density(right)
    mass = normal_cdf(right)-normal_cdf(left)
    raw_first = density_left-density_right
    raw_second = mass+left*density_left-right*density_right
    first = (raw_first-left*mass)/gap
    second = (raw_second-2*left*raw_first+left*left*mass)/gap**2
    return mass-2*first+second,2*(first-second),second


def nodal_objective(cells, rate):
    step = 2*CUTOFF/cells
    xs = [enclose(-CUTOFF+j*step/2) for j in range(2*cells+1)]
    count = len(xs)
    w = [arb(0)]*count
    for j in range(cells):
        left = -CUTOFF+j*step
        for offset,mass in enumerate(bernstein_panel(left,left+step)):
            w[2*j+offset]+=mass
    assert min(w)>0
    d = 1-rate**2
    K = arb_mat(count,count, [((2*rate*x*y-rate**2*(x*x+y*y))/(2*d)).exp()/d.sqrt()
                               for x in xs for y in xs])
    stencil = arb_mat(count,count)
    for i in range(count):
        stencil[i,i] = 1 if i%2==0 else 2
        if i%2:
            stencil[i,i-1]=stencil[i,i+1]= -arb(1)/2
    controls = stencil*K*stencil.transpose()
    w.append(2*normal_cdf(-enclose(CUTOFF)))
    assert sum(w).contains(1)
    return w, controls


def interpolation_error(cells, rate):
    step=enclose(2*CUTOFF/cells)
    cutoff=enclose(CUTOFF)
    d=1-rate**2
    kappa=rate**2/d
    third=kappa**(arb(3)/2)*(8*normal_density(arb(3).sqrt())+2*normal_density(arb(0)))
    peano=step**3*(cutoff*step).exp()/96
    return 4*normal_cdf(-cutoff)+2*peano*third+6*peano**2*(kappa+rate/d)**3


def verify_row(row):
    rate=enclose(Fraction(row["high"]))
    scale=row["scale"]
    cells=row["cells"]
    assert type(scale) is int and scale>0 and type(cells) is int and cells>0
    weights,controls = nodal_objective(cells,rate)
    n=len(weights)
    assert len(row["balance"])==n and all(type(v) is int for v in row["balance"])
    balance=[arb(v)/scale for v in row["balance"]]
    result=sum(balance)/3
    res={}
    for i in range(n):
        for j in range(i,n):
            coefficient = controls[i,j]*weights[i]*weights[j] if j<n-1 else arb(0)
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
    error=interpolation_error(cells,rate)
    opportunity=simplex(enclose(Fraction(row["low"]))) - result - error
    print("band",row["low"],row["high"],"finite upper",float(result.upper()),
          "interpolation error",float(error.upper()),"stability gap",float(opportunity.lower()),flush=True)
    assert opportunity > enclose(Fraction(7,1000))
    assert normal_cdf(enclose(Fraction(430,1000))) < arb(2)/3
    assert normal_cdf(enclose(Fraction(431,1000))) > arb(2)/3
    isoperimetric = normal_density(enclose(Fraction(431,1000)))
    kappa = isoperimetric*(1-rate**2).sqrt()/(rate*(2/arb.pi()).sqrt())
    lower_rate = enclose(Fraction(row["low"]))
    centroid = opportunity*(1-rate)*kappa/(1-lower_rate**2*kappa)
    assert centroid > enclose(Fraction(1,32000))
    print("centroid square lower",float(centroid.lower()),flush=True)


if __name__ == "__main__":
    ctx.prec = 256
    current=Fraction(22,25)
    for row in json.loads(lzma.decompress(INPUT.read_bytes())):
        lower,upper=(Fraction(row[key]) for key in ("low","high"))
        assert lower==current and lower<upper
        verify_row(row)
        current=upper
    assert current==Fraction(97,100)
