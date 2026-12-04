"""Directed continuous conditional centroid exclusion of one core mass box."""
from argparse import ArgumentParser
from io import BytesIO
import lzma
from pathlib import Path

from flint import arb, ctx
import numpy as np

ctx.prec=128

def literal(x):
    return arb(float(x))

def panel_moments(direction, core_radius, angular_count=12):
    """Gaussian masses and conditional means/variances of v dot x."""
    vx,vy=direction
    width=2*arb.pi()/angular_count
    radial_split=(2*arb(2).log()).sqrt()
    def tail1(r):
        return r*(-r*r/2).exp()+(arb.pi()/2).sqrt()*(r/arb(2).sqrt()).erfc()
    def radial(r):
        if r is None:
            return arb(0),arb(0),arb(0)
        t=(-r*r/2).exp()
        return t,tail1(r),(r*r+2)*t
    def l2(a):
        return a*a
    bounds=[arb(0),radial_split,core_radius]
    for j in range(2):
        v0=radial(bounds[j]); v1=radial(bounds[j+1])
        ring_mass=v0[0]-v1[0]
        er1=(v0[1]-v1[1])/ring_mass
        er2=(v0[2]-v1[2])/ring_mass
        for ell in range(angular_count):
            l=ell*width
            h=(ell+1)*width
            ang1=(vx*(h.sin()-l.sin())+vy*(l.cos()-h.cos()))/width
            ang2=(l2(vx)+l2(vy))/2
            ang2+=((l2(vx)-l2(vy))*((2*h).sin()-(2*l).sin())
                  +2*vx*vy*((2*l).cos()-(2*h).cos()))/(4*width)
            mean=er1*ang1
            var=er2*ang2-l2(mean)
            assert var>0
            yield ring_mass/angular_count,mean,var.sqrt()


# Affine tangent centers and positive scales, in units of 1/10000.
TANGENTS = [(2842,1599),(826,2438),(-301,2061),(-1185,1118),
            (-1528,400),(-1274,1437),(-1448,1469),(-1856,837),
            (-1163,1961),(490,2700),(1962,2421),(3439,400),
            (2379,2039),(247,2354),(-721,1724),(-1436,400),
            (-1497,400),(-102,2382),(-267,2473),(-2003,400),
            (-1756,1134),(-121,2572),(1419,2615),(3055,1394)]

def affine_row(v,moments,parameters):
    """One necessary linear conditional gauge gate on s and pair masses."""
    pi=arb.pi()
    m=arb(3).sqrt()/(2*(2*pi).sqrt())
    a=[m*(v[0]*((i+arb(1)/2)*2*pi/3).cos()
          +v[1]*((i+arb(1)/2)*2*pi/3).sin()) for i in range(3)]
    result=[]
    coeff_s=arb(0)
    for (p,mean,sig),(center,tau) in zip(moments,parameters,strict=True):
        assert tau>0
        coeff_s+=p*sig*tau/2
        row=[]
        for aa in a:
            diff=aa-center
            row.append(p*(mean*aa+sig*diff*diff/(2*tau)))
        result.append(row)
    return coeff_s,result

WITNESS = Path(__file__).with_name("three_cell_b12_panel_positive_witness.npz.xz")


def load_witness(path):
    return np.load(BytesIO(lzma.decompress(path.read_bytes())))


def check(witness, radius):
    data = load_witness(witness)
    p=len(data["mass"])
    assert p==24
    k=34
    v=(-arb(9955)/10000,arb(948)/10000)
    s=data["q"][k]
    joint=data["U"][k].reshape(p,3)
    centroid=arb(3).sqrt()/(2*(2*arb.pi()).sqrt())
    params=[(arb(b)/10000,arb(t)/10000) for b,t in TANGENTS]
    moments=list(panel_moments(v,arb(12)))
    coeff_s,rows=affine_row(v,moments,params)
    tail=(12+arb(1)/12)*(-arb(72)).exp()
    coeff_s+=centroid*(v[0]*v[0]+v[1]*v[1])*tail
    bound=coeff_s*literal(s)
    lipschitz=abs(coeff_s)
    for row,m in zip(rows,joint,strict=True):
        for x,y in zip(row,m,strict=True):
            bound+=x*literal(y)
            lipschitz+=abs(x)
    box_bound=bound+radius*lipschitz
    assert bound < arb("-.01293872")
    assert lipschitz < arb(".949556")
    assert box_bound < arb("-.00344316")
    print("Conditioning index, label probability",k, s)
    print("Rational probe direction",v)
    print("Affine continuous upper bound at witness",bound)
    print("Box L-infinity radius",radius,"Lipschitz coefficient",lipschitz)
    print("Whole-box upper bound",box_bound)

if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--witness", type=Path, default=WITNESS)
    args = parser.parse_args()
    check(args.witness, arb(1)/100)
