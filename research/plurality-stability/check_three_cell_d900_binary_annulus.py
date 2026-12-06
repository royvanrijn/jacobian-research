"""Directed D900 binary-contrast comparison with a movable annular reference."""
import argparse
from bisect import bisect_right
from fractions import Fraction as Q
import json
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_poly, ctx

from check_three_cell_d900_binary_cap import D900, check_rows, simplex
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values

INPUT = Path(__file__).with_name("three_cell_d900_binary_annulus.json")
LEFT = INPUT.with_name("three_cell_d900_exterior_0892.json.xz")

from check_three_cell_d900_joint_moment_band import FIRST, LEFT_MARGIN, left_endpoint


def laguerre_polynomial(probe):
    return arb_poly([
        enclose(sum(c*Q((-1)**k*comb(n,k),factorial(k))
                    for n,c in enumerate(probe, 1) if n >= k))
        for k in range(len(probe)+1)
    ])


def moments(a, b, j):
    def at(x):
        lag = laguerre_values(x, j)
        return [(-x).exp()*(left-right) for left,right in zip(lag,lag[1:])]
    return [x-y for x,y in zip(at(a),at(b),strict=True)]


def score_curvature(a, b, d, k, degree=280):
    def maximum_difference(q):
        assert q<degree
        previous=(-q).exp()*q
        bound=arb(0)
        for j in range(2,degree+1):
            p=previous*q/j
            bound=max(bound,abs(p-previous).upper())
            previous=p
        return max(bound,previous.upper())
    return k*k*(maximum_difference(a/d)+maximum_difference(b/d))


def score_function(a, b, d, k, shift, degree=280):
    def central(q):
        p=(-q).exp()
        out=[p]
        for j in range(1,degree+1):
            p*=q/j
            out.append(out[-1]+p)
        return out
    masses=[x-y for x,y in zip(central(a/d),central(b/d),strict=True)]
    def score(t):
        x=k*t
        p=(-x).exp()
        mass=p
        value=p*masses[0]
        for j in range(1,degree+1):
            p*=x/j
            mass+=p
            value+=masses[j]*p
        return value+arb(0).union(max(arb(0),(1-mass).upper()))-shift
    return score


def contrast_support(price, coefficient, width, pi):
    """Upper bound on max_{|v|<=width} price*v - coefficient*sin²(pi*v/2)."""
    c=abs(price).upper()
    b=max(arb(0),coefficient.lower())
    if not b:
        return (c*width).upper()
    endpoint=(c*width-b*(pi*width/2).sin()**2).upper()
    ratio=2*c/(pi*b)
    if ratio>1:
        return max(arb(0),endpoint)
    if not ratio<1:
        # Handles an interval straddling the turning value.
        return (c*width).upper()
    root=ratio.asin()/pi
    interior=(c*root-b*(pi*root/2).sin()**2).upper()
    return max(arb(0),endpoint,interior) if not root>width else max(arb(0),endpoint)


def verify(entry):
    rate=Q(entry["rate"])
    shell=Q(entry["shell"])
    degree=int(entry["degree"])
    keys=("h","h2","g0","g1","g2")
    modes=((1,),(0,2),(0,),(1,),(2,))
    rational=[[Q(x) for x in entry[key]] for key in keys]
    assert all(x>0 for row in rational for x in row)
    assert all(x>=y for x,y in zip(*rational[:2],strict=True))
    divisions=int(entry.get("divisions",180))
    core_mesh=int(entry.get("core_mesh",100))
    cap=36
    ctx.prec=max(1250,20*degree)
    def mesh_point(x):
        if x=="a": return -enclose(Q(1,3)+shell).log()
        if x=="b": return -enclose(shell).log()
        return enclose(Q(x))
    cut_keys=[x if x in ("a","b") else Q(x) for x in entry["cuts"]]
    cuts=[mesh_point(x) for x in cut_keys]
    assert cuts[0].is_zero() and cuts[-1] > cap
    assert all(a<b for a,b in zip(cuts,cuts[1:]))
    weights=[[enclose(x) for x in row] for row in rational]
    tail=check_rows(rate,degree,cuts[:-1]+[None],weights,modes)

    ctx.prec=160
    d=enclose(1-rate**2)
    k=enclose(rate**2/ (1-rate**2))
    t_a,t_b=(mesh_point(x) for x in ("a","b"))
    reference_coeff=moments(t_a,t_b,120)
    S=arb(1)/9+sum(enclose(rate**(2*j))*c*c for j,c in enumerate(reference_coeff,1))
    S+=enclose(Q(2,9)*rate**242)
    e1=sum(enclose(c)*m for c,m in zip(D900,reference_coeff))
    lam,mu,xi,eta=map(enclose,(Q(entry[key]) for key in ("lam","mu","xi","eta")))
    assert lam>=0 and xi>=0
    budget=lam*(e1-enclose(Q(entry["y1min"])))
    budget-=xi*enclose(Q(entry["contrast_min"]))
    score_dd=score_curvature(t_a,t_b,d,k)
    U_no_shift=score_function(t_a,t_b,d,k,arb(0))
    u0=U_no_shift(t_a)
    U=score_function(t_a,t_b,d,k,u0)
    probe=laguerre_polynomial(D900)
    center_probe=probe(t_a)
    polynomial=-lam*(probe-center_probe)+mu
    contrast=xi*(probe-center_probe)+eta
    def derivatives(poly):
        q=poly.derivative().derivative()
        return [q(arb_poly([arb(j),arb(1)])) for j in range(cap)]

    P2,C2=map(derivatives,(polynomial,contrast))
    cut_pos=dict(zip(cut_keys,cuts,strict=True))
    def order(x):
        return float(cut_pos[x].mid()) if x in cut_pos else float(Q(x))
    mesh=sorted(set([Q(j,core_mesh) for j in range(8*core_mesh+1)]
                    +[Q(j,40) for j in range(321,cap*40+1)]
                    +[x for x in cut_keys if order(x)<cap]),key=order)
    mesh_keys=mesh
    mesh=[cut_pos[x] if x in cut_pos else mesh_point(x) for x in mesh_keys]
    assert all(a<b for a,b in zip(mesh,mesh[1:]))
    ends=[((-t).exp(),(3*U(t)+polynomial(t)),contrast(t)) for t in mesh]
    cuts=[mesh_point(x) for x in cut_keys]
    pi=arb.pi()
    grids=[]
    for disk in (0,1):
        grid=[]
        for j in range(divisions+1):
            e=enclose(Q(j,divisions))
            w=e if disk==0 else 1-e
            grid.append((e,e**2,(pi*e).sin()**2,w,(pi*w/2).sin()**2))
        grids.append(grid)
    integral=arb(0)
    base=arb(0)
    for j,(a,b) in enumerate(zip(mesh,mesh[1:])):
        center=(a+b)/2
        w_index=bisect_right(cuts,center)-1
        assert (mesh_keys[j]==cut_keys[w_index] or cuts[w_index]<a)
        assert (mesh_keys[j+1]==cut_keys[w_index+1] or b<cuts[w_index+1])
        disk=int(center<t_a or center>t_b)
        assert not (a<t_a<b or a<t_b<b)
        side=2*disk-1
        h1,h2,g0,g1,g2=[row[w_index] for row in weights]
        h_l=4*(h1-h2)/pi**2
        h0=h2/2+h_l if disk else arb(0)
        base+=h0*(ends[j][0]-ends[j+1][0])
        dl,dh=ends[j][0],ends[j+1][0]
        wr=(dl-dh*(1+b-a))/(b-a)
        wl=dl-dh-wr
        assert wl>0 and wr>0
        index=min(cap-1,int(float(center.mid())))
        z=a.union(b)-index
        err=((abs(P2[index](z))+3*score_dd+abs(C2[index](z)))*(b-a)**2/8).upper()
        err+=((3*abs(g0-g2)+6*abs(g1-g2)+3*pi**2*h_l/2)/(8*divisions**2)).upper()
        for (dc,price,cprice),w_weight in ((ends[j],wl),(ends[j+1],wr)):
            maximum=arb(0)
            for e,e2_,sine,w,sinehalf in grids[disk]:
                cost=h_l*sinehalf
                value=((side*price+3*(g2+tail)/2)*e+3*(g0-g2)*e2_/2
                       +3*(g1-g2)*sine/pi**2+h2*w/2+cost-h0
                       +contrast_support(cprice,cost,w,pi))
                maximum=max(maximum,value.upper())
            integral+=w_weight*(maximum+err)
    final=bisect_right(cuts,arb(cap))-1
    hf=max(x.upper() for row in weights[:2] for x in row[final:])
    gf=max(x.upper() for row in weights[2:] for x in row[final:])
    small=arb(-cap).exp()
    base+=hf*small/2
    tail_price=small*(3+abs(mu+lam*center_probe)+abs(eta-xi*center_probe)
                      +3*(gf+tail)/2+hf/2)
    tail_price+=small.sqrt()*(abs(lam)+abs(xi))*enclose(sum(q*q for q in D900)).sqrt()
    upper=arb(1)/6+3*S/2-simplex(rate)+tail/3+base+budget+integral+tail_price
    print(entry["name"],"upper",upper.upper().str(14),
          "base",base.upper().str(11),"budget",budget.upper().str(11),
          "integral",integral.upper().str(11),"tail",tail_price.upper().str(8),flush=True)
    assert upper < -enclose(Q(entry["margin"]))
    return upper


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-left",action="store_true")
    options=parser.parse_args()
    entry=json.loads(INPUT.read_text())
    assert Q(entry["rate"])==Q(".920")
    assert Q(entry["margin"])>=LEFT_MARGIN
    for b in FIRST:
        assert -b[2]>=Q(entry["y1min"]) and b[0]-b[1]>=Q(entry["contrast_min"])
    verify(entry)
    left_endpoint(LEFT,options.full_left)
    r0,r1=Q(".892"),Q(".920")
    # Same rational upper for S_r''(simplex) used in the existing left-right join.
    curvature=3/(2*Q("3.14")**2)*(1/Q(".39")**2+r1*(Q("22/7")-Q(".4"))/Q(".39")**3)
    assert 1-r1**2>Q(".39")**2 and 2*(1-r1)==Q(".4")**2
    assert curvature<Q("7.5")
    reserve=LEFT_MARGIN-Q("7.5")*(r1-r0)**2/8
    assert reserve==Q(".002045")
    print("full first triangle on [.892,.920], deficit >",reserve,flush=True)


if __name__=="__main__":
    main()
