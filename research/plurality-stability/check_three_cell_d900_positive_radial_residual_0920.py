"""Directed radial and shared angular residual charges at .920."""
import argparse
import json
import lzma
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from flint import arb, arb_mat, ctx
from check_three_cell_d900_joint_moment_0920 import N, R, directions
from check_three_cell_d900_angular_rank_one_0920 import price_intercept
from check_three_cell_d900_positive_corner_0920 import phases
from check_three_cell_d900_positive_upper_right_0920 import tail_ellipsoid_upper, verified_radial_row
from check_three_cell_radial_angular_price_band import SCALE
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_residual_price import laguerre_values
from check_three_cell_scaled_hermite_chord import verify_d900_piecewise_chord
from three_cell_radial_angular_rank_probe import make_rank_probe


def means(law):
    scale=law["denominator"]
    return tuple(tuple(sum(Q(w)*Q(p[i],scale) for w,p in ring)-Q(1,3)
                       for i in range(3)) for ring in law["law"])


def common_steps(e0,e1,u0,u1):
    """Return survival endpoints and the difference of two step functions."""
    assert all(e[0]==1 and e[-1]==0 and all(a>b for a,b in zip(e,e[1:]))
               for e in (e0,e1))
    e=tuple(sorted(set(e0+e1),reverse=True))
    result=[]
    i0=i1=0
    for top in e[:-1]:
        while top<=e0[i0+1]:
            i0+=1
        while top<=e1[i1+1]:
            i1+=1
        result.append(tuple(a-b for a,b in zip(u0[i0],u1[i1],strict=True)))
    return e,tuple(result)


def weighted_mass(a,b,lo,hi,origin):
    """Enclose the mass of one intersection, with exp(-t) or sqrt(t) exp(-t)."""
    l0,l1=max(a.lower(),lo.lower()),max(a.upper(),lo.upper())
    upper_end=[x for x in (b,hi) if x is not None]
    u0=min((x.lower() for x in upper_end),default=None)
    u1=min((x.upper() for x in upper_end),default=None)
    if u1 is not None and l0>=u1:
        return arb(0)
    def survival(t):
        if t is None:
            return arb(0)
        return t.gamma_upper(arb(3)/2) if origin else (-t).exp()
    lower=(survival(l1)-survival(u0)).lower() if u0 is None or l1<u0 else arb(0)
    upper=(survival(l0)-survival(u1)).upper()
    return lower.union(upper)


def verify_residual(law,price):
    ctx.prec=780
    t0=tuple(map(Q,law["edges"]))
    t1=tuple(map(Q,price["edges"]))
    reference=means(law)
    template=tuple(tuple(map(Q,row)) for row in price["template"])
    edges,u=common_steps(t0,t1,reference,template)
    masses=[a-b for a,b in zip(edges,edges[1:])]
    assert all(sum(x)==0 for x in u)
    assert all(sum(m*x[i] for m,x in zip(masses,u,strict=True))==0 for i in range(3))
    c,e=(Q(price[k]) for k in ("c","tail"))
    theta=tuple(tuple(map(Q,row)) for row in price["theta"])
    rows=verified_radial_row(c,e,theta)
    phi=directions()
    T=arb_mat([[enclose(a) for a in row] for row in theta])

    knots=[-enclose(a).log() for a in edges[:-1]]
    weighted=arb(0)
    for (a,b),v in zip(zip(knots,knots[1:]+[None],strict=True),u,strict=True):
        norm=sum(x*x for x in v)
        if norm:
            for lo,hi,d,origin in rows:
                w=weighted_mass(a,b,enclose(lo),None if hi is None else enclose(hi),origin)
                weighted+=w*d*enclose(norm)
    ends=[]
    for q,t in zip(edges[:-1],knots,strict=True):
        v=laguerre_values(t,N)
        ends.append(tuple(enclose(q)*(v[j-1]-v[j]) for j in range(1,N+1)))
    ends.append((arb(0),)*N)
    moments=arb_mat([[sum(enclose(v[i])*(b[j]-a[j])
                     for a,b,v in zip(ends[:-1],ends[1:],u,strict=True))
                     for j in range(N)] for i in range(3)])
    ordinary=sum(enclose(R**(2*(j+1)))*moments[i,j]**2 for i in range(3) for j in range(N))
    probes=moments*arb_mat([[enclose(col[j]) for col in phi] for j in range(N)])
    correction=probes*T*probes.transpose()
    result=enclose(c-e)*weighted-ordinary+sum(correction[i,i] for i in range(3))
    assert result>0
    return result


def angular_residual(law,price,m):
    """Lower bound the angular squared residual in the same step direction."""
    radians=arb(m)
    base=(radians/3).sin_pi()
    width=law["denominator"]
    reference=tuple(tuple(
        sum(enclose(Q(weight))*((radians*enclose(Q(p[i],width))).sin_pi()-base)
            for weight,p in panel) for i in range(3)) for panel in law["law"])
    template=tuple(tuple(enclose(Q(x,SCALE)) for x in row)
                   for row in price["price"]["probes"][m-1])
    edges,u=common_steps(tuple(map(Q,law["edges"])),tuple(map(Q,price["edges"])),
                         reference,template)
    d=1-R*R
    times=[-enclose(e).log()/enclose(d) for e in edges[:-1]]
    row_mass=[arb(0) for _ in u]
    convolution=arb(0)
    scale=2*enclose(d)/(radians*arb.pi())**2
    for n in range(m,187,2):
        shape=1+arb(n)/2
        normalization=shape.gamma()
        endpoints=[t.gamma_upper(shape)/normalization for t in times]+[arb(0)]
        weights=[a-b for a,b in zip(endpoints,endpoints[1:])]
        coefficient=scale*enclose(R**n)*normalization**2/(factorial((n-m)//2)*factorial((n+m)//2))
        row_mass=[a+coefficient*b for a,b in zip(row_mass,weights,strict=True)]
        convolution+=coefficient*sum(sum(a*b for a,b in zip(weights,col,strict=True))**2
                                     for col in zip(*u,strict=True))
    mass=sum(row_mass)
    rank=make_rank_probe(R,186,m,mass,edges)
    weight_rank=[a-rank.center_coefficient*b for a,b in zip(rank.masses,row_mass,strict=True)]
    variance=(sum(a*sum(b*b for b in vec) for a,vec in zip(row_mass,u,strict=True))
              -sum(sum(a*b for a,b in zip(row_mass,col,strict=True))**2
                   for col in zip(*u,strict=True))/mass)
    j=Q(".804") if m==1 else Q(".799")
    rank_square=sum(sum(a*b for a,b in zip(weight_rank,col,strict=True))**2
                    for col in zip(*u,strict=True))
    diagonal=sum(a*sum(b*b for b in vec) for a,vec in zip(row_mass,u,strict=True))
    # The omitted terms are the nonnegative variance tail of the kernel.
    return (diagonal-convolution-enclose(rank.alpha)*variance+enclose(j)*rank_square).lower()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=Path(__file__).resolve().parent
    parser.add_argument("--input",type=Path,default=source/"three_cell_d900_positive_upper_right_0920.json.xz")
    parser.add_argument("--full-price",action="store_true")
    args=parser.parse_args()
    with lzma.open(args.input,"rt") as file:
        data=json.load(file)
    regions={
        "full": ((".208",".229",".106",".125"),".000607",".000300",".0088",".00893463",".0129",".01687008"),
        "upper right": ((".227",".229",".124",".125"),".001030",".000100",".0102",".00898561",".0148",".01685539"),
    }
    assert {row["first_scope_name"] for row in data["prices"]}==set(regions)
    for row in data["prices"]:
        name=row["first_scope_name"]
        terms,left,right,radius,gram_floor,joint_radius,joint_floor=regions[name]
        domain=tuple(map(Q,terms))
        assert domain==tuple(map(Q,row["first_scope"])) and Q(row["rate"])==R
        assert Q(row["rate"])==Q(row["c"]) and row["resolution"][3]==186
        if args.full_price:
            price_intercept(row,tuple(row["resolution"]))
        value=verify_residual(data["law"],row)
        assert value>enclose(Q(gram_floor))
        phase_data=phases(row)
        outer=tail_ellipsoid_upper(row,domain,Q(radius),phase_data)
        upper=(outer-enclose(Q(9,16)*Q(gram_floor))).upper()
        assert upper<enclose(-Q(right))
        chord=verify_d900_piecewise_chord(Q(left),Q(right))
        print(name,"radial Gram lower",gram_floor,"squared radius",radius,
              "combined right gain upper",float(upper),"strict chord surplus",float(chord),flush=True)
        angle=[angular_residual(data["law"],row,m) for m in (1,2)]
        total=value+sum(angle)
        assert total>enclose(Q(joint_floor))
        outer=tail_ellipsoid_upper(row,domain,Q(joint_radius),phase_data)
        upper=(outer-enclose(Q(9,16)*Q(joint_floor))).upper()
        assert upper<enclose(-Q(right))
        print(name,"shared Gram lower",joint_floor,"squared radius",joint_radius,
              "combined right gain upper",float(upper),flush=True)


if __name__=="__main__":
    main()
