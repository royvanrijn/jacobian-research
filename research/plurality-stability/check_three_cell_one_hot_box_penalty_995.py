'''Directed full angular penalty from the five-vertex consistency cut.'''
import json
from fractions import Fraction as Q

from flint import arb, ctx

from check_three_cell_signed_two_mode_no_go_995 import INPUT
from check_three_cell_radial_angular_prices import enclose


CORE=(24,30)  # inclusive indices
OUTER=(80,80)
CUT=(
    ("W","X",1),("W","Y",2),("Z","W",1),("Z","X",-1),
    ("Z","T",-1),("T","W",-1),("T","X",-1),("Z","Y",-2),("X","Y",-2),
)
SAME_MIXED={frozenset(("Z","X")),frozenset(("Z","W"))}


def concentration(radial,first,second,rho,d):
    return tuple(2*rho*(radial[first][i]*radial[second][i]).sqrt()/d for i in range(2))


def slope_lower(a,lo,hi,pi):
    left,right=tuple(2*pi*enclose(x) for x in (lo,hi))
    sin_lower=min(left.sin().lower(),right.sin().lower())
    cos_lower=right.cos().lower()
    exponent=(a[0] if cos_lower>=0 else a[1])*cos_lower
    value=2*pi*a[0]*sin_lower*exponent.exp()
    assert value>0
    return value.lower()


def main():
    ctx.prec=300
    data=json.loads(INPUT.read_text())
    r=Q(data["rate"])
    assert r==Q(199,200)
    rho=enclose(r)
    d=enclose(1-r*r)
    edges=tuple(map(Q,data["survival"]))
    masses=tuple(map(Q,data["single_label_mass"]))
    assert all(masses[k]==0 for k in range(CORE[0],CORE[1]+1))
    m=min(masses[OUTER[0]:OUTER[1]+1])
    M=max(masses[OUTER[0]:OUTER[1]+1])
    assert 0<m<=M<Q(1,2)
    all_widths_max=max(M,(1-m)/2)
    h=m/6
    eps=h/8
    u=eps/4
    angles={"X":Q(0),"Y":Q(1,2)-eps,"W":h,"Z":2*eps,"T":Q(1,2)-3*eps}
    pool={k:0 if k in "XYW" else 1 for k in angles}
    radial=tuple(tuple(-enclose(edges[k]).log()
                       for k in (span[0],span[1]+1)) for span in (CORE,OUTER))
    assert all(0<a<b for a,b in radial)
    weights=tuple(d*((-a/d).exp()-(-b/d).exp()) for a,b in radial)
    pi=arb.pi()
    maxima=[arb(0) for _ in range(3)]
    perfect=Q(0)
    for x,y,c in CUT:
        distance=abs(angles[x]-angles[y])
        lo,hi=distance-2*u,distance+2*u
        assert 0<lo<hi<Q(1,2)
        group=pool[x]+pool[y]
        if group==0:
            perfect+=c*(1-2*distance)
        elif group==1:
            if frozenset((x,y)) in SAME_MIXED:
                assert hi<m/4
            else:
                assert lo>Q(1,2)-m/4
        else:
            assert lo>all_widths_max
        a=concentration(radial,pool[x],pool[y],rho,d)
        w=slope_lower(a,lo,hi,pi)
        maxima[group]+=abs(c)/(8*enclose(u*u)*w)
    assert perfect==1+2*h
    wc,wo=weights
    total=tuple(B/d/A for B,A in zip((wc*wc,2*wc*wo,wo*wo),maxima,strict=True))
    penalty=2*enclose(h)*min(x.lower() for x in total)
    assert penalty>enclose(Q("4.6e-15"))
    print("loss on the .995 width fixture at least",float(penalty.lower()),flush=True)
    print("pooled surplus factors",tuple(float(x.lower()) for x in total),flush=True)


if __name__=="__main__":
    main()
