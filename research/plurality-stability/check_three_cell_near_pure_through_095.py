
from fractions import Fraction as Q
import math
from flint import arb,arb_poly,ctx
from check_three_cell_joint_radial_head import A,B,HEAD
from check_three_cell_radial_purity_extension import RADIAL_CAPS,simplex
from check_three_cell_radial_angular_prices import enclose

# Laguerre order four top-mass witnesses. All coordinates are scaled by 10^8.
WITNESSES=(
    (Q(1,3),24684315,(22410776,193506335,442832361,941250527)),
    (Q(2,3),-40415592,(55358370,138392311,469656838,936592479)),
)
R8=Q(".107268")
BANDS=(
    (".892",".90",".1218"),
    (".90",".91",".1083"),
    (".91",".92",".0926"),
    (".92",".93",".0738"),
    (".93",".94",".0505"),
    (".94",".945",".0365"),
    (".945",".95",".0202"),
)

def laguerre(n):
    return arb_poly([arb((-1)**j*math.comb(n,j))/math.factorial(j) for j in range(n+1)])

def positive_quartic_cap(mass,numerator,root_starts):
    denominator=10**8
    threshold=arb(numerator)/denominator
    lag=laguerre(4)
    poly=lag-threshold
    antiderivative=laguerre(3)-lag+threshold
    roots=[]
    for j in root_starts:
        low,high=arb(j)/denominator,arb(j+1)/denominator
        assert poly(low)*poly(high)<0
        roots.append(low.union(high))
    assert len(roots)==4 and all(v>0 for v in roots)
    assert all(x<y for x,y in zip(roots[:-1],roots[1:]))
    assert poly(arb(0))>0
    def primitive(x):
        return (-x).exp()*antiderivative(x)
    value=(primitive(roots[0])-primitive(arb(0))
           +primitive(roots[2])-primitive(roots[1])-primitive(roots[3]))
    return (enclose(mass)*threshold+value).upper()


def check_radial_eighth():
    top_one,top_two=[positive_quartic_cap(*w) for w in WITNESSES]
    assert 0<top_one<2*top_two and 0<top_two<2*top_one
    upper=top_one**2+top_two**2+(top_one-top_two)**2
    assert upper<enclose(R8)
    return upper.lower()


def margin(a,b,mixing_cap,cap2,cap4,cap6):
    lo,hi=map(enclose,(a,b))
    # Verify the desired ratio of the two weights throughout the slab,
    # after cancelling their common geometric-series factor.
    z=lo**2
    Z=hi**2
    assert (z+z**2+z**3)/(1+Z+Z**2+Z**3)>enclose(B**2/A**2)
    upper=(arb(1)/3+arb(2)/3*hi**10+
           sum((hi**(2*j)-hi**10)*enclose(cap)
               for j,cap in enumerate((cap2,cap4,cap6,R8),1)))
    m=enclose(mixing_cap)
    axis=(2/(3*m)).log()
    first=64*axis.gamma_upper(arb(3)/2)**2/(9*arb.pi()**2)
    near_pure=upper+(hi**2-lo**10)*m+(lo-lo**2)*first
    return (simplex(lo)-near_pure).lower()


def main():
    ctx.prec=160
    r8=check_radial_eighth()
    cap4,cap6=RADIAL_CAPS[1:3]
    effective_cap2=(HEAD-B**2*cap4)/A**2
    assert effective_cap2+cap4+cap6+R8< Q(2,3)
    print("verified eighth-degree cap",float(r8),"effective degree-two coefficient",float(effective_cap2),flush=True)
    step=Q(".00005")
    for start,stop,m in BANDS:
        lo,hi,cap=map(Q,(start,stop,m))
        n=(hi-lo)/step
        assert n.denominator==1
        margins=[margin(lo+j*step,lo+(j+1)*step,cap,effective_cap2,cap4,cap6)
                 for j in range(n.numerator)]
        least=min(margins)
        assert least>0,(start,stop,m,least)
        print("rates",start,stop,"mixing cap",m,"strict gap",float(least),flush=True)

if __name__=="__main__":
    main()
