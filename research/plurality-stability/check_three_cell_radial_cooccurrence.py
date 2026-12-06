"""Directed co-occurrence bounds from finite affine competitors."""
from fractions import Fraction as Q
from flint import arb,ctx
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_one_dimensional_band import normal_density

BANDS=(
    (".892",".90",".02517",".0037","2.6e-6"),
    (".90",".92",".01771",".0020","8.0e-7"),
)

def main():
    ctx.prec=160
    root6=arb(6).sqrt()
    a,b=(3-root6).sqrt(),(3+root6).sqrt()
    # Moment-matching TV bound: C4*u^4/sigma^4+C6*u^6/sigma^6.
    C4=root6*(a*normal_density(a)+b*normal_density(b))/6
    C6=8/arb(720).sqrt()
    for left,right,gap,charge,cap in BANDS:
        lo,hi,delta,t,e=map(lambda s:enclose(Q(s)),(left,right,gap,charge,cap))
        u=t/(1-t)
        diagonal=2/(1+lo)
        error=C4*u**2*(2+diagonal**2)+C6*u**3*(2+diagonal**3)
        lower=((1-hi)*delta*t/hi-error)/(1+(1-lo)*t/lo)
        assert lower>2*e
        print("rates",left,right,"orbit-reflected competitor gap",float(lower.lower()),
              "pair cooccurrence min",float((lower/2).lower()),flush=True)

if __name__=="__main__":
    main()
