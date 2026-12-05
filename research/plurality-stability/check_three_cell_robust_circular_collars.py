"""Directed kernel derivative and gain constants for a circular collar."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_radial_angular_prices import enclose

def enclosure(l,h,j,N):
    lo=enclose(l+(h-l)*j/N)
    hi=enclose(l+(h-l)*(j+1)/N)
    return lo.lower().union(hi.upper())

def j0(a):return (-a).exp()*a.bessel_i(0)
def delta(a):return (-a).exp()*(a.bessel_i(0)-a.bessel_i(1))
def min_margin():
    margin=arb(1)
    for i in range(35):
        r=enclosure(Q(9,10),Q(97,100),i,35)
        d=1-r*r
        for j in range(105):
            t=enclosure(Q(1,4),Q(2),j,105)
            a=2*r*t/d
            lo,hi=a.lower(),a.upper()
            B=(hi.bessel_i(0)/hi.bessel_i(1)).lower().union((lo.bessel_i(0)/lo.bessel_i(1)).upper())
            v=(r*B-1).abs_upper()
            exponent=-(r.log()+t/d*v*v).upper()
            assert exponent>0
            j1=j0(hi).lower()-delta(lo).upper()
            assert j1>0
            b1=j1*(2*r*t/(1+r)).exp()/d
            m=2*b1*(1-(-exponent).exp())
            margin=min(margin,m.lower())
    return margin
def bounds():
    dx=dy=cap=arb(0)
    for i in range(20):
        r=enclosure(Q(9,10),Q(97,100),i,20)
        d=1-r*r
        for j in range(42):
            X=enclosure(Q(17,25),Q(21,10),j,42)
            for k in range(42):
                R=enclosure(Q(707,1000),Q(2),k,42)
                a=r*X*R/d
                lo=a.lower()
                Z0=j0(lo).upper()
                D=delta(lo).upper()
                E=(r/(2*(1+r))*(X*X+R*R)-r*(X-R)**2/(2*d)).exp()/d
                Gradx=r/d*((R-r*X).abs_upper()*Z0+R*D)
                Grady=r/d*((X-r*R).abs_upper()*Z0+X*D)
                cap=max(cap,(E*Z0).upper())
                dx=max(dx,(E*(Gradx+Z0/X)).upper())
                dy=max(dy,(E*Grady/(R*(-R*R/2).exp())).upper())
    return dx,dy,cap
def main():
    ctx.prec=120
    for endpoint in (Q(17,25),Q(21,10)):
        radius=enclose(endpoint)
        assert radius*(-radius**2/2).exp()>enclose(Q(231,1000))
    left=enclose(Q(17,25))
    assert (1-left**2)*(-left**2/2).exp()<enclose(Q(447,1000))
    assert 2*enclose(Q(-3,2)).exp()<enclose(Q(447,1000))
    assert Q(231,1000)*Q(433,100)>1
    assert Q(447,1000)*Q(433,100)**3<37
    L=min_margin()
    print("margin",float(L),flush=True)
    assert L>enclose(Q(1,10))
    X,Y,B=bounds()
    assert X<27 and Y<94 and B<20
    print("Circle kernel upper bounds",float(X),float(Y),float(B))
    assert enclose(Q(1250,14000)+Q(1160000,14000**2))<enclose(Q(1,10))
    print("Weighted width mismatch threshold 1/14000")
if __name__=="__main__":
    main()
