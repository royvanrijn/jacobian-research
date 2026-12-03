"""Directed coupled sine-remainder bound on the full label simplex."""
from fractions import Fraction
from math import factorial
from flint import arb,arb_poly,ctx

LOWER=Fraction(179,50)
UPPER=Fraction(443,100)
SLOPE=Fraction(5,2)
INTERCEPT=Fraction(39,5)
MAXIMUM=Fraction(207,100)
GAINS=((Fraction(83,1000),Fraction(27,10)),
       (Fraction(81,1000),Fraction(11,4)),
       (Fraction(79,1000),Fraction(14,5)),
       (Fraction(77,1000),Fraction(57,20)),
       (Fraction(73,1000),Fraction(29,10)),
       (Fraction(60,1000),Fraction(3)),
       (Fraction(47,1000),Fraction(31,10)))


def bound(x):
    return arb(x.numerator)/x.denominator


def certify_pointwise():
    pi=arb.pi()
    s=arb(3).sqrt()/2
    low,high,slope,intercept,maximum=map(bound,(LOWER,UPPER,SLOPE,INTERCEPT,MAXIMUM))
    if not slope*low>intercept:
        raise ValueError("The affine projected bound is not positive")
    epsilon=arb(1)/40
    center_coefficient=pi**2*s/2
    error=pi**3*epsilon/6
    around_low=center_coefficient-error
    around_high=center_coefficient+error
    around_projected=center_coefficient/arb(6).sqrt()+error
    if not (around_low>low and around_high<high and around_projected<maximum
            and around_projected<slope*around_low-intercept):
        raise ValueError("The centered Taylor neighborhood does not verify")

    parity=(s,arb(1)/2,-s,-arb(1)/2)
    order=18
    poly=arb_poly([-parity[n%4]*pi**n/factorial(n) for n in range(2,order+1)])
    remainder=(pi**(order+1)*(arb(2)/3)**(order-1)/factorial(order+1)).upper()
    tail=(-remainder).union(remainder)

    def coordinates(t,y):
        return [t-arb(1)/3,(1-t)/2-y-arb(1)/3,(1-t)/2+y-arb(1)/3]

    def values(z):
        # Multiplication encloses squares even when an Arb ball straddles zero.
        weights=[(v*v).nonnegative_part() for v in z]
        losses=[b*(poly(x)+tail) for b,x in zip(weights,z,strict=True)]
        R=sum(weights)
        S=sum(losses)
        H=slope*S-intercept*R
        V=maximum*R
        diff=[losses[0]-losses[1],losses[0]-losses[2],losses[1]-losses[2]]
        norm=sum((x*x).nonnegative_part() for x in diff)/3
        return (S-low*R,high*R-S,(H*H).nonnegative_part()-norm,(V*V).nonnegative_part()-norm),(H,V,diff)

    def pair(values):
        return (values[0]-(values[1]+values[2])/2,values[2]-values[1])

    def slopes(z,H,V,diff):
        rprime=[pi/2-pi*(pi*(x+arb(1)/3)).cos() for x in z]
        R=pair([2*v for v in z])
        S=pair(rprime)
        dg=[
            [rprime[0]+rprime[1]/2,rprime[0]+rprime[2]/2,(rprime[2]-rprime[1])/2],
            [rprime[1],-rprime[2],-rprime[1]-rprime[2]],
        ]
        return [
            (sx-low*rx,high*rx-sx,
             2*H*(slope*sx-intercept*rx)-2*sum(a*b for a,b in zip(diff,g,strict=True))/3,
             2*V*maximum*rx-2*sum(a*b for a,b in zip(diff,g,strict=True))/3)
            for sx,rx,g in zip(S,R,dg,strict=True)
        ]

    boxes=[(Fraction(0),Fraction(1,3),Fraction(0),Fraction(1,2))]
    accepted=0
    visited=0
    centered=0
    while boxes:
        t0,t1,y0,y1=boxes.pop()
        visited+=1
        if 3*t0+2*y0>1:
            continue
        t1=min(t1,(1-2*y0)/3)
        y1=min(y1,(1-3*t0)/2)
        t,y=bound(t0).union(bound(t1)),bound(y0).union(bound(y1))
        z=coordinates(t,y)
        if all(abs(x)<=epsilon for x in z):
            centered+=1
            continue
        values_box,details=values(z)
        if all(x>0 for x in values_box):
            accepted+=1
            continue
        center=coordinates(bound((t0+t1)/2),bound((y0+y1)/2))
        values_at_center,_=values(center)
        ht,hy=bound((t1-t0)/2),bound((y1-y0)/2)
        dt,dy=slopes(z,*details)
        if all(v-ht*abs(dx)-hy*abs(dy)>0 for v,dx,dy in zip(values_at_center,dt,dy,strict=True)):
            accepted+=1
            continue
        if visited>2_000_000 or max(t1-t0,y1-y0)<Fraction(1,2**27):
            raise ValueError(f"Unverified triangle box {(t0,t1,y0,y1)}, {values_box}")
        if t1-t0>y1-y0:
            mid=(t0+t1)/2
            boxes.extend(((t0,mid,y0,y1),(mid,t1,y0,y1)))
        else:
            mid=(y0+y1)/2
            boxes.extend(((t0,t1,y0,mid),(t0,t1,mid,y1)))
    return visited,accepted,centered


def certify_gains():
    s=arb(3).sqrt()/2
    pi=arb.pi()
    for raw,gain in GAINS:
        ell=arb(11)/4+bound(gain)
        b=arb(5)/4+bound(gain)
        gap=b-pi**2/4
        if not gap>0:
            raise ValueError("The square-completion denominator is nonpositive")
        factor=1+pi**2/(4*gap)
        center=(MAXIMUM+INTERCEPT)/SLOPE
        for endpoint in (LOWER,center,UPPER):
            c=bound(endpoint)
            projected=bound(min(MAXIMUM,SLOPE*endpoint-INTERCEPT))
            value=2*s*c-ell-bound(raw)*(c**2/3+factor*projected**2)
            if not value>0:
                raise ValueError(f"Unsupported raw cap {raw}, gain {gain}")
        print(f"F >= {gain} V for raw moment <= {raw}")


if __name__=="__main__":
    ctx.prec=128
    print("Triangle box counts",certify_pointwise())
    certify_gains()
