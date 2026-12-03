"""Directed comparison with two polynomial margins for the second radial tilt."""
from fractions import Fraction
from flint import arb, ctx

from check_three_cell_positive_slack_extraction import exact


SHAPES = (
    (Fraction(11, 100), Fraction(0)),
    (Fraction(33, 50), Fraction(2, 3)),
    (Fraction(4, 5), Fraction(7, 10)),
    (Fraction(1), Fraction(3, 4)),
)


def shape(factor, beta):
    ctx.prec = 100
    pi = arb.pi()
    p = arb(-231)/80
    powers = (arb(4)/5, arb(1)/2)
    c, b = exact(factor), exact(beta)

    # Work in the ordered chamber t = min S_i with the last two coordinates ordered.
    # G is pi^2*T-c*(U/6+(1-beta)*D-beta*U^2).
    def value_and_derivatives(t, y):
        u = t-arb(1)/3
        U = 3*u*u/2+2*y*y
        D = 3*u**3/4-3*u*y*y
        q = U/6+(1-b)*D-b*U*U
        qt = u/2+(1-b)*(9*u*u/4-3*y*y)-6*b*U*u
        qy = 2*y/3-6*(1-b)*u*y-8*b*U*y
        qtt = arb(1)/2+9*(1-b)*u/2-b*(6*U+18*u*u)
        qty = -6*(1-b)*y-24*b*u*y
        qyy = arb(2)/3-6*(1-b)*u-b*(8*U+32*y*y)
        H = p*U-c*q
        dt, dy = 3*p*u-c*qt, 4*p*y-c*qy
        dtt, dty, dyy = 3*p-c*qtt, -c*qty, 4*p-c*qyy
        for k,w in enumerate(powers,1):
            a = pi*k*t
            e = 2*pi*k*y
            sign = (-1)**k
            H += w/(2*k*k)*((2*a).cos()+2*sign*a.cos()*e.cos()+arb(3)/2)
            dt -= w*pi/k*((2*a).sin()+sign*a.sin()*e.cos())
            dy -= 2*w*pi/k*sign*a.cos()*e.sin()
            dtt -= w*pi*pi*(2*(2*a).cos()+sign*a.cos()*e.cos())
            dty += 2*w*pi*pi*sign*a.sin()*e.sin()
            dyy -= 4*w*pi*pi*sign*a.cos()*e.cos()
        return H, dt, dy, dtt, dty, dyy

    eps = Fraction(1,512)
    while True:
        t = exact(Fraction(1,3)-eps).union(exact(Fraction(1,3)))
        y = arb(0).union(exact(3*eps/2))
        _,_,_,a,d,e = value_and_derivatives(t,y)
        around_center = a>0 and e>0 and a*e-d*d>0
        t = arb(0).union(exact(eps))
        y = t
        edge_slope = value_and_derivatives(t,y)[1]
        edge_curvature = value_and_derivatives(arb(0),y)[5]
        if around_center and edge_slope>0 and edge_curvature>0:
            break
        eps /= 2
        if eps < Fraction(1,2**20):
            raise ValueError(f"No analytic boundary neighborhood at factor {factor} beta {beta}")

    boxes = [(Fraction(0), Fraction(1,3), Fraction(0), Fraction(1,2))]
    checked = 0
    while boxes:
        t0,t1,y0,y1 = boxes.pop()
        checked += 1
        if 3*t0+2*y0>1 or t0>=Fraction(1,3)-eps or (t1<=eps and y1<=eps):
            continue
        y1 = min(y1,(1-3*t0)/2)
        t,y = exact((t0+t1)/2),exact((y0+y1)/2)
        ht,hy = exact((t1-t0)/2),exact((y1-y0)/2)
        value,dt,dy,*_ = value_and_derivatives(t,y)
        _,_,_,a,d,e = value_and_derivatives(exact(t0).union(exact(t1)),exact(y0).union(exact(y1)))
        if value-abs(dt)*ht-abs(dy)*hy-(abs(a)*ht**2+2*abs(d)*ht*hy+abs(e)*hy**2)/2 > 0:
            continue
        if checked>600000 or max(t1-t0,y1-y0)<Fraction(1,2**30):
            raise ValueError(f"Uncovered positive slack region {(t0,t1,y0,y1)}")
        if t1-t0>y1-y0:
            t_mid=(t0+t1)/2
            boxes.extend(((t0,t_mid,y0,y1),(t_mid,t1,y0,y1)))
        else:
            y_mid=(y0+y1)/2
            boxes.extend(((t0,t1,y0,y_mid),(t0,t1,y_mid,y1)))
    return checked, str(eps)


def main():
    for factor, beta in SHAPES:
        tested, radius = shape(factor, beta)
        print(f"factor {factor}, beta {beta}, {tested} boxes, analytic radius {radius}")
    a = 3*exact(Fraction(13, 100))/(4*arb(6).sqrt())
    b = arb(1)/24
    c = arb(9)/32
    if not exact(Fraction(11, 100))*(b-c*a/(arb(1)/8-a+c)) > arb(1)/1000:
        raise ValueError("The indicated mean cap did not give the uniform variance floor")
    print("Uniform second-tilt bound above 1/1000 at mean cap 13/100.")


if __name__ == "__main__":
    main()
