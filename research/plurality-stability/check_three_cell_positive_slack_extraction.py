"""Directed extraction of a fraction of the undamped positive cosine slack."""

from argparse import ArgumentParser
from fractions import Fraction
from math import comb, factorial
from concurrent.futures import ProcessPoolExecutor
from flint import arb,arb_poly,ctx
import json
from pathlib import Path

COEFFICIENTS = tuple(map(Fraction, (
    "1", "1.20", "1.70", "2.62", "4.27", "7.19", "12.4",
    "21.8", "39", "70", "128", "235", "430",
)))
FRACTION = Fraction(141, 200)
RECEIPT = Path(__file__).with_name("three_cell_positive_slack_extraction_verification.json")


def exact(x):
    x=Fraction(x)
    return arb(x.numerator)/x.denominator

def certify(degree):
    ctx.prec=96
    pi=arb.pi()
    if degree==1:
        return degree,None,0
    if degree==0:
        terms=[(1,arb(2)),(2,-arb(1)/2)]
        poly=arb_poly([arb(1)/2,arb(2),-arb(1)])
    else:
        coeff=COEFFICIENTS[degree-1]
        terms=[(k,exact(sum(Fraction(2)**(1-n)*comb(degree,n)*comb(n,(n-k)//2)
                             for n in range(k,degree+1,2))
                        -(coeff if k==1 else 0)))
               for k in range(1,degree+1)]
        powers=[exact(comb(degree,j)) for j in range(degree+1)]
        powers[1]-=exact(coeff)
        powers[0]-=exact(sum(Fraction(comb(degree,j)*comb(j,j//2),2**j) for j in range(0,degree+1,2)))
        poly=arb_poly(powers)
    m2=arb(-1)/2
    # pi² times the sharp Taylor coefficient, after dropping the constant mode.
    P=sum(w*(9*(1 if k%3==0 else m2)-3-6*(-1)**k)/(k*k) for k,w in terms)
    upper_tt=(3*abs(P)+3*pi**2*sum(abs(w) for k,w in terms)).upper()
    upper_ty=(2*pi**2*sum(abs(w) for k,w in terms)).upper()
    upper_yy=(4*abs(P)+4*pi**2*sum(abs(w) for k,w in terms)).upper()

    eps=Fraction(1,512)
    while True:
        t=arb(0).union(exact(eps))
        y=t
        center=exact(Fraction(1,3))
        X=(center-exact(2*eps)).union(center+exact(2*eps))
        center_margin=P-pi*pi*poly((2*pi*X).cos())
        edge_slope=3*P*(t-center)
        edge_curvature=4*P
        for k,w in terms:
            c=(-1)**k
            edge_slope-=w*pi/k*((2*pi*k*t).sin()+c*(pi*k*t).sin()*(2*pi*k*y).cos())
            edge_curvature-=4*pi*pi*c*w*(2*pi*k*y).cos()
        if center_margin>0 and edge_slope>0 and edge_curvature>0:
            break
        eps/=2
        if eps<Fraction(1,65536):
            raise ValueError(f"{degree}: failed vertex test {eps} {center_margin} {edge_slope} {edge_curvature}")

    def check(t0,t1,y0,y1):
        if 3*t0+2*y0>1:
            return True
        y1=min(y1,(1-3*t0)/2)
        if t0>=Fraction(1,3)-eps:
            return True
        if t1<=eps and y1<=eps:
            return True
        t=exact((t0+t1)/2)
        y=exact((y0+y1)/2)
        ht=exact((t1-t0)/2)
        hy=exact((y1-y0)/2)
        u=t-arb(1)/3
        H=P*(3*u*u/2+2*y*y)
        d_t=3*P*u
        d_y=4*P*y
        for k,w in terms:
            phi=pi*k*t
            psi=2*pi*k*y
            c=(-1)**k
            H+=w/(2*k*k)*((2*phi).cos()+2*c*phi.cos()*psi.cos()-3*(1 if k%3==0 else m2))
            d_t-=w*pi/k*((2*phi).sin()+c*phi.sin()*psi.cos())
            d_y-=2*w*pi/k*c*phi.cos()*psi.sin()
        return H-abs(d_t)*ht-abs(d_y)*hy-(upper_tt*ht*ht+2*upper_ty*ht*hy+upper_yy*hy*hy)/2>0

    initial=(Fraction(0),Fraction(1,3),Fraction(0),Fraction(1,2))
    waiting=[initial]
    tested=0
    while waiting:
        t0,t1,y0,y1=waiting.pop()
        tested+=1
        if check(t0,t1,y0,y1):
            continue
        if tested>600000 or max(t1-t0,y1-y0)<Fraction(1,2**30):
            raise ValueError(f"{degree}: exhausted cover at {(t0,t1,y0,y1)}")
        if t1-t0>y1-y0:
            t=(t0+t1)/2
            waiting.extend(((t0,t,y0,y1),(t,t1,y0,y1)))
        else:
            y=(y0+y1)/2
            waiting.extend(((t0,t1,y0,y),(t0,t1,y,y1)))
    return degree,str(eps),tested

def theta():
    ctx.prec = 96
    theta=FRACTION
    n=2200
    for i in range(n):
        low=exact(Fraction(i,200))
        high=exact(Fraction(i+1,200))
        val=(-high).exp()*sum(exact(c)*low**j/factorial(j+1) for j,c in enumerate(COEFFICIENTS))
        if not val>exact(theta):
            raise ValueError(f"angular power weight {i}, {val}")
    # Convex-kernel layer cake with mass at most 2H1 and the degree-13 comparison.
    # For a>=11, e^(a*x) >= (1+x)^11 when x>=0.
    retained=Fraction(COEFFICIENTS[-1],13*12)-2
    if not 11*retained>theta:
        raise ValueError('The positive-curvature tail does not prove the claimed fraction')
    return str(theta),n,str(retained)

def replay(workers):
    factor, panels, tail = theta()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tests = list(pool.map(certify, range(len(COEFFICIENTS)+1)))
    return dict(factor=factor, radial_panels=panels, tail_coefficient=tail,
                coefficients=list(map(str, COEFFICIENTS)),
                shapes=[dict(degree=j, vertex_radius=eps, boxes=count)
                        for j, eps, count in tests])


def main():
    parser = ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--verify", action="store_true")
    action.add_argument("--write-receipt", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    result = replay(args.workers)
    if args.write_receipt:
        RECEIPT.write_text(json.dumps(result, indent=2)+"\n")
    elif result!=json.loads(RECEIPT.read_text()):
        raise ValueError("The positive slack extraction differs from the retained receipt")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
