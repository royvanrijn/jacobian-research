"""Bound the adverse DV6 projection by an exact three-dimensional polytope."""
from itertools import combinations
from math import isqrt
from fractions import Fraction

from flint import arb, ctx

GRID = 2**24
DIRECTIONS = {(0,30),(180,30)} | {
    (theta,phi) for theta in range(18,180,18) for phi in (30,45,60,75,90)
}


def ceil_ball(value):
    mantissa, exponent = map(int,value.upper().man_exp())
    if exponent >= 0:
        return mantissa << exponent
    return -((-mantissa) >> (-exponent))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def cross(a,b):
    a0,a1,a2 = a
    b0,b1,b2 = b
    return (a1*b2-a2*b1,a2*b0-a0*b2,a0*b1-a1*b0)


def net_halfspaces(projection, bounds):
    """Return exact outer halfspaces for P^T theta with ||theta||=1."""
    ctx.prec = 100
    den = projection["den"]
    assert type(den) is int and den > 0
    assert set(bounds)==DIRECTIONS
    assert all(type(v) is int for k in ("trivial","standard") for v in projection[k])
    assert 25*max(sum(v*v for v in projection[k])
                  for k in ("trivial","standard"))<36*den**2
    rows = []
    for (theta,phi),bound in sorted(bounds.items()):
        zen,azi = arb(theta)*arb.pi()/180,arb(phi)*arb.pi()/180
        normal = (zen.cos(),zen.sin()*azi.cos(),zen.sin()*azi.sin())
        # Floats propose normals. Arb verifies the error in each coordinate.
        d = tuple(round(float(x.mid())*GRID) for x in normal)
        assert all(abs(GRID*x-v)<1 for x,v in zip(normal,d,strict=True))
        # ||P|| < 6/5, so the incurred norm loss is less than 3/GRID.
        rows.append((d,ceil_ball(bound*GRID)+3))
    # |x_j|<6/5 bounds the rational relaxation. Exploit the S3 wedge
    # pi/6 <= phi <= pi/2 by rounding 1/sqrt(3) down in x_2 >= x_1/sqrt(3).
    for j in range(3):
        for sign in (-1,1):
            rows.append((tuple(5*sign*(k==j) for k in range(3)),6))
    rows.append(((0,-1,0),0))
    rows.append(((0,isqrt(GRID*GRID//3),-GRID),0))
    return rows


def vertex_norm2(rows, weights=(1,1,1)):
    """Maximize a nonnegative diagonal quadratic form over the outer polytope."""
    weights=tuple(Fraction(w) for w in weights)
    assert len(weights)==3 and min(weights)>=0
    squared = Fraction(0)
    count = 0
    for (u,p),(v,q),(w,r) in combinations(rows,3):
        vxw=cross(v,w)
        det=dot(u,vxw)
        if det == 0:
            continue
        wxu,uxv=cross(w,u),cross(u,v)
        x=tuple(p*a+q*b+r*c for a,b,c in zip(vxw,wxu,uxv,strict=True))
        if det<0:
            det=-det
            x=tuple(-a for a in x)
        if any(dot(n,x)>s*det for n,s in rows):
            continue
        count+=1
        num=sum(w*a*a for w,a in zip(weights,x,strict=True))
        if num*squared.denominator>det**2*squared.numerator:
            squared=num/det**2
    assert count>0
    return squared,count


def projected_norm2(projection,bounds,weights=(1,1,1)):
    return vertex_norm2(net_halfspaces(projection,bounds),weights)
