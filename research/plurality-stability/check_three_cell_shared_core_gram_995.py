"""Verify a full active-core box using a shared ST31 first-mode Gram."""

from dataclasses import dataclass
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_box_shape_two_mode_995 import minimum, maximum
from check_three_cell_radial_angular_prices import enclose as A
from check_three_cell_scaled_hermite_chord import simplex_terms
from check_three_cell_signed_two_mode_no_go_995 import INPUT as FIXTURE

INPUT = Path(__file__).with_name("three_cell_shared_core_gram_995.json")
ANNULI = (69, 72, 75, 76, 77, 78, 79, 80, 82, 84, 86)
LEFT, CENTRE, RIGHT = map(Q, (".994988", ".995", ".9950016"))
SCALE = 10**6
LABELS = ((1, 0), (0, 1), (-1, -1))



@dataclass(frozen=True)
class Parameters:
    leading: Q
    spectator: Q
    minimum_tail: int
    maximum_tail: int
    tail_cosine: Q
    tail_tilt: Q
    angular_reserve: Q
    deficit_reserve: Q

    @property
    def width_radii(self):
        outer = self.spectator + self.leading/2
        return self.leading, outer, outer


CASES = (
    Parameters(Q(".0005"), Q(".004"), 158, 162, Q(".746"), Q(".676"), Q("1.3e-6"), Q("3.6e-7")),
    Parameters(Q(".001"), Q(".01"), 163, 165, Q(".75"), Q(".68"), Q("8.1e-7"), Q("5.1e-7")),
)


def first_mode_coefficient(concentration, widths, other):
    """Lower the normalized BS3 coefficient on both width boxes."""
    c = A(widths[1]).cos_pi().union(A(widths[0]).cos_pi())
    d = A(other[1]).cos_pi().union(A(other[0]).cos_pi())
    assert c > 0 and d > 0

    def alpha(cosine):
        return minimum(2*(1+cosine), (1-cosine**2)/cosine)

    s = maximum((1-c)/(2*(1+c)), c/(1+c))
    t = maximum((1-d)/(2*(1+d)), d/(1+d))
    assert s+t-s*t > 0
    cap = minimum(maximum(maximum(alpha(c)*d, alpha(d)*c), (1-c*d)/(s+t-s*t)),
                  maximum(d/c*(1-c*c), c/d*(1-d*d))).upper()
    assert 0 < cap <= 4
    z0 = (-cap/4).lower()
    vertex = A(widths[1]+other[1]).cos_pi().lower()
    if vertex <= z0:
        return (concentration*(concentration*(z0-1)).exp()).lower()
    start = max(arb(-1), (2*z0-vertex).lower())
    return (((concentration*(vertex-1)).exp()-(concentration*(start-1)).exp())
            /(vertex-start)).lower()


def setup(widths, survival, params):
    rows = []
    for index in ANNULI:
        x = widths[index]
        p = (x, (1-x)/2, (1-x)/2)
        box = tuple((w-e, w+e) for w,e in zip(p, params.width_radii, strict=True))
        assert all(0 < low < high < Q(1,2) for low,high in box)
        y, z = survival[index:index+2]
        rows.append((y-z, -A(y).log(), -A(z).log(), p, box))
    return rows


def verify_kernel(rows, entries):
    size = len(rows)
    r = A(CENTRE)
    d = 1-r*r
    packed = {(i,j): tuple(map(Q, values)) for i,j,values in entries}
    assert len(entries) == len(packed) == size*(size+1)//2
    W = [[None]*size for _ in rows]
    for i, (mass,t0,t1,_,boxes) in enumerate(rows):
        for j, (other,s0,s1,_,other_boxes) in enumerate(rows[:i+1]):
            xl,xh,yl,yh = t0.sqrt(),t1.sqrt(),s0.sqrt(),s1.sqrt()
            concentration = (2*r*xh*yh/d).upper()
            distance = max(abs(xh-yl).upper(), abs(yh-xl).upper())
            factor = A(mass*other)*SCALE/d*(r/(1+r)*(t0+s0)-r/d*distance**2).exp()
            factor *= 2*r*xl*yl/(d*concentration)
            values = packed[i,j]
            assert len(values) == 3
            for value, box, other_box in zip(values, boxes, other_boxes, strict=True):
                coefficient = factor*first_mode_coefficient(concentration,box,other_box)
                assert 0 < A(value) < coefficient, (i, j, box, other_box, value, coefficient)
            W[i][j] = W[j][i] = values
    return W


def verify_dual(rows, W, dual, params):
    size = len(rows)
    q = [tuple(map(Q, column)) for column in dual]
    assert len(q) == size and all(len(column)==3 and min(column)>=0 for column in q)
    S = [[tuple(W[i][j][k]-(q[i][k] if i==j else 0) for k in range(3))
          for j in range(size)] for i in range(size)]
    matrix = [[-sum(S[i//2][j//2][k]*labels[i%2]*labels[j%2]
                    for k, labels in enumerate(LABELS))
               for j in range(2*size)] for i in range(2*size)]
    for i, row in enumerate(matrix):
        pivot = row[i]
        assert pivot>0, (i, pivot)
        for k in range(i+1, 2*size):
            scale = matrix[k][i]/pivot
            for l in range(i+1, 2*size):
                matrix[k][l] -= scale*row[l]

    caps = [tuple(A(z).sin_pi()/arb.pi() for z in p) for _,_,_,p,_ in rows]
    centre = arb(0)
    linear = arb(0)
    quadratic = Q(0)
    for i in range(size):
        for k, radius in enumerate(params.width_radii):
            gradient = sum(A(S[i][j][k])*caps[j][k] for j in range(size))
            centre += caps[i][k]*gradient
            linear += 2*A(radius)*abs(gradient)
            quadratic += radius**2*sum(abs(S[i][j][k]) for j in range(size))
    reserve = (centre-linear-A(quadratic))/SCALE
    assert reserve>A(params.angular_reserve)
    print("Shared 22-by-22 Gram and full active-core angular reserve",reserve.lower())
    return params.angular_reserve


def verify_join(widths, survival, rows, reserve, params):
    r0 = A(CENTRE)
    l,u = map(A, (LEFT, RIGHT))
    d,dl,du = 1-r0*r0,1-l*l,1-u*u
    radial_mass = sum(row[0] for row in rows)
    first, last = rows[0][1], rows[-1][2]
    L, L2 = (-A(survival[j]).log() for j in (105,147))
    pi = arb.pi()
    grids = (arb(0), L, L2, None)
    width_floors = tuple(map(Q, (".335", ".3225", ".322")))
    ranges = ((0,105), (105,147), (147,158))
    assert all((1-max(widths[i:j]))/2>=a for (i,j),a in zip(ranges,width_floors,strict=True))
    floors = tuple(map(A, width_floors))
    amps = tuple(map(A, (params.width_radii[1], Q(".212"), Q(".278"))))

    def integral(row, a):
        x,y = grids[row:row+2]
        return ((-a*x).exp()-((-a*y).exp() if y is not None else arb(0)))/a

    assert (pi*(2*floors[0]-2*amps[0])).cos()<0
    spectator = 2*amps[0]**2*dl**2/du*(-first/dl).exp()
    for i,j,tilt in ((1,0,".049"), (1,1,".765"), (2,0,".18"), (2,1,".775"), (2,2,".957")):
        alpha=A(Q(tilt))
        c=(pi*(floors[i]+floors[j]-amps[i]-amps[j])).cos()
        p,q=(1-alpha)/dl,(1-u*u*c*c/alpha)/dl
        assert p>0 and q>0 and c>0
        spectator+=(1 if i==j else 2)*(amps[i]+amps[j])**2*integral(i,p)*integral(j,q)/(2*du)

    M=Q(".000586")
    assert min(widths[105:147])>=Q(".330")
    assert 2*(max(widths)+params.maximum_tail*M+params.leading)<1
    alpha,c=map(A, (params.tail_tilt, params.tail_cosine))
    assert (pi*A(Q(".330")-params.maximum_tail*M)).cos()<c
    p,q=(1-alpha)/dl,(1-u*u*c*c/alpha)/dl
    assert p>0 and q>0
    tail=A((params.maximum_tail*M)**2)*(-p*L).exp()/(du*p*q)
    core=A(params.leading**2*radial_mass)*(2+2*u*(pi*last/du).sqrt())
    span=max(CENTRE-LEFT, RIGHT-CENTRE)
    assert 2*(2/pi).sqrt()/du.sqrt()+4*u/(arb(1).exp()*du)<170
    drift=340*A(span*params.leading*radial_mass)
    credit=params.minimum_tail*A(Q("4.7993e-7"))
    gain=A(Q("7.606e-5")+Q(500,8)*span**2)-credit+spectator+tail+core+drift

    J=A(reserve)
    left=l/r0*(d/dl)**2*(-2*last*(1/(1+l)-1/(1+r0))).exp()*J
    C=8*r0*last**3/(9*d*d)
    exponent=16+C*arb(-16).exp()/J
    right=(-d/r0*(u/du-r0/d)*exponent).exp()*J
    difference=min(left.lower(), right.lower())-gain
    assert difference>A(params.deficit_reserve)
    print("Aligned excess upper",gain.upper(),"joined family deficit lower",difference.lower())
    perimeter = Q(11,5)
    assert u/(2*pi*du).sqrt()<4 and simplex_terms(u)[1]<A(perimeter**2)
    transfer_debit = 4*4*perimeter*Q("5e-5")**2+2*Q("1e-8")
    assert difference-A(transfer_debit)>A(Q("2.5e-7"))


def main():
    ctx.prec = 130
    fixture=json.loads(FIXTURE.read_text())
    widths=tuple(map(Q,fixture["single_label_mass"]))
    survival=tuple(map(Q,fixture["survival"]))
    assert len(widths)==158 and survival[105]==Q(3,4)
    assert sum((a-b)*z for a,b,z in zip(survival[:-1],survival[1:],widths,strict=True))==Q(1,3)
    assert all(a>b for a,b in zip(survival,survival[1:]))
    data=json.loads(INPUT.read_text())
    assert tuple(data["annuli"])==ANNULI
    for params, record in zip(CASES,data["cases"],strict=True):
        print("Core amplitudes",params.leading,params.spectator)
        rows=setup(widths,survival,params)
        W=verify_kernel(rows,record["kernel"])
        reserve=verify_dual(rows,W,record["dual"],params)
        verify_join(widths,survival,rows,reserve,params)


if __name__=="__main__":
    main()
