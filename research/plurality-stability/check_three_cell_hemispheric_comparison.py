"""Directed angular comparison for spread pi/3 plus 46 microradians."""

from inspect import getsource
from unittest.mock import patch

from flint import arb, ctx

import check_three_cell_high_polar_comparison as high_polar
import check_three_cell_wide_polar_comparison as wide
from check_three_cell_polar_interface_comparison import continuous_lower_factor

ctx.prec = 128
RATE_LO, RATE_HI = arb(9) / 10, arb(91) / 100
TAIL = 70
REFERENCE_ANGLE = 2 * arb.pi() / 3
SPREAD = arb.pi() / 3 + arb(46) / 10**6
CHART = wide.Chart(12, SPREAD, arb(".9988"), arb(".0012"))


def edges(_):
    parts=[(12,8000,7),(8000,18000,28),(18000,35000,81),(35000,70000,123)]
    pts=[parts[0][0]]
    for lo,hi,step in parts:
        pts.extend(range(lo+step,hi,step))
        pts.append(hi)
    return [arb(edge)/1000 for edge in pts]

INFLECTION = arb.pi() / (6 * SPREAD)
NODES = [arb(0), INFLECTION / 2, INFLECTION,
         (1 + INFLECTION) / 2, arb(1)]
COSINES = [(REFERENCE_ANGLE - SPREAD * t).cos() for t in NODES]
CHORDS = []
for j, (lo, hi) in enumerate(zip(NODES[:-1], NODES[1:])):
    start, end = COSINES[j:j + 2]
    # The cosine is convex up to the inflection. On the concave
    # part use the uniform second derivative interpolation error.
    error = arb(0) if j < 2 else SPREAD**2 * (hi - lo)**2 / 8
    CHORDS.append((lo, hi, start + error, end + error, (end - start) / (hi - lo)))

def bounds(chart, x, X, y, Y):
    k, K=RATE_LO*x*y, RATE_HI*X*Y
    lower=continuous_lower_factor(k*chart.spread**2/2)
    upper=arb(0)
    for left,right,c0,c1,slope in CHORDS:
        length=right-left
        v=k*slope
        z=v*length
        bracket=((1-left)*v*z.expm1()-(z-1)*z.expm1()-z)/(v*v)
        extra=(K-k)*max(arb(0), c1.upper())
        upper+=(k*(c0-1)+extra).exp()*bracket
    assert lower > upper,(x,X,y,Y,lower,upper)
    return lower, upper

def check_tail_bounds():
    a,b=RATE_LO,RATE_HI
    x=arb(TAIL)
    assert a*x+1<=x
    u=arb(71)/100
    assert (SPREAD**2*a/2).sqrt()<u
    # A >= (3/8) exp(k (1-W^2/8)); B <= (1/2) exp(k * cross_max).
    cross_max = (b / a) * (REFERENCE_ANGLE - SPREAD).cos()
    assert INFLECTION > 0 and INFLECTION < 1 and SPREAD < REFERENCE_ANGLE
    assert cross_max < 1 - SPREAD**2 / 12
    gap = 1 - SPREAD**2 / 8 - cross_max - arb(3) / 10
    k=a*x*(a*x-1)
    assert gap>0 and (arb(4)/3)*(-gap*k).exp()<1
    assert (-arb(3)/10*k).exp()<arb(1)/100
    assert a*(2*arb.pi()).sqrt()*(1/arb(2).sqrt()).erf()>arb(3)/2
    assert (arb(3)/2)*x*(arb(99)/100)*(arb(9)/32)/(1+u*x)>arb(1)/2
    c=arb('.0099')
    assert (1-a*a)**2/(2*(1+a*a))>c
    assert (1+a*a)/2>arb('.9')
    assert (arb.pi()/arb('.9')).sqrt()<2 and 1/arb('.9')<2
    tail_int=(1+1/x)**2*(x/(2*c)+1/(4*c*c*x))*(-c*x*x).exp()
    assert 2*(arb(3)/4)**2*25000*4*tail_int<arb(1)/10**12
    assert (1+a*a)/2-b*b>arb('.076')
    assert 2/(1-b*b)<12 and b*CHART.center<arb('.05')
    assert 2*b*CHART.center/x<arb('.01')
    for const,power in [('.38','.076'),('12','.9'),('48','.89')]:
        k=arb(power)
        assert arb(const)*(-k*x*x).exp()/(2*k)<arb(1)/10**60

def main():
    check_tail_bounds()
    with patch.multiple(wide, RATE_LO=RATE_LO,RATE_HI=RATE_HI,BASE_SQUARED=RATE_LO**2,
                        exterior_edges=edges,angular_bounds=bounds):
        scope=vars(wide).copy()
        original=getsource(wide.build_blocks)
        stronger_guard = 'min(x, arb(1)) / 2500'
        assert original.count(stronger_guard) == 1
        checked = original.replace(stronger_guard, 'min(x, arb(1)) / 5000')
        exec(compile(checked,'<wide spread blocks>','exec'),scope)
        blocks=scope['build_blocks'](CHART)
        worst = 0.
        with patch.object(high_polar, "BASE_SQUARED", RATE_LO**2):
            for i in range(9000, 9100):
                lo, hi = arb(i)/10000, arb(i+1)/10000
                bound, probe = high_polar.compare(CHART, blocks, lo, hi)
                worst = max(worst, bound)
                if i % 10 == 0 or i == 9099:
                    print("Slab", i, "finite bound", bound, "mixed probe square", probe, flush=True)
        assert CHART.finite_level + arb(2)/10**6 + (arb(3)/4)*CHART.probe_square < 1
        print("All 100 slabs on [9/10,91/100] passed, maximum finite bound", worst, flush=True)

if __name__=="__main__":
    main()
