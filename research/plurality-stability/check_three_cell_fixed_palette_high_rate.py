"""Directed fixed-palette comparison over the full high-rate range."""
from fractions import Fraction as Q
from functools import lru_cache

from flint import arb, ctx


BASE_RATE = Q(223, 250)
CENTRE = Q(1, 3)
WIDTH_COUNT = 2000
ANGULAR_COUNT = 512
CHAIN = Q(173, 250)
PALETTES = (
    (BASE_RATE, Q(1, 8), Q(79, 50), Q(109, 250)),
    (Q(23, 25), Q(1, 10), Q(9, 5), Q(191, 500)),
    (Q(19, 20), Q(3, 40), Q(11, 5), Q(77, 250)),
    (Q(99, 100), Q(3, 100), Q(23, 5), Q(141, 1000)),
    (Q(999, 1000), Q(1, 100), Q(13), Q(9, 200)),
)


def real(x):
    return arb(x.numerator) / x.denominator


def angular_density(c):
    d = 1-c*c
    assert d > 0
    return 1/d + c*(arb.pi()/2+c.asin())/(d*d.sqrt())


def tabulate_widths(base_rate, min_width, width_step):
    """Enclose the curvature averages on each complete width interval."""
    pi = arb.pi()
    rate = real(base_rate)
    weights = [
        real(Q(2*ANGULAR_COUNT-2*j-1, ANGULAR_COUNT**2))
        for j in range(ANGULAR_COUNT)
    ]

    @lru_cache(maxsize=16384)
    def density(distance):
        cosine = (2*pi*real(distance)).cos()
        # The maximum of c and r_0*c gives the monotone upper proxy.
        c = max(cosine.upper(), (rate*cosine).upper())
        return angular_density(c).upper()

    table = []
    for i in range(WIDTH_COUNT):
        lo = min_width + i*width_step
        hi = lo + width_step
        total = arb(0)
        for j,weight in enumerate(weights):
            t0,t1 = Q(j,ANGULAR_COUNT),Q(j+1,ANGULAR_COUNT)
            width0 = min(CENTRE+t*(lo-CENTRE) for t in (t0,t1))
            width1 = max(CENTRE+t*(hi-CENTRE) for t in (t0,t1))
            total += weight*density(min(width0,1-width1))
        table.append(total.upper())
    return table


def slope_ratios(tau, lower_gap):
    """Coefficients of the centered palette divided by the larger gap."""
    if lower_gap:
        return (-(2+tau)/3,(1-tau)/3,(1+2*tau)/3)
    return (-(1+2*tau)/3,(tau-1)/3,(2+tau)/3)


def squared_switch_lower(tau):
    return Q(2,3)*(1+tau*tau*(Q(1,3)+2*tau/(3*(1+tau)**2)))


def bound_palette(box, table, lower_gap, min_width, width_step):
    ta,tb,za,zb = box
    da = slope_ratios(ta, lower_gap)
    db = slope_ratios(tb, lower_gap)
    total = arb(0)
    for i in range(3):
        ratio_a = (CENTRE-min_width)*da[i]/(-da[0])
        ratio_b = (CENTRE-min_width)*db[i]/(-db[0])
        values = [CENTRE+z*c for z in (za,zb) for c in (ratio_a,ratio_b)]
        lo = int((min(values)-min_width)//width_step)
        hi = min(WIDTH_COUNT-1,int((max(values)-min_width)//width_step))
        assert 0 <= lo <= hi < WIDTH_COUNT
        total += real(max(da[i]**2,db[i]**2))*max(table[lo:hi+1])
    return (total/real(squared_switch_lower(ta))).upper()


def check_palette(table, lower_gap, min_width, width_step, cutoff):
    queue = [(Q(0),Q(1),Q(0),Q(1))]
    count = 0
    worst = arb(0)
    while queue:
        box = queue.pop()
        upper = bound_palette(box, table, lower_gap, min_width, width_step)
        if upper < real(cutoff):
            count += 1
            worst = max(worst,upper)
            continue
        a,b,c,d = box
        assert max(b-a,d-c) > Q(1,4096), (lower_gap, box, upper)
        if b-a >= d-c:
            q = (a+b)/2
            queue.extend(((a,q,c,d),(q,b,c,d)))
        else:
            q = (c+d)/2
            queue.extend(((a,b,c,q),(a,b,q,d)))
    print("larger lower gap",lower_gap,"accepted palette boxes",count,"upper",worst,flush=True)


def check_uniform_high_rate():
    base = real(BASE_RATE)
    pi = arb.pi()
    assert angular_density(-base/arb(2).sqrt()) < real(Q(1, 2))
    assert (1+pi)/64 < real(Q(1, 15))
    assert pi*real(Q(1, 2)).exp()/(8*base.sqrt()) < real(Q(7, 10))
    assert Q(7, 5)/160 < Q(1, 7*16)
    assert 1-Q(24, 25)**2 < Q(17, 200)
    theta = Q(1, 2000000)
    tail_ratio = real(theta/(15*Q(39, 1000)**3))
    assert 1/(2*pi)+tail_ratio < real(Q(4, 25))
    least_linear_switch = CENTRE-Q(1, 1000)-Q(2, 3*16)
    assert Q(6, 7)*(CHAIN*least_linear_switch-160**2*theta) > Q(161, 1000)
    print("uniform high-rate palette constants checked", flush=True)


def check_varying_profiles():
    pi = arb.pi()
    assert real(Q(1, 2)).exp() < real(Q(5, 3))
    assert 3/(10*pi) > real(Q(9, 100))
    assert Q(99, 100) < 1-Q(1, 100)**2/2
    assert 2*Q(99, 100)-1/(2*Q(99, 100)) > Q(7, 5)
    assert Q(9, 200)*Q(7, 5)/200 > Q(1, 4000)
    assert 1+6*real(Q(-1, 2)).exp() < 5
    assert 1+3*arb(8).sqrt()*real(Q(-1, 2)).exp() < 7
    assert 20**2*Q(99, 100)**2/16 > 24
    assert 7*real(Q(1, 100))**23*(1+arb(200).log()) < real(Q(1, 20000))
    print("relative varying-profile constants checked", flush=True)


def main():
    ctx.prec = 100
    theta0 = real(BASE_RATE).acos()
    assert theta0 < real(Q(47, 100))
    for angle in (Q(187, 200), Q(281, 200)):
        assert real(angle).sin()**2/real(angle) > real(CHAIN)
    check_uniform_high_rate()
    check_varying_profiles()
    for base_rate,min_width,cutoff,rate_factor in PALETTES:
        r = real(base_rate)
        assert (1-r*r)/r.acos() < real(rate_factor)
        assert CHAIN-rate_factor*cutoff > Q(1, 400)
        width_step = (1-3*min_width)/WIDTH_COUNT
        print("rate >=",base_rate,"minimum width",min_width,flush=True)
        table = tabulate_widths(base_rate, min_width, width_step)
        for lower_gap in (False, True):
            check_palette(table, lower_gap, min_width, width_step, cutoff)


if __name__ == "__main__":
    main()
