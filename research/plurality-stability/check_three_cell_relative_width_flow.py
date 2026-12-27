"""Directed scalar checks for RWF1–RWF5. Run with python-flint and assertions."""
from fractions import Fraction as Q
from flint import arb as R, ctx

ctx.prec = 120
pi = R.pi()
root = pi.sqrt()
hmax = R(".368")
dmax = hmax**2


def angular():
    # Missing threshold area, matching, and the two half-circle prices.
    assert R("3.8") - (R(1)/6).sqrt() > R("3.39")
    assert R(10)/R("2.39") < R(24).sqrt()
    assert (R(2)/3).sqrt() < R(".817")
    assert (R(1)/18).sqrt() < R(".236")
    assert R(".817") + R(".236") < R("1.06")
    assert R("3.8") - 3*R("1.06") > R(".6") > (R(8)/27).sqrt()
    # Cover in units of the norm of the width difference.
    end = Q(1)
    for b in map(Q, (".48", ".46", ".43", ".40", ".36", ".33", ".26",
                     ".20", ".17", ".15", ".13")):
        t = (1-b)/2
        k = max(2/(1-b), (1-b)/(Q(1,2)-b))
        length = 3*(1-t)/(4*t*(1-b)) + (2+k)*t
        assert (3*b*end)**2 >= 2
        end = max(end, Q(".328")/(2*length*Q(".0125")))
    assert end > Q("4.25")
    assert R(1)/3-R(".817")*R(".00625") > R(".328")
    assert R("3.8")*2+R(".817") < R("8.42")
    assert 8*pi**2 < 79
    for v, cost in [(".817", "4.56"), ("8.42", "50.5")]:
        t = 2*pi*R(v)
        assert t*(R(3).sqrt()/2 + t*R(".00625")/4) < R(cost)
    # Upper bound on the trace sum using C_j <= 1/sqrt(3j+1).
    coeff, total = R(1), R(0)
    for j in range(1, 2001):
        coeff *= R(2*j-1)/(2*j)
        total += coeff/(j-R(2)/3)
    assert total + 2/(R(6000).sqrt()*(1-R(2)/6000)) < R("2.56")


def rates(slope, target):
    # h=0 is included by the normalized expressions. All admissible
    # delta/h lie below k, with monotonically increasing s and L/h.
    peak = R(0)
    for i in range(3680):
        h = R(2*i+1, 1)/20000
        d = h*h
        r = (1-d).sqrt()
        k = slope
        if i and R(".00625")*10000/i < slope:
            k = R(".00625")*10000/i
        # Enclose all smaller slopes too, without interval cancellation.
        qmin = (r*(1-79*k*k*d)).lower()
        smax = (1+158*k*k*r*r).upper()
        assert qmin > R(".926") and d*smax < R(".16")
        assert smax < R("1.125")
        eps = 1/(1-(smax-1)**2).sqrt()-1
        m = R(".75") - 1/(1+qmin)
        assert m > R(".23")
        # q/(q-.25) decreases, q^2/((1+q)(q-.25)) <= 2/3.
        u = qmin-R(".25")
        trace = h*smax.sqrt()/u + R(".75")*(qmin/u)**2*R("2.56")
        L_over_h = h/(4*(1+r)) + R(".375")*r*k*(R("1.52")+R("50.5")/3)
        assert L_over_h < R(".25")
        bound = eps/((1+qmin)*m) + L_over_h*(trace.sqrt()+(eps/m).sqrt())**2
        assert bound < target, (i, bound)
        peak = max(peak, bound.upper())
    print("slope", slope, "trace bound <", float(peak)+1e-8)


def cutoff():
    t = R(12)
    z = R("2.4")
    beta = 2/(2-dmax)
    assert 158*R(".12")**2 < R("2.28")
    assert R("2.28").exp() < 10
    assert beta < R("1.073")
    assert R(".75")*(1-(-R(".1")*z*z).exp())-(1-R(".926")) > R(".25")
    # Boundary row and tilted exterior product.
    b = R(".85")
    a = z/2
    tail = a.erfc()/2 + hmax/(2*root*b*t)*(-a*a).exp()
    tilt = 3*beta*z/(4*root*b*t*t)*(R("2.28")-(b*z)**2/4).exp()
    assert tail+tilt < R(".08"), (tail, tilt)
    assert beta*(-z*z/4).exp() < R(".26")
    # Below .85T, erfc(v) <= exp(-v^2), and y-x>=.15T on J.
    q = (1-b)*t
    assert 10*(-q*q/(beta*dmax)).exp()/dmax < R("1e-6")
    assert 6*(-t*t/(2*dmax)).exp() < R("1e-6")*dmax
    # Leakage of the low degrees by Mehler with parameter .5.
    k = b*b/3 - R(".2")*R(2).log()
    assert k > R(".1")
    assert 4*(-k*t*t).exp()/(b*t) < R(".0001")*z*z/(t*t)
    assert 4*R("1e-5")*( (pi/R("1.86")).sqrt()+hmax/R("1.86")) < R(".000061")
    assert 4*(-14/dmax).exp()/dmax**3 < R("1e-7")
    assert R(".000062")/R(".05") < R(".00125")
    assert 3*hmax/(8*root)*R(".00125")*20 < R(".002")
    assert 2*R("1e-5")*hmax**5+(-t*t).exp() < R("1e-6")
    assert R(".08")*R("1.1")/R(".25") < R(".353")
    assert (1-R("1.05")*R(".49")-R(".353"))*R(".23") > R(".015")
    assert R(".05")*3/(8*root) > R(".01")
    assert R(".0001")*hmax < R(".001")
    assert R("1.125")/(1+R(".926"))+R(".25")*R("1.125").sqrt() < 1
    assert 1 - R("1.05")*R(".49") - R(".353") > R(".13")
    assert R(".002")+R(".0001")+R(".00004")+R(".000001") < R(".003")
    assert R(".13")-R(".003")*2/R(".23") > 0
    assert R(".98")**2 + R(".19899")**2 < 1
    assert R(".028")*R(".19899") > R(".00557")
    assert R(".12")*R(".19899")**2/R("2.4") > R(".00197")


if __name__ == "__main__":
    angular()
    rates(R(".028"), R(".99"))
    rates(R(".010"), R(".49"))
    cutoff()
    print("PASS RWF angular cover, trace, boundary and absorption")
