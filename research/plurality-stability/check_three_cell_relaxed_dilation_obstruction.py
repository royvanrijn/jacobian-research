from functools import lru_cache
from math import comb, factorial
from fractions import Fraction
from flint import arb, arb_poly, ctx

ctx.prec = 100
pi = arb.pi()
phi0 = 1/(2*pi).sqrt()
eps = arb(1)/10**5
lo, hi = arb(9)/10, arb(91)/100
hmin, hmax = (1-hi**2).sqrt(), (1-lo**2).sqrt()

def exact_weight(n):
    q = Fraction()
    for ell in range(1 if n % 2 else 2, n+1, 2):
        if ell % 3 == 0:
            continue
        k = (n-ell)//2
        a = Fraction(ell, 2)
        poch = Fraction(1)
        for j in range(k):
            poch *= a+j
        if n % 2:
            l = (ell+1)//2
            gamma2 = Fraction(factorial(2*l), 4**l*factorial(l))**2
        else:
            gamma2 = Fraction(factorial(ell//2)**2)
        q += Fraction(1,ell**2*factorial(k+ell)*factorial(k))*gamma2*poch**2
    return arb(9)*arb(q.numerator)/(2*pi**(1 if n%2 else 2)*q.denominator)

weights = {n: exact_weight(n) for n in range(1,16)}
min_base_ab = float("inf")
min_ab = float("inf")
max_quartic = -float("inf")
min_quartic = float("inf")
max_dev = 0.0
max_a2 = 0.0
eps = arb(3)/10**7
budget = arb(1)/10**5

def as_arb(value):
    ratio = Fraction(value)
    return arb(ratio.numerator)/ratio.denominator


def coefficient_polynomials(n):
    base = {
        2: ((4,-1),), 4: ((4,1),(2,2)), 6: ((0,-1),(2,-2)), 8: ((0,1),),
    }
    small = {1: ((2,-1),), 2: ((2,1),(1,2)), 3: ((0,-1),(1,-2)), 4: ((0,1),)}
    fixed = (*base.get(n, ()), *((power, Fraction(c, 1000)) for power, c in small.get(n, ())))
    return fixed, base.get(n-3, ())


def deformed(r, q, eps):
    c = {}
    for n in weights:
        fixed, tau = coefficient_polynomials(n)
        c[n] = sum(as_arb(value)*(r**power if power else 1) for power,value in fixed)
        c[n] += q*sum(as_arb(value)*(r**power if power else 1) for power,value in tau)
    assert c[1] < 0
    beta = {n:c[n]/weights[n] for n in weights}
    radicand = {n:1+eps*beta[n] for n in beta}
    assert all(value>0 for value in radicand.values())
    al = {n:value.sqrt() for n,value in radicand.items()}
    da = {n:eps*(beta[n]-beta[n+2])/(al[n]+al[n+2]) for n in range(1,12)}
    rad = sum(n*weights[n]*al[n]*da[n] for n in da)
    return c, beta, al, da, rad

def prod_delta(al, beta, n, k, eps):
    return eps*(beta[n]+beta[k]+eps*beta[n]*beta[k])/(al[n]*al[k]+1)

for slab in range(512):
    l = arb(9)/10 + arb(slab)/(100*512)
    u = l+arb(1)/(100*512)
    r = l.union(u)
    # The first reweighting used in (RW1)–(RW4).
    _, base_beta, base_al, base_da, base_rad = deformed(r, arb(0), budget)
    base_ab = sum(
        r**n * n*n * weights[n] * base_da[n] * (base_al[n] - r*r*base_al[n+2])
        for n in base_da
    )
    base_margin = sum(r**n*n*n*weights[n]*base_da[n]*base_al[n+2] for n in base_da)
    assert base_ab > arb(228)/10**8 and base_margin > 0
    min_base_ab = min(min_base_ab, float(base_ab.lower()))
    assert -arb(71)/10**7 < base_rad < -arb(64)/10**7
    base_dev = sum(r**n*n*n*weights[n]*(budget*base_beta[n]/(base_al[n]+1))**2 for n in base_da)
    assert base_dev.sqrt() < 70*budget
    base_ratio_shift = budget*(base_beta[2]-base_beta[1])/(base_al[1]*(base_al[2]+base_al[1]))
    assert abs(base_ratio_shift) < 7*budget

    # The second reweighting sets the quadratic weighted residual to zero.
    ql, qu = arb(7), arb(8)
    assert deformed(r,ql,eps)[-1] < 0
    assert deformed(r,qu,eps)[-1] > 0
    for bisection in range(12):
        qm = (ql+qu)/2
        test = deformed(r,qm,eps)[-1]
        if test < 0:
            ql=qm
        elif test > 0:
            qu=qm
        else:
            lm, um = (3*ql+qu)/4,(ql+3*qu)/4
            if deformed(r,lm,eps)[-1] < 0 and deformed(r,um,eps)[-1] > 0:
                ql,qu=lm,um
            else:
                break
    for j in range(512):
        q = (ql+(qu-ql)*arb(j)/512).union(ql+(qu-ql)*arb(j+1)/512)
        c,beta,al,da,rad = deformed(r,q,eps)
        ab = sum(r**n*n*n*weights[n]*da[n]*(al[n]-r*r*al[n+2]) for n in da)
        dilation_margin = sum(r**n*n*n*weights[n]*da[n]*al[n+2] for n in da)
        assert ab > arb(2)/10**7 and dilation_margin > 0, (slab, j, ql, qu, ab, dilation_margin)
        min_ab = min(min_ab,float(ab.lower()))
        QQ = arb(0)
        for n in range(1,12):
            diag = arb(n*(n-1))/2*weights[n]
            if n>2:
                diag += arb((n-2)**2)/4*weights[n-2]
            QQ += eps*beta[n]*diag
            QQ -= n*n*weights[n]*prod_delta(al,beta,n,n+2,eps)
            QQ += arb(n*(n+2))/4*weights[n]*prod_delta(al,beta,n,n+4,eps)
        assert QQ < -arb(2)/10**6, (slab,j,ql,qu,QQ)
        max_quartic=max(max_quartic,float(QQ.upper()))
        min_quartic=min(min_quartic,float(QQ.lower()))
        dev = sum(r**n*n*n*weights[n]*(eps*beta[n]/(al[n]+1))**2 for n in da)
        assert dev.sqrt() < 70*budget
        max_dev = max(max_dev,float(dev.sqrt().upper()))
        a2diff = abs(eps*(beta[2]-beta[1])/(al[1]*(al[2]+al[1])))
        assert a2diff < 7*budget
        max_a2 = max(max_a2,float(a2diff.upper()))
    A=(-r).acos(); B=(r/2).acos(); h=(1-r*r).sqrt(); g=(1-r*r/4).sqrt()
    S1=3/(2*pi*pi)*(A/h+B/(2*g))
    S2=3/(2*pi*pi)*(1/h**2+A*r/h**3-1/(4*g**2)+B*r/(8*g**3))
    assert r*S1+r*r*S2<8 and r*S1<2
# Explicit base shear margins and worst perturbations for unit Frobenius norm.
ell = 3*phi0/2
nu0 = phi0/2
var = arb(3)/4*nu0*(1-2/pi)
gap0 = ell*(1-hi)*(3*lo-1)/(3*hi*hmax)*var
gap1 = (1-hi)*lo*ell/hmax*var
p = arb(8).sqrt()
g = arb(2).sqrt()
u = arb(3)/5
assert 1/pi.sqrt() < u
du = u*7*budget
up = u+du
dP = 70*budget
# Corrected ordinary form.
base_B0 = (1+1/lo)*p + u*g/lo.sqrt()
base_D0 = (1/lo-lo)*p + (1-lo)*u*g/lo.sqrt()
diff_B0 = (1+1/lo+up/lo.sqrt())*dP + du*g/lo.sqrt()
diff_D0 = ((1/lo-lo)+(1-lo)*up/lo.sqrt())*dP + (1-lo)*du*g/lo.sqrt()
err0 = diff_B0*base_D0 + base_B0*diff_D0 + diff_B0*diff_D0
assert gap0 > err0
# First extra-coordinate form, no translation needed.
base_B1 = (1+1/lo)*p
base_D1 = 2*(1-lo)*p
diff_B1 = (1+1/lo)*dP
diff_D1 = 2*(1-lo)*dP
err1 = diff_B1*base_D1 + base_B1*diff_D1 + diff_B1*diff_D1
assert gap1 > err1
print("Dilation lower bounds (display only):", min_base_ab, min_ab)
print("quartic weighted Parseval bounds:", min_quartic,max_quartic)
print("max head perturbation:",max_dev,max_a2)
print("ordinary and extra margins:",gap0,err0,gap1,err1)


@lru_cache(maxsize=None)
def sector_mode(degree, frequency):
    ell = abs(frequency)
    if ell == 0 or ell > degree or (degree - ell) % 2 or ell % 3 == 0:
        return ()
    k = (degree - ell) // 2
    sign = 1 if ell % 6 in (1, 2) else -1
    pochhammer = Fraction(1)
    for j in range(k):
        pochhammer *= Fraction(ell, 2) + j
    if ell % 2:
        b = (ell + 1) // 2
        gamma = Fraction(factorial(2*b), (4**b)*factorial(b))
    else:
        gamma = factorial(ell // 2)
    prefactor = sign * pochhammer * gamma / (ell * factorial(k + ell))
    return tuple(
        (-1)**j * Fraction(comb(k + ell, k - j), factorial(j)) * prefactor
        for j in range(k + 1)
    )

def scaled_pairing(lower, upper):
    entry = Fraction(0)
    half_power = Fraction(3, 2)
    for m in range(-upper, upper + 1, 2):
        for sign in (-1, 1):
            ell = m + sign * 3
            for j, a in enumerate(sector_mode(lower, ell)):
                for k, b in enumerate(sector_mode(upper, m)):
                    deg_m = Fraction(abs(m), 2) + k
                    power = Fraction(abs(ell), 2) + j + half_power + deg_m
                    assert power.denominator == 1
                    k1 = power.numerator
                    k0 = k1 - 1
                    entry += a*b*(
                        sign*m*Fraction(factorial(k1), 2)
                        + ((-sign*m*half_power + 3*deg_m)/2) * factorial(k0)
                    )
    return Fraction(9,4)*entry

skew_pairs = {}
for m in range(1, 15):
    for n in range(max(1, m-3), m, 2):
        pairing = scaled_pairing(n, m)
        if pairing:
            skew_pairs[n,m] = arb(pairing.numerator)/(pairing.denominator*pi*pi.sqrt())


def linear_polynomials():
    polys = [[arb(0) for i in range(19)] for j in range(2)]
    for (n,m),pair in skew_pairs.items():
        for k in (n,m):
            for degree_tau, coef in enumerate(coefficient_polynomials(k)):
                for j,q in coef:
                    a = Fraction(q)
                    weight = (2*weights[k])**(-1)
                    d = pair * weight * arb(a.numerator)/a.denominator
                    polys[degree_tau][j+m] += d
                    polys[degree_tau][j+n] -= d
    r0 = arb(9)/10
    return [[sum(comb(j,k)*row[j]*r0**(j-k) for j in range(k,len(row)))
             for k in range(len(row))] for row in polys]

skew_linear = linear_polynomials()
def horner(coefficients, x):
    result = arb(0)
    for coefficient in reversed(coefficients):
        result = result*x + coefficient
    return result


def stream_residual(r, q, eps):
    _, beta, al, _, _ = deformed(r, q, eps)
    x = r-arb(9)/10
    lin = horner(skew_linear[0], x) + q*horner(skew_linear[1], x)
    # The linear part is evaluated after collecting all polynomial cancellations.
    # The arithmetic-geometric mean difference leaves this exact second-order remainder.
    rem = arb(0)
    for (n,m),pair in skew_pairs.items():
        mean = 1+eps*(beta[n]+beta[m])/2
        diff = eps*(beta[n]-beta[m])
        rem -= pair*r**n*(r-1)*sum(r**k for k in range(m-n))*diff**2/(4*(mean+al[n]*al[m]))
    return eps*lin+rem


base_lo=float("inf")
weight_lo=float("inf")
for j in range(32):
    lo = arb(9)/10 + arb(j)/(100*32)
    hi = lo + arb(1)/(100*32)
    r=lo.union(hi)
    jj=stream_residual(r,arb(0),budget)
    assert jj < -arb(2)/10**6, (j,jj)
    base_lo=min(base_lo,float((-jj).lower()))
    for u in range(4):
        q=(arb(7)+arb(u)/4).union(arb(7)+arb(u+1)/4)
        jj=stream_residual(r,q,eps)
        assert jj < -arb(2)/10**7, (j,u,jj)
        weight_lo=min(weight_lo,float((-jj).lower()))
print("Cubic stationarity residual magnitudes (lower bounds):", base_lo, weight_lo)


def sector_chaos_at(n, radial, angle_over_pi):
    if radial.is_zero():
        return arb(0)
    angle = pi*as_arb(angle_over_pi)
    total = arb(0)
    for m in range(1 if n % 2 else 2, n+1, 2):
        if m % 3 == 0:
            continue
        radial_polynomial = [as_arb(c) for c in sector_mode(n, m)]
        total += radial**(arb(m)/2)*horner(radial_polynomial, radial)*(m*angle).cos()
    factor = arb(3).sqrt()/(pi.sqrt() if n % 2 else pi)
    return factor*total


@lru_cache(maxsize=None)
def sector_value(n, radial_text, angle_over_pi):
    return sector_chaos_at(n, arb(radial_text), angle_over_pi)


def score_change(r, tau, smoothing, radial_text, angle, amplitude):
    _, beta, alpha, _, _ = deformed(r, tau, amplitude)
    return sum(
        amplitude*beta[n]/(alpha[n]+1)*smoothing**n*sector_value(n, radial_text, angle)
        for n in range(1,12)
    )


def gaussian_halfspace_tail(q, distance_squared):
    return (q*(distance_squared/(2*(1-q*q))).sqrt()).erfc()/2


upper_excess = float("inf")
lower_excess = float("inf")
for j in range(256):
    left = arb(9)/10 + arb(j)/(100*256)
    r = left.union(left+arb(1)/(100*256))
    excess = score_change(r, arb(0), r, "3.25", Fraction(0), budget)
    excess -= 2*gaussian_halfspace_tail(r, arb(39)/8)
    assert excess > arb(9)/10**6, (j,excess)
    upper_excess = min(upper_excess, float(excess.lower()))
    for k in range(32):
        tau = (7+arb(k)/32).union(7+arb(k+1)/32)
        excess = -score_change(r, tau, r, "4", Fraction(5,6), eps)
        excess -= gaussian_halfspace_tail(r, arb(8))
        assert excess > arb(1)/10**6, (j,k,excess)
        lower_excess = min(lower_excess, float(excess.lower()))
print("Contact score range violations (lower bounds):", upper_excess, lower_excess)


def Phi(x):
    return (-x/arb(2).sqrt()).erfc()/2


def biv_cdf(a,b):
    # Three-node Gauss on 64 panels, paired with a uniform analytic remainder.
    h=arb(1)/128
    theta=(arb(3)/5).sqrt()
    shift=h*theta/2
    total=arb(0)
    for j in range(64):
        mid=(arb(j)+arb(1)/2)*h
        for z,w in ((mid-shift,arb(5)/9),(mid,arb(8)/9),(mid+shift,arb(5)/9)):
            expo=-(a+b)**2/(4*(1+z))-(a-b)**2/(4*(1-z))
            total+=w*expo.exp()/(1-z*z).sqrt()
    # Complex disks of radius 1/5 around panel centers give
    # |exp(expo)/(2*pi*sqrt(1-z*z))|<1/4. The first six Taylor
    # terms are integrated exactly by Gauss. The unsigned difference
    # is bounded by the mass of both integrals times the remaining
    # geometric coefficient bound.
    ratio=5*h/2
    residual=ratio**6/(4*(1-ratio))
    assert residual<arb(15)/10**12
    enclosure=(-residual.upper()).union(residual.upper())
    return Phi(a)*Phi(b)+total*h/(4*pi)+enclosure


@lru_cache(maxsize=None)
def base_core_score(location,angle):
    r=arb(9)/10
    d=1-r*r
    label_angle=pi*arb(angle.numerator)/angle.denominator
    cos_p=(label_angle+pi/6).cos()
    cos_m=(label_angle-pi/6).cos()
    scalar=r*arb(location.numerator)/location.denominator/d.sqrt()
    return biv_cdf(scalar*cos_p,scalar*cos_m)



def probe_polynomial(angle, start, step, vector):
    anchor = arb(9)/10
    variance = 1-anchor**2
    points = [start+j*step for j in range(len(vector))]
    assert all(abs(point) <= Fraction(3,2) for point in points)
    base_score = arb(0)
    weights_by_degree = {n: [arb(0) for _ in range(n+1)] for n in range(1,12)}
    for i, x in enumerate(points):
        for j, y in enumerate(points):
            weight = arb(vector[i])*vector[j]/10**12
            weight *= (-anchor**2*as_arb((x-y)**2)/(8*variance)).exp()
            location = (x+y)/2
            radial = as_arb(location**2/2)
            theta = pi*as_arb(angle+(1 if location < 0 else 0))
            base_score += weight*base_core_score(location,angle)
            for n in range(1,12):
                factor = arb(3).sqrt()/(pi.sqrt() if n % 2 else pi)
                for m in range(1 if n % 2 else 2,n+1,2):
                    for k, coefficient in enumerate(sector_mode(n,m)):
                        h = m+2*k
                        weights_by_degree[n][h] += (
                            weight*factor*(m*theta).cos()*as_arb(coefficient)*radial**(arb(h)/2)
                        )

    # The scaled observations retain the same Gaussian wedge score and
    # Hellinger factor at every rate. Only the finite Hermite head changes.
    rate = arb_poly([anchor,1])
    variance_poly = 1-rate**2
    ratio = anchor/variance.sqrt()
    shift_poly = {
        n: sum((coef*ratio**k*rate**(n-k)*variance_poly**(k//2)
                for k,coef in enumerate(weights_by_degree[n]) if k % 2 == n % 2), arb_poly([0]))
        for n in range(1,12)
    }
    linear = [[arb_poly([0]) for _ in range(2)] for _ in range(2)]
    for n, response in shift_poly.items():
        for tau_order, coeffs in enumerate(coefficient_polynomials(n)):
            radial_poly = sum((as_arb(value)*rate**power for power,value in coeffs),arb_poly([0]))
            linear[n % 2][tau_order] += radial_poly*response*(1/weights[n])
    return base_score, shift_poly, linear


def gram_quadratic(r, tau, amplitude, probe):
    base_score, responses, linear = probe
    x = r-arb(9)/10
    sigma = (1-r*r).sqrt()
    _, beta, alpha, _, _ = deformed(r, tau, amplitude)
    change = amplitude/2*(
        linear[0][0](x) + tau*linear[0][1](x) + sigma*(linear[1][0](x) + tau*linear[1][1](x))
    )
    correction = sum(
        (amplitude*beta[n])**2*responses[n](x)*(sigma if n % 2 else 1)/(2*(1+alpha[n])**2)
        for n in range(1,12)
    )
    return base_score + change - correction


first_geometry = (Fraction(3,4), Fraction("-.95"), Fraction(".49"))
second_geometry = (Fraction(1), Fraction("-1.225"), Fraction(".545"))
first_probe = probe_polynomial(
    *first_geometry, [-3822,26010,-100796,283735,-592125,747015],
)
second_probe = probe_polynomial(
    *second_geometry, [-1624,10996,-46705,160103,-454651,874846],
)
first_upper = -1.0
second_upper = -1.0
for slab in range(256):
    left = arb(9)/10 + arb(slab)/(100*256)
    r = left.union(left+arb(1)/(100*256))
    first = gram_quadratic(r, arb(0), budget, first_probe)
    second = gram_quadratic(r, arb(7).union(arb(8)), eps, second_probe)
    assert first < -arb(12)/10**8, (slab,first)
    assert second < -arb(1)/10**8, (slab,second)
    first_upper = max(first_upper, float(first.upper()))
    second_upper = max(second_upper, float(second.upper()))
print("Six-point score Gram quadratic upper bounds:", first_upper, second_upper)


minimum=float("inf")
for angle, start, step, tau, amplitude in (
    (*first_geometry, arb(0), budget),
    (*second_geometry, arb(7).union(arb(8)), eps),
):
    for j in range(11):
        location=start+j*step/2
        for label in range(3):
            theta=angle-Fraction(2*label,3)
            reference=base_core_score(location,theta)
            for k in range(16):
                left=arb(9)/10+arb(k)/1600
                r=left.union(left+arb(1)/1600)
                scale2=(arb(9)/(10*r))**2*(1-r*r)/(arb(19)/100)
                _,beta,al,_,_=deformed(r,tau,amplitude)
                radial = as_arb(location**2/2)*scale2
                source_angle = theta + (1 if location < 0 else 0)
                score = reference + sum(
                    amplitude*beta[n]/(al[n]+1)*r**n*sector_chaos_at(n, radial, source_angle)
                    for n in range(1,12)
                )
                assert score > arb(1)/10000,(j,k,theta,score)
                minimum=min(minimum,float(score.lower()))
print("Six-point midpoint scalar score lower bound:", minimum)


def tilted_polynomials(anchor):
    rate = arb_poly([arb(9)/10, 1])
    inverse_scale_squared = (1-rate)*(1/(1-anchor))
    template = [arb_poly([0]) for _ in range(12)]
    for n in range(1,12):
        term = weights[n]*anchor**n*inverse_scale_squared**(n//2)
        rising = arb(1)
        for k in range((11-n)//2+1):
            template[n+2*k] += term*rising*(1-inverse_scale_squared)**k
            rising *= (arb(n)/2+k)/(k+1)
    linear = [[arb_poly([0]) for _ in range(2)] for _ in range(2)]
    for n in range(1,12):
        for j, coeffs in enumerate(coefficient_polynomials(n)):
            poly = sum((as_arb(coefficient)*rate**power for power,coefficient in coeffs),arb_poly([0]))
            linear[n%2][j] += poly*template[n]*(1/weights[n])
    return template, linear

def tilted_gain_lower(r, tau, anchor, amp, data):
    template, linear = data
    x = r-arb(9)/10
    f = ((1-r)/(1-anchor)).sqrt()
    _, beta, alpha, _, _ = deformed(r, tau, amp)
    ell = amp*(linear[0][0](x)+tau*linear[0][1](x)+f*(linear[1][0](x)+tau*linear[1][1](x)))
    debit = sum((amp*beta[n])**2*template[n](x)*(f if n%2 else 1)/(1+alpha[n])**2 for n in range(1,12))
    return ell-debit

anchors=[arb(22)/25, arb(17)/20]
banks=[tilted_polynomials(anchor) for anchor in anchors]
minimums=[float("inf"),float("inf")]
for j in range(128):
    left=arb(9)/10+arb(j)/(100*128)
    r=left.union(left+arb(1)/(100*128))
    for k, (tau, anchor, amp, data, target) in enumerate((
        (arb(0),anchors[0],budget,banks[0],arb(4)/10**7),
        (arb(7).union(arb(8)),anchors[1],eps,banks[1],arb(4)/10**8),
    )):
        out=tilted_gain_lower(r,tau,anchor,amp,data)
        assert out>target,(j,k,out)
        minimums[k]=min(minimums[k],float(out.lower()))
print("Directed anchored rescaling gains (lower bounds):", minimums)
