#!/usr/bin/env python3
"""Directed-ball checks for FOUR_CUT_CAPS.md. Requires python-flint."""
from flint import arb as A, ctx

ctx.prec = 144


def require(test, name):
    if not test:
        raise ArithmeticError(name)


PI = A.pi()
Z = A(0)
C = A(1)/3
D = A('.58')
T = A('.9')
ODD = A('.385962')
ALPHA = C-1/(27*T*T)
BETA = A('.96')
B0, LAM, MU = A('.29716'), A('.03062'), A('.000486')
BASE = A(1)/4-ODD/(27*T**3)
# Price and quadratic correction at b = 0, .02, ..., .40 in 1/100000.
PRICE = [-9703, -9994, -9936, -9575, -8989, -8234, -7433, -6605,
         -5757, -4896, -4031, -3169, -2324, -1514, -772, 145,
         1030, 1835, 2571, 3253, 3896]
QUAD = [-3771, -3884, -3812, -3600, -3292, -2909, -2536, -2178,
        -1834, -1506, -1193, -900, -638, -425, -243, 59, 186,
        206, 202, 190, 176]


def phi_cdf(x):
    return (1+(x/A(2).sqrt()).erf())/2


def odd_bound():
    z = A('.6744895')
    require(phi_cdf(-z) > A('.25') > phi_cdf(-A('.674490')), "quantile")
    require(phi_cdf(-A('1.7')) < A('.05'), "central interval")
    require((A('1.7')**2*9/19).exp()/A(19).sqrt() < 1, "curvature")
    require(phi_cdf(-z/A(19).sqrt()) < A('.45'), "slope")
    # Integrate in angle. A midpoint remainder works for either quantile endpoint.
    n = 24000
    half = T.asin()
    step = 2*half/n
    value = Z
    zsq = z.union(A('.67449'))**2
    for j in range(n):
        angle = -half+step*(2*j+1)/2
        value += (-zsq/(1+angle.sin())).exp()
    value *= step/PI
    rem = 700*(2*half)**3/(24*n*n*PI)
    require(4*A('.096') < value-rem and value+rem < ODD, "odd integral")
    require(1-A('.75')/(27*T**3) >= BETA, "mass coefficient")
    require(1/(2*PI).sqrt() < A('.4'), "maximum individual first moment")
    print("Odd comparison at 0.9 and uniform mass coefficient passed.")


def quad_positive(a, b, c, lo, hi):
    """Integral of the positive part of a*x^2+b*x+c, with measure dx/2."""
    def integ(x, y):
        return (y-x)*(a*(x*x+x*y+y*y)/3 + b*(x+y)/2 + c)/2

    def clip(x):
        return x.max(lo).min(hi)

    require(a > 0 or a < 0, "nonzero quadratic coefficient")
    mid = -b/(2*a)
    half = (b*b-4*a*c).max(Z).sqrt()/(2*abs(a))
    x, y = clip(mid-half), clip(mid+half)
    if a < 0:
        return integ(x, y)
    return integ(lo, x)+integ(y, hi)


def hats(n):
    """Integrals of the continuous linear hat basis against the chi-3 density."""
    mass = [Z]*(8*n+1)
    scale = (2/PI).sqrt()
    prev0, prev1 = Z, -2*scale
    for j in range(1, 8*n+1):
        r = A(j)/n
        h = scale*(-r*r/2).exp()
        val0 = (r/A(2).sqrt()).erf()-r*h
        val1 = -(r*r+2)*h
        dm, dr = val0-prev0, val1-prev1
        mass[j-1] += j*dm-n*dr
        mass[j] += n*dr-(j-1)*dm
        prev0, prev1 = val0, val1
    require(all(w > 0 for w in mass) and sum(mass) < 1, "radial weights")
    return mass


def support(r, m1, m2):
    """Mean of the clamped common score and its three angular quadratics."""
    L = LAM+MU*(7-r*r)
    x, y = 2*ALPHA*B0*r, L*r*r
    s0 = A('.17')*abs(ALPHA*r-A('.48')-A('.12')*(r*r/4-1))+A('.001')
    s = s0.min(x-2*D*y)
    require(y > 0 and s > 0, "increasing common score")
    def common(u):
        return x*u-y*(u*u-C)-s*(u-A('.5'))
    # For u>=D the regular maximum has constant density 2.
    reduction = (1-D)**2*((x-s)-2*y*(2*D+1)/3)
    mean = x*m1-y*(m2-C)-s*(m1-A('.5'))-reduction
    return mean, x-2*D*y-s, [(Z, Z, common(C), A(-1), C),
                  (-y, x-s, y*C+s/2, C, D),
                  (Z, Z, common(D), D, A(1))]


def grid_value(i, values):
    j, k = divmod(i, 4)
    return A((4-k)*values[j]+k*values[min(20, j+1)])/400000


def verify():
    # Analytic controls for the angular integral, including no real roots.
    for a, b, c, value in [(1, 0, -1, 0), (1, 0, 1, A(4)/3),
                           (-1, 0, A(1)/4, A(1)/12), (1, 0, -A(1)/4, A(1)/6),
                           (-1, 2, -1, 0), (1, 2, 0, A(2)/3)]:
        check = quad_positive(A(a), A(b), A(c), A(-1), A(1))
        require(abs(check-value) < A('1e-30'), "angular integral control")
    odd_bound()
    n = 128
    weights = hats(n)
    m1 = 2*A(3).sqrt()*(-C).acos()/(PI*PI.sqrt())/(8/PI).sqrt()
    m2 = (1+4/(A(3).sqrt()*PI))/3
    require(C < m1 < 1 and C < m2 < 1, "tetrahedral moments")
    common, slope = Z, Z
    rows = []
    for j, weight in enumerate(weights[1:], 1):
        r = A(j)/n
        mean, derivative, pieces = support(r, m1, m2)
        common += weight*mean
        slope += weight*derivative
        rows.append((weight, r, (LAM+MU*(7-r*r))*r*r, pieces))
    require(max(map(abs, QUAD)) <= 4000 and max(map(abs, PRICE)) <= 10000,
            "test parameter ranges")
    # For r in [0,8], absolute second derivative of an individual score.
    require(2*A('.04')+2*C*abs(2*(LAM+7*MU)-12*MU*64) < A('.3') and
            2*A('.04')+2*C*abs(2*(LAM+7*MU)) < A('.3'), "radial curvature")
    tail = (2/PI).sqrt()*(-A(32)).exp()*(8**5+5*8**3+15*8+A(15)/8)
    require(tail < A('.000000001'), "chi-3 tail")
    cost = A('.3')/(8*n*n)+tail+ALPHA/200**2
    worst = A(1)
    for i in range(81):
        b = A(i)/200
        price = grid_value(i, PRICE)
        g = grid_value(i, QUAD)
        excess = weights[0]*(g-price).max(Z)
        for weight, r, y, pieces in rows:
            qa, qb, qc = -y-g*r*r, 2*ALPHA*b*r, y*C+g-price
            excess += weight*sum(quad_positive(qa-a, qb-v, qc-w, lo, hi)
                                 for a, v, w, lo, hi in pieces)
        penalty = 3*LAM**2+6*LAM*g+9*g*g/2+378*MU**2
        bound = BASE-common+4*(ALPHA*b*b-price/4-price**2/(4*BETA)
                               -penalty-excess)
        worst = worst.min(bound)
    print("81 lengths, 1025 radial nodes. Grid lower bound:", worst)
    print("After both interpolations and the tail:", worst-cost)
    require(worst > A('.1403154') and worst-cost > A('.1403059'), "global bound")
    # A thin band about a plane forces both a common-score loss
    # and a nonzero mean of the four degree-two tests.
    width = A('.1')
    area = ((D-width)**3-(C-width)**3)/6-(D-m1+(1-D)**2)
    require(max(QUAD) <= 210 and LAM+A('.0021') < A('.033'), "largest correction")
    residual = 4*LAM/3-A('.033')*4*width**2
    require(slope > A('.14') and area > A('.0047'), "angular loss")
    require(residual > 0 and 9*residual**2/8 > A('.00175'), "quadratic loss")
    print("Common-score slope:", slope)
    print("Passed. Collision > 0.1403059, and > 0.14270 in the thin band.")


if __name__ == '__main__':
    verify()
