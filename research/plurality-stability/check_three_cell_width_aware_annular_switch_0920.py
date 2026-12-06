"""Directed mixed angular derivative budgets for same-angle winner tests."""
from fractions import Fraction as Q
from flint import arb, ctx
from check_three_cell_two_annulus_switch_0920 import (
    width_law, outside_earlier_tests, signed_radial_moments, slope, derivative_bounds,
)
from three_cell_d900_labelled_radial import ac


def box(a, b):
    return ac((a+b)/2) + arb(0, ac((b-a)/2).upper())


def max_integral_value(u, w):
    # u is a point. Convexity in w makes its outward endpoints sufficient.
    a = 1-w
    Hplus, Hminus = u.exp()*(u-w), (-u).exp()*(-u-w)
    if u < a:
        return Hplus-Hminus
    if u > a:
        return Hplus+Hminus+2*(-a).exp()
    return (Hplus-Hminus).union(Hplus+Hminus+2*(-a).exp())


def gsource(a, b):
    c = (-2*ac(b).log()).nonnegative_part().sqrt()
    d = (-2*ac(a).log()).sqrt()
    return c.union(d)


def build_source(profile, Y=Q(1,200), N=500):
    cuts = sorted({Q(j,N) for j in range(N+1) if Q(j,N) >= Y} | {Y}
                  | {v for a,b,w in profile for v in (a,b) if v >= Y})
    out = []
    for a,b in zip(cuts[:-1],cuts[1:],strict=True):
        x,_,y = next(w for lo,hi,w in profile if lo<=a and b<=hi)
        zeta=min(x,1-x)+min(y,1-y)
        if zeta:
            out.append((gsource(a,b),ac(b-a),ac(zeta)))
    return out,(-2*ac(Y).log()).sqrt()


def cap_from_source(source,r,s):
    d = 1-r*r
    k = r/d.sqrt()
    w = (k*s)**2
    total = arb(0)
    src,T = source
    for R,m,zeta in src:
        u=r*s*R/d
        U=u.upper()
        base = (-(k*R)**2/2-w/2).exp()/d
        J = max(max_integral_value(U,W).upper() for W in (w.lower(),w.upper()))
        angular_mean = base/(arb.pi()*s)*J
        expgain = min(arb(1),((-arb(1)/2).exp()/u.sqrt()).upper()) if u>0 else arb(1)
        angular_peak = base/s*u*(1-w+u)*u.exp()*expgain
        total += m*min(angular_mean.upper(), (zeta*angular_peak).upper())
    z = (T-r*s)/d.sqrt()
    assert z > 0
    tail = k*(1+w).sqrt()*(-z*z/4).exp()
    return total+tail


def checker(rate_steps=60, angular_steps=12, source_steps=500, target=Q(".79")):
    profile=width_law(target)
    outside_earlier_tests(profile)
    src=build_source(profile,N=source_steps)
    gap=arb(1)
    low_slice = None
    eta=ac(2*(1-target))
    Kall=arb(0)
    minS=arb(1)
    for i in range(rate_steps):
        r = box(Q(".892") + i*Q(".030")/rate_steps,
                Q(".892")+(i+1)*Q(".030")/rate_steps)
        ss=[box(Q(".289")+j*Q(".012")/angular_steps,
                Q(".289")+(j+1)*Q(".012")/angular_steps) for j in range(angular_steps)]
        rm=signed_radial_moments(profile,ac(Q(".892")+(i+Q(1,2))*Q(".030")/rate_steps))
        rc=ac(Q(".892")+(i+Q(1,2))*Q(".030")/rate_steps)
        d=1-r*r
        H=derivative_bounds(r)[1]
        # Centered Gaussian Hermite polynomials in the two coordinates
        # give this L2 norm for the r derivative of the radial derivative.
        r_lip=(d*d+8*r**4+2*r*r*ac(Q(".295"))**2*d).sqrt()/d**ac(Q(3,2))
        alpha=(slope(rc,ac(Q(".295")),rm)
               -r_lip*ac(Q(".015")/rate_steps)
               -H*ac(Q(".001"))
               -((r/d.sqrt())**3)*arb(6).sqrt()*ac(Q(".012")**2/24)).lower()
        K=max(cap_from_source(src,r,s).upper() for s in ss)
        comp=(alpha-(arb.pi()/2)*eta**2*K).lower()
        if comp < gap:
            gap = comp; low_slice=i
        Kall=max(Kall,K); minS=min(minS,alpha)
        if i%10==0 or comp<0: print(i,'K',K.str(9),'alpha',alpha.str(9),'gap',comp.str(9),flush=True)
    print('minimum gap',gap.str(12),'slab',low_slice,'maximum K',Kall.str(10),'minimum alpha',minS.str(10),flush=True)
    return gap, Kall

def verify_uniform_constants():
    r_max = ac(Q(".922"))
    sigma = (1-r_max*r_max).sqrt()
    kappa = r_max/sigma
    x = kappa*ac(Q(".301"))
    # E|1+xZ| = 1+2x phi(1/x)-2 Phi(-1/x).
    phi = (-1/(2*x*x)).exp()/(2*arb.pi()).sqrt()
    K = kappa*(2/arb.pi()).sqrt()*(1+2*x*phi-(1/(arb(2).sqrt()*x)).erfc())
    assert K < arb("2.001")
    H = derivative_bounds(r_max)[1]
    assert arb.pi()/2 * K * ac(Q(".32"))**2 + ac(Q(".003")) * H < arb(".339")

    d_min, d_max = 1-r_max*r_max, 1-ac(Q(".892"))**2
    s = arb(".301")
    a = d_max.sqrt()*(-arb(1)/2).exp()
    prefix = (s*s/2).exp()/d_min**2
    peak = prefix*(s+a+s/d_min*(s*s+2*s*a+2*d_max*(-arb(1)).exp()))
    assert peak < 70
    assert prefix*(2*s+a) < 42

    mass = min(((-ac(a)**2/2).exp()-(-ac(b)**2/2).exp()).lower()
               for a,b in [(Q(".289"),Q(".291")),(Q(".299"),Q(".301"))])
    assert mass > arb(".00055")
    delta = ac(Q(1,10**6))
    eta_in = ac(Q(".42"))
    eta_out = eta_in + delta/arb(".00055")
    growth = 42*delta + (arb.pi()/2)*(
        70*delta*eta_out**2 + arb("1.694")*(eta_out**2-eta_in**2))
    assert growth < arb(".0042")

if __name__ == "__main__":
    ctx.prec = 100
    verify_uniform_constants()
    gap, cap = checker(150,12,1600)
    assert gap > arb(".0068") and cap < arb("1.694")
