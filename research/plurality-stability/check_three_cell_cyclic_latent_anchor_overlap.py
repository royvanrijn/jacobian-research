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
    ratio=f*f
    square=arb(0)
    for n in range(1,12):
        rising=arb(1)
        shift=arb(0)
        for k in range((11-n)//2+1):
            m=n+2*k
            shift+=amp*beta[m]/(1+alpha[m])*rising*(1-ratio)**k
            rising*=(arb(n)/2+k)/(k+1)
        shift*=f**n
        sq=max(arb(0),abs(shift).lower())**2
        square+=anchor**n*weights[n]*sq
    return ell-debit+square


def replay():
    bands=[
        (arb(0),arb(221)/250,budget,arb(48)/10**8,arb(1)/10**7,arb(66)/10**5),
        (arb(7).union(arb(8)),arb(793)/1000,eps,arb(1)/10**7,arb(1)/10**8,arb(29)/10**5),
    ]
    for tau,s,amp,target,small_sym,small_other in bands:
        bank=tilted_polynomials(s)
        min_gap,max_eta=arb(1),arb(0)
        for j in range(256):
            left=arb(9)/10+arb(j)/(100*256)
            r=left.union(left+arb(1)/(100*256))
            gain=tilted_gain_lower(r,tau,s,amp,bank)
            assert gain>target,(s,j,gain,target)
            min_gap=min(min_gap,gain.lower())
            _,beta,al,_,_=deformed(r,tau,amp)
            eta=sum((r**n*weights[n]*abs(amp*beta[n]/(al[n]+1)).upper()**2
                     for n in range(1,12)),arb(0)).sqrt()
            max_eta=max(max_eta,eta.upper())
        assert max_eta<arb(7)/10000
        v=s*(1-hi)/(hi*(1-s))
        kappa=(1-v)/(v*(2-v)).sqrt()
        sup=max(arb(1),(1/v-1).upper())
        coefficient=2*((arb(2)/3).sqrt()*kappa+sup*max_eta)
        obstruction=coefficient*small_sym+small_sym**2+small_other**2
        assert obstruction<target,(s,obstruction,target)
        print("s",s,"formal gain >",min_gap,"score perturbation <",max_eta,
              "remainder charge <",obstruction,"gap after charge >",min_gap-obstruction)
        target_a=(arb(31)/10**8 if s>arb(4)/5 else arb(5)/10**8)
        centered_simplex=(3/(4*pi*pi))*(((-s).acos())**2-(s/2).acos()**2)
        direct=2*((centered_simplex/v).sqrt()+max_eta/v)*target_a
        assert direct<target,(s,direct,target)
        print("direct all-assignment charge <",direct,"gap after charge >",min_gap-direct)
if __name__=="__main__":
    replay()
