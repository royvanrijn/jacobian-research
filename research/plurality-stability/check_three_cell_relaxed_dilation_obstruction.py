from math import factorial
from fractions import Fraction
from flint import arb, ctx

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

def deformed(r, q, eps):
    c = {n:arb(0) for n in weights}
    base = [-r**4,r**4+2*r**2,-(1+2*r**2),arb(1)]
    for j in range(4):
        c[2+2*j] += base[j]
        c[5+2*j] += q*base[j]
    for n, value in [(1, -r**2), (2, r**2+2*r), (3, -1-2*r), (4, arb(1))]:
        c[n] += value/1000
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
