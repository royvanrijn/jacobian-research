"""Directed constants in the density, escape and signed balance estimates."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
h = A('1e-8')
r = 1-h*h
p = A('.002')
pmin = A('2e-13')


def coarse():
    e = A('.00801')
    r0 = 1-e*e
    R, b = A('3.61'), A('.055')
    assert (2*(1-(1-A('.008')**2).sqrt())).sqrt() < e
    assert 3*(A('1.5')-(-A('.431')**2/(1+r0)).exp())*(1+e*e)/pi < A('.6')
    assert A('.331')-(-A('4.5')).exp() > 1/(2*pi*(1-e*e))
    assert e*R/2 < 1 and 4*e < b
    z = b+5*e/2
    assert (-(R*z+z*z/2)/r0).exp() > A('.75')
    assert ((R*b+e*e*R**2)/r0).exp() < A('1.23')
    assert R*e/(2*r0) < A('.015')
    assert 2*(A('.03')**2).exp() < 3
    assert 1/(2*f)+A('.015')*A(24).sqrt() < A('1.35')
    k = (A('.75')*A('.84')-A('.6')*A('1.23')*b*pi.sqrt())/(3*A('1.23')*A('1.35'))
    assert k > A('.10') and 1/A(400) > A('.002')
    assert (A('.10')*A('.9')/2)**2 > A('.002') and A('.10')*36 > A('.002')*40**2
    assert f*(A('1.6')-1/A('1.6'))/2-3*e**2-80*e**3 > A('.18')
    assert 2/r0+A('1.6') < A('3.61')
    assert 8*e**2 < 5/A(648)
    assert r0*A('.14')*A(3).sqrt()/2-3*e > A('.08')
    assert (3*e/(A('1.96')*r0)).asin() < A('.015')
    assert A(3).sqrt()*(2-3*e)/2 - 3*e > A('.39')
    assert A(3).sqrt()*(3-3*e)/2 - 3*e > A('1.44')
    assert (3*e/A('3.61')).asin() < A('.01')
    assert A('3.61')*r0 - 2 > 1 and 2/r0-2 < A('.001')
    assert A('1.6')*r0 > 1 and (2*p).asin() < A('.005')
    assert (A(3).sqrt()/2-A('.04'))*A('.19') > A('.08')
    print("Noise up to .008, coarse density and escape passed")


def density():
    assert 3*(A('1.5')-(-A('.431')**2/(1+r)).exp())*(1+h*h)/pi < A('.6')
    assert A('.331')-(-A('4.5')).exp() > 1/(2*pi*(1-h*h))
    assert 1-(-A('12.5')).exp()-1/(2*pi) > A('.84')
    # Disk of area >=100. Keep |z|<=5, use sqrt(1-u)>=1-u.
    assert 2*(1/(2*f)-A('5.2')*(-A('12.5')).exp())/pi.sqrt() - 3/(2*f)*pi.sqrt()/600 > A('1.36')
    # Integral of outward radial displacement per first endpoint.
    assert f + A('.01') + A('.0001') < A('.411')
    assert 2*((A('.0002'))**2).exp() < 3
    assert (6*A(-4998).exp()).sqrt() < A('.0001')
    for radius, cap, low, high, c in [
        ('3.61', '.055', '.81', '1.23', '.08'),
        ('.6', '.01', '.99', '1.01', '.22'),
    ]:
        R, b, lo, hi, c = map(A, [radius, cap, low, high, c])
        a = 1-h*h
        z = b+5*h/2
        assert (-(R*z+z*z/2)/a).exp() > lo
        assert ((R*b+h*h*R**2)/a).exp() < hi
        assert R*h/(2*a) < A('.0001')
        # exp(.0001|Z|)-1 <= .0001|Z| exp(.0001|Z|).
        assert A('.0001')*(8*A(3)).sqrt() < A('.0009')
        assert f + A('.01') + A('.0009') + A('.0001') < A('.411')
        for d, length, goal in [('.84', 4800, 100), ('1.36', None, c)]:
            k = (lo*A(d)-A('.6')*hi*b*pi.sqrt())/(3*hi*A('.411'))
            if length:
                assert k*length > goal
            else:
                assert (k*A('.95')/2)**2 > goal
    print("Local density coefficients .08 and .22 passed")


def entrance():
    for R, d in [('2', '.08'), ('3', '.39'), ('3.61', '1.44')]:
        R, d, b = A(R), A(d), A('.055')
        unit = b*b*(d-b)*(-(R+b)**2/2).exp()/(2*pi)
        assert A('.08')*unit > A('4.21e-8')
        assert A('.002')*unit > A('1.5e-9')
    d = A('.0017')
    assert A('.22')*(d**3-A('1e-9')**3)*(-A('.512')**2/2).exp()/(6*pi) > A('4.21e-11')
    assert 2*d/A(3).sqrt() < p
    # Distance to a sector wall for radius >=2 or >=3 in an axial ball.
    for t, d in [('2', '.39'), ('3', '1.44')]:
        t = A(t)
        cosine = (t*t+4-A('1.601')**2)/(4*t)
        assert t*(pi/3-A('.01')-cosine.acos()).sin() > A(d)
    assert 2/r+A('1.6') < A('3.61')
    assert 2*(A(3).sqrt()/2-A('.01'))-A('1.6') > A('.1')
    assert (A(3).sqrt()/2-A('.04'))*A('.13') > A('.1')
    assert A('1.99')*A('.04')+A('.02') < A('1.6')
    assert A('1.99')*(A(3).sqrt()/2-A('.04')) > A('.1')
    assert A(3).sqrt() > A('1.44')
    assert f*(A('1.6')-1/A('1.6'))/2-3*h**2-80*h**3 > A('.18')
    assert 2*h**2/A('.005')**2 < 5/A(648)
    assert r*A('.14')-3*h > A('.13')
    print("Three escape directions and triple localization passed")


def arms():
    init, g = A('.007'), A('.0004')
    assert A('.252')*p**2 + A('.34')*p*3*f < A('.119')*init
    assert ((p+A('.0017'))/(A('.5')-3*init)).asin() < A('.008')
    assert f*A(6).sqrt()*A('.5')**A('1.5')*2/3+(2*f).sqrt()+6*f*init.sqrt() < A('1.4')
    rhs = A('.252')*p**2+A('.34')*p*(A('2.5')*g.sqrt()+A('.0096'))
    assert rhs < A('.119')*g and rhs < A('.000042')
    assert (-10*p-p*p/2-(1+11*h)**2/2).exp() > A('.59')
    # If t<=.2 at s>=.5, charge advances from .25 to .5.
    z = A('.17')
    assert ((A('.75')-h)**2-(A('.45')+p+h)**2)/2 > z
    assert 1-(1+z)*(-z).exp() > A('.012')
    assert A('.59')*(-A('.7')**2/2).exp()*A('.012')/(2*pi)**2 > A('.000042')
    assert ((A(104).sqrt()-h)**2-(10+p+h)**2)/2 > A('1.97')
    assert 1-A('2.97')*(-A('1.97')).exp() > A('.58')
    assert 4*A('.59')*A('.58')*f**3 > 1/A(12)
    assert (p/A('.2')).asin() < A('.011')
    assert A('.06').sqrt().asin()+A('.008') < pi/3-A('.004')
    assert pi/3+A('.008') < A('1.1')
    assert (-(A('.5')+12*h)**2/2).exp() > A('.8')
    assert (12*p+30*h).exp() < A('1.025')
    assert 20*pi*A('1.025')*4+1 < 265
    print("Initial defects and late returns passed")


def signed():
    g, angle = A('.0004'), A('.016')
    assert A('17.6')+20+(A('.4')*103**2+5000/f)*g < 45
    assert 265/f < 670
    assert 24*A('4.21e-11').sqrt()+(6+1/A(6))*A(-18).exp() < A('.00016')
    err = (A('.00016')+p)/f+A('.008')*A(3).sqrt()/2+8*A(-50).exp()/pmin
    assert err < A('.013')
    assert (1+angle)*45+10 < 56 and (1+angle)*132 < 135 and (1+angle)*670 < 685
    assert (1+angle)*A('.013')+angle*A('.87') < A('.028')
    assert angle*A('5.3') < A('.085')
    assert A('.119')-A('.32')*56*p > A('.083')
    assert 1-A('.32')*135*p > A('.91') and 1-A('.32')*685*p > A('.56')
    assert A('.32')*(A('.028')+A('1e-32')/pmin) < A('.009')
    assert (A('.32')*A('.085'))**2 < 4*A('.04')*A('.005')
    # Reinsert G < P^2 into the diagonal comparison.
    assert (A('.4')+A(10).sqrt())*p+(6*p*p+angle)*(f+A('.5')) < A('.022')
    assert (2*p+4*A('.022'))/(pi*(1+r)**2) < A('.0074')
    assert A('.91')*(1/(8*pi)-3*A('.0074')) > A('.014')
    print("Signed widths, cancellation and strict diagonal surplus passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    coarse()
    density()
    entrance()
    arms()
    signed()
