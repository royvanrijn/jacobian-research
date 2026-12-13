"""Directed bounds for the orientation budget, transverse slices and displacement."""
from flint import arb as A, ctx

ctx.prec = 192
pi = A.pi()
f = 1/(2*pi).sqrt()
h = A('1e-10')
L = A('4.21e-8')
cost = A('5.2e-8')
p = A('.002')
pmin = A('2e-13')
Pstar = 3*f/2
area = A('.12')


def surface():
    # Normalized simplex derivative, density change, lost starts and short loops.
    assert 3/(8*pi*A('.75').sqrt()*2*f) < 1
    assert (10+11*h)**2/2 < 50 + 111*h
    assert (-111*h).exp()*(1-2*f*A(-50).exp()/10) > 1-112*h
    assert 30/(2*pi) < 5
    assert f*(-(1+12*h)**2/2).exp() > A('.2')
    assert 14*h*20 < A('.2')
    assert (10+1/A(10)+1)*A(-50).exp() < A('1e-19')
    assert (Pstar+h)/(1-112*h)+5*h-Pstar+L+A('1e-19') < cost
    print("Orientation error below", cost)


def slices():
    b = A('.01')
    d = A('.024')
    assert 100000*h < b
    assert A('.22')*(-A('.61')**2/2).exp()*(
        (d-b)*b*b+(b**3-A('1e-15'))/3)/(2*pi) > L
    assert 2*d/A(3).sqrt() < A('.028')
    assert (-A('.61')**2/2).exp()/(2*pi) > area
    err = (2*A('.58')*cost/area).sqrt()
    assert err < A('.00072')
    assert A('.58')-A('.028')-err > A('.54')
    assert A('.028')+err < A('.04')
    assert A('.1')*A(3).sqrt()/2-A('.04') > d
    assert ((A('.54')**2+A('.04')**2).sqrt() < A('.6'))
    assert (err/(A('.5')-err)).asin() < A('.0015')
    assert A('.44')-cost/area > A('.439')
    P = ((2*L/area/A('.439')).sqrt()+err)/(A('1.5').sqrt())
    assert P < A(".00162") < p
    print("Apex distance upper bound", P)


def balance():
    # Only parameters differing from SE3 are needed.
    assert 4*L.sqrt()*6 + (6+1/A(6))*A(-18).exp() < A('.005')
    assert (A('.005')+p)/f+A('.0015')*A(3).sqrt()/2+8*A(-50).exp()/pmin < A('.020')
    assert A('1.004')*A('.020')+A('.004')*A('.87') < A('.028')
    assert A('.32')*(A('.028')+h*h/pmin) < A('.009')
    assert A('.91')*(1/(8*pi)-3*A('.0074')) > A('.014')
    print("Signed balance and derivative contradiction passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    surface()
    slices()
    balance()
