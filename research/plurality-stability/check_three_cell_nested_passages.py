"""Directed scalar checks and rotation systems for the two internal junction test."""
from itertools import product
from flint import arb as A, ctx

ctx.prec = 144
pi = A.pi()
f = 1/(2*pi).sqrt()
h = A(".008")
r = (1-h*h).sqrt()
k = A(".085")


def Q(x):
    return (x/A(2).sqrt()).erfc()/2


def g(x):
    return (-x*x/2).exp()


def inv(q):
    return (1-2*q).erfinv()*A(2).sqrt()


def circle(x, y):
    q, t = (x/(2*pi))**2, (y/(2*pi))**2
    term = total = A(1)
    for i in range(1, 10):
        term = term*(q/(2*i))**2
        total += term
    return f*x*(-t).exp()*total


def rotations():
    # P,Q,R,S numbered 0..3. Close the bridge stubs by an extra ij edge.
    match = [[1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]]
    counts = {}
    for a, b in product(range(3), repeat=2):
        pairing = [match[0], match[a], match[b]]
        if a == b == 0:
            continue
        planar = 0
        for signs in product([-1, 1], repeat=4):
            darts = set(product(range(4), range(3)))
            faces = []
            while darts:
                v, tag = next(iter(darts))
                corners = set()
                while (v, tag) in darts:
                    darts.remove((v, tag))
                    v = pairing[tag][v]
                    out = (tag+signs[v]) % 3
                    corners.add(3-tag-out)  # label omitted by the third tag
                    tag = out
                faces.append(len(corners))
            if len(faces) == 4 and max(faces) == 1:
                planar += 1
        counts[a, b] = planar
        assert planar == (2 if len({0, a, b}) == 2 else 0)
    # a=b!=0 leaves RS a bridge after deleting the closing edge.
    assert sum(counts.values()) == 12
    print("Planar label-compatible rotations by pair of matchings", counts)


def boundary():
    assert 22*h/(1+r) < A(".09")
    assert h*h*22**2/(1+r)**2 < A("1.01").log()
    assert h*h*(h*h/r)/(1+r)**2 < A(".001")
    assert f*g(A(1))/r < A(".243") and 1/(2*r) < A(".501")
    assert A("2.30")*r.sqrt() > A("2.299")
    for i in range(2299, 3000):
        x, y = A(i)/1000, A(i+1)/1000
        v = (y/(2*pi))**2
        q = A(".331")-A(".243")*v-1+(-A(".501")*v).exp()
        assert 0 < q < A(".5")
        t = inv(Q(inv(q)+A(".09"))**A("2.002"))
        gain = A(".75")**2*f*x*(-v).exp()*g(t)/(A("1.01")*A("2.002").sqrt())
        assert A(".75")*circle(x, y)+gain > A("1.004")*(A(".5")+A(".923")*y/(4*pi))
    print("Forbidden common-trace lengths [2.299,5] in b units with MP1")


def H(x):
    return 1-2*Q(x)-2*f*(1-g(x))/x if x > 0 else A(0)


def short():
    z, eta, L = A(".746"), A(".478"), A("2.3")
    flux = L*(A(".5")+A(".923")*L/(4*pi))
    loss = (L*L/32).exp()/(8*pi*pi*r)*flux*A("1.004")/(A(".75")**2*f)
    assert Q(z) < A(".331")-loss
    assert (A(".479")*r.sqrt()-eta)*g(z+2) > A("3.16")*g(5*r)/A(".995")
    assert A(500).log()/2+A(".042") < A("3.16")
    a, mu, C = A(".906"), A("1.086"), A("4.359")
    assert (-k*L/2).exp() > a and 2-A(".48")*(1+a) < mu
    assert A("1.2")*(1+a)**2 > C
    assert (L/A("1.15")-1)*g(L/2) > A(".51")
    # log((L/u-1) exp((u^2-(L/2)^2)/2)) decreases up to u=L/2
    assert (L/2)**2 < 2
    B = C-2+2*mu
    first = 2*(2*B*eta).sqrt()
    assert first*(-z*z/4).exp() > 2*mu and A("1.99")/r.sqrt() < 2
    step = A("1.99")/2500
    base = []
    for i in range(2500):
        x, y = i*step, (i+1)*step
        base.append((first*(-y*y).exp(), A("1.001")*y, 2*mu*g(x), (k*y).exp()))
    tail = 2*mu*(k*k/2).exp()*Q(A("1.99")-k)
    running = A(0)
    worst = A(1)
    for j in range(230):
        u, v = A(j)/200, A(j+1)/200
        value = A(0)
        for pos, dist, neg, wt in base:
            d = pos*(-(z+(dist-u).max(A(0)))**2/4).exp()-neg
            value += d/wt if d > 0 else d*wt
        sample = (f*step*value-tail).min(A(0))
        cost = 2*(2*k*v).exp()*(running/j if j else sample)
        running += sample
        payment = eta*g(z)*(-2*k*v).exp()
        weight = (-2*k*v).exp()
        upper = weight*H(v)+(1-weight)*(1-2*Q(v/2))
        t = (2*r).sqrt()*u
        lower = (weight*H(t)+(1-weight)*(A(".5")-Q(t)))/(k*v).cosh()
        surplus = B*(lower-(eta*g(z)/B).sqrt()).max(A(0))**2
        debit = (C-A("1.2")*(1+a*a+2*a*g(v))).max(A(0))*upper
        margin = cost+payment+surplus-debit
        assert margin > A(".003"), (j,margin)
        worst = worst.min(margin)
    print("Collective area <=", loss, "short margin >=", worst)


def X(length, k=k):
    # Lower sum on the first half, using the endpoint weight.
    n = 4000
    step = length/(2*n)
    return step*sum((-2*k*((i+1)*step)).exp()*(1-Q(i*step)-Q(length-(i+1)*step)-k*k/2)
                    for i in range(n))


def long():
    assert 8*(k*k/2).exp()*Q(4*r.sqrt()-k) < A(".001")
    assert A("1.2")*X(A(5), A(".089")) > A("1.36")
    assert 10*r.sqrt() > A("9.99") and 6*r.sqrt() > A("5.99")
    P = f+k*(k*k/2).exp()*Q(-k)
    assert A(".44") < P < A(".445")
    assert A("3.04")*P-A(".66") < A(".695")
    assert A(".76")*P > A(".33")
    assert (A(".5")-A(".76")*(k*k/2).exp()*Q(-k)) > 0
    assert (A(".5")-(2*k*k).exp()*Q(2*k))/(2*k) > A(".33")
    assert 5*r.sqrt() > A("4.99")
    for i in range(4990, 9000):
        x, y = A(i)/1000, A(i+1)/1000
        surplus = x*(A("1.2")*circle(x, y)-(k*k*y*y/8).exp())
        assert surplus > A("1.39")*(k*y/2).exp(), i
    cut = A("3.04")*P
    assert A(".92")*X(A("4.5")) > cut
    assert A(".80")*X(A(6)) > cut
    assert A(".32")*X(A(3))+A(".80")*X(A("4.5")) > cut
    assert A(".4")*X(A("9.99"))+A(".96")*A(".24") > cut
    assert A(".4")*X(A("5.99"))+A(".96")*A(".24") > A("2.08")*P
    assert A(".2")*X(A(50)) > A("1.52")*P
    assert A(".8")*X(A(50)) > cut
    assert (A("21.00002")*h/(r.sqrt()*(1+r))) < k
    assert A("22.00002")*h/(r.sqrt()*(1+r)) < A(".089")
    assert 50*h/r.sqrt() < A(".5")
    # Cross product of the two ends of the routes.
    s = A(2)/1000
    assert s*sum((i*s)*f*g((i+1)*s)*(-k*(i+1)*s).exp() for i in range(1000)) > A(".24")
    print("Whole-curve and long-route comparisons passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rotations()
    boundary()
    long()
    short()
