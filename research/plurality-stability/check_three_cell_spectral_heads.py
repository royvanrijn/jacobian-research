"""Joint spectral restrictions for aligned triples through .92."""

from fractions import Fraction as Q
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_scaled_hermite_chord import simplex_terms

K, MU = Q(49, 50), Q(19, 50)
# sqrt(t) in hundredths, upper triangle in row order, scalar. Scale 10^7.
DATA = (
    (0, 9529461, -347929, -910, 147016, 1306, 22280, 4772),
    (12, 9697494, -596148, 4453, 520956, 19559, 82375, 15291),
    (27, 9765933, -1299400, 28055, 1268660, 103052, 135540, 70396),
    (44, 9658002, -2475083, 104671, 2306694, 201769, 250004, 187809),
    (60, 9321112, -4720011, 387254, 4268529, 36651, 458473, 368037),
    (75, 9625335, -5253667, 888252, 5080624, -488769, 633353, 353280),
    (90, 9978553, -3865599, 726887, 3944749, -419991, 540536, 324006),
    (100, 10194628, -2966603, 604456, 3203503, -353932, 468989, 310239),
    (115, 10437837, -2346006, 515778, 2746498, -303280, 431390, 313560),
    (130, 10666894, -1828125, 440155, 2371461, -256923, 405028, 321074),
    (145, 10883656, -1415551, 379859, 2087209, -216811, 387939, 332231),
    (160, 11094741, -1047629, 322877, 1833091, -176172, 375031, 345070),
    (180, 11369892, -675212, 256431, 1593898, -126979, 367101, 364054),
    (200, 11643336, -315426, 189182, 1347534, -73498, 360113, 383545),
    (225, 11976706, 63998, 130293, 1109052, -13786, 358190, 410407),
    (260, 12446249, 515156, 46812, 821194, 73080, 359720, 447176),
    (300, 12972388, 968669, -29842, 508985, 179921, 371938, 492305),
    (350, 13594391, 1061569, -100786, 387573, 250809, 449670, 559284),
    (400, 14245149, 897747, -128279, 520228, 255926, 569529, 617741),
    (500, 16292439, 818413, -475891, 1188502, 31178, 393702, 513518),
)


def rows():
    for y, *data in DATA:
        a, b, c, d, e, f, u = [enclose(Q(v, 10**7)) for v in data]
        m = arb_mat([[a,b,c], [b,d,e], [c,e,f]])
        positive_pivots(m)
        assert u > 0
        yield enclose(Q(y,100)), m, u


def gram():
    pi = arb.pi()
    knots = list(rows())
    assert DATA[0][0] == 0 and all(i[0] < j[0] for i, j in zip(DATA, DATA[1:]))
    # D(y) = D0 + y D1 + y^2 D2, with three balance shifts.
    alpha = (2*enclose(K)).sqrt()/pi
    beta = 1/(2*pi)
    coeff = [arb_mat([[enclose(Q("-.47")),0,0], [enclose(Q("-.24")),0,0],
                      [enclose(Q(".05")),0,0]]),
             arb_mat([[0,0,0],[0,alpha,0],[0,0,0]]),
             arb_mat([[1,0,0],[0,0,0],[0,0,beta]])]
    g, v = arb_mat(3,3), arb(0)
    for i, (y, m, u) in enumerate(knots):
        moment = [arb(0)]*5
        for j in (i-1, i+1):
            if j < 0:
                continue
            if j == len(knots):
                for k in range(5):
                    moment[k] += (y*y).gamma_upper(arb(k+1)/2)
                continue
            x = knots[j][0]
            lo, hi = (x,y) if i > j else (y,x)
            raw = [(lo*lo).gamma_upper(arb(k+1)/2)-(hi*hi).gamma_upper(arb(k+1)/2)
                   for k in range(6)]
            for k in range(5):
                moment[k] += (x*raw[k]-raw[k+1])/(x-y)
        inv = m.inv()
        for k, a in enumerate(coeff):
            for l, b in enumerate(coeff):
                g += (a*inv*b.transpose())*moment[k+l]
        v += beta**2 * moment[4]/u
    identity = arb_mat([[1,0,0],[0,1,0],[0,0,1]])
    positive_pivots(identity-g)
    assert v < 1
    print("Inverse Gram verified", float(v), flush=True)


def bernstein(n):
    return arb_mat([[enclose(Q(comb(n,j)*i**j*(n-i)**(n-j), n**n))
                     for j in range(n+1)] for i in range(n+1)]).inv()


ORDER = 28


def features():
    # Coordinates are lambda, v. Remove lambda symbolically.
    pi = arb.pi()
    s = arb(3).sqrt()/2
    coeff = []
    for m in (1,2):
        c = arb(3-2*m)/2
        coeff.append([(0,s,c,-s,-c)[1+k%4]*(m*pi)**k/factorial(k)
                      for k in range(2, ORDER+1)])

    def evaluate(x, v):
        z = [-arb(1)/3, (1-3*v)/6, (1+3*v)/6]
        fields = [z]
        linear, common = [], []
        for m, poly in enumerate(coeff,1):
            vals = []
            for t in z:
                val = arb(0)
                for a in reversed(poly):
                    val = val*(x*t)+a
                vals.append(t*t*val)
            avg = sum(vals)/3
            linear.append(-6*s*avg)
            common.append(3*(x*avg)**2)
            fields.append([arb(3-2*m)*m*pi*t/2 + x*(u-avg)
                           for t, u in zip(z, vals, strict=True)])
        quadratic = [sum(a*b for a,b in zip(fields[i],fields[j],strict=True))
                     for i in range(3) for j in range(i,3)]
        return linear + quadratic + [common[1]]

    n, m = 2*ORDER-2, 2*ORDER
    points = [evaluate(arb(i)/n, arb(j)/m) for i in range(n+1) for j in range(m+1)]
    l, r = bernstein(n), bernstein(m).transpose()
    basis = [l*arb_mat(n+1,m+1,list(col))*r for col in zip(*points,strict=True)]
    return basis


def widths():
    pi = arb.pi()
    eps = enclose(Q(1,10**11))
    assert (4*pi/3)**(ORDER+1)/factorial(ORDER+1) < eps
    basis = features()
    for y, m, u in rows():
        assert y <= 5 and u < 1 and all(abs(x)<2 for x in m.entries())
        data = [enclose(K*(1-MU/2))/(pi*pi.sqrt()), y/(4*pi**2)]
        data.extend(-(1 if i == j else 2)*m[i,j] for i in range(3) for j in range(i,3))
        data.append(-u)
        mat = arb_mat(basis[0].nrows(),basis[0].ncols())
        for c, b in zip(data,basis,strict=True):
            mat += b*c
        assert all(x > eps*4000 for x in mat.entries())
    print("Verified width triangle at", len(DATA), "knots")


def rotations():
    weights = [(333086542,9512707), (337212554,16600191), (340356816,25253216),
               (342603449,35422913), (343978504,47123483), (344504033,60410015)]
    v = [Q(".8907"), Q(".9588")]
    columns = [[2*x**n-(2*x*x-1)**n for n in range(1,151)] for x in v]
    t = Q(".34")
    for j in range(140):
        i, k = divmod(j,28)
        a = Q(".9025")+Q(j,8000)
        b = a+Q(1,8000)
        q, r = [Q((27-k)*x+(k+1)*y,28*10**8)
                for x,y in zip(weights[i], weights[i+1], strict=True)]
        assert q > 0 and r > 0
        alpha = min(((n==1)+t*(n==2)+q*x+r*y)/b**n for n,(x,y) in
                    enumerate(zip(*columns,strict=True),1))
        assert 0 < alpha < r*(v[1]/b)**150 and b < v[1]
        assert enclose(alpha)*simplex_terms(enclose(a))[0] > enclose(
            Q(".304")+Q(2,3)*(q+r))
    assert b == Q(".92")
    f, g = 9/(8*arb.pi()), 9/(16*arb.pi()**2)
    assert 3*f*enclose((1-MU)**2)/2 < enclose(Q(".304")-t*Q(".259"))
    low = (enclose(Q(".304"))-enclose(t)*(g+enclose(K)*f))/enclose(1-t*K)
    assert low > enclose(Q(".247"))
    assert g+enclose(K)*(f-low) < enclose(Q(".167"))
    tail = Q(2,3)*b**256/(1-b)
    assert Q(".09")*b*b/(1-b) < Q(".99")
    assert tail < Q(".028")*Q(".000000168")
    assert tail < (1+(1-K)*Q(".9025")-Q(".99"))*Q(".000000168")
    print("Verified 140 rotation duals and spectral tail", float(low))


def two_shell():
    from check_three_cell_d900_joint_moment_0920 import directions
    from check_three_cell_radial_residual_price import laguerre_values

    t = arb(5).log()
    pi = arb.pi()
    p = [[Q(49,120), Q(49,120), Q(22,120)], [Q(1,30), Q(1,30), Q(28,30)]]
    assert all(sum(row)==1 and min(row)>0 for row in p)
    assert all((4*x+y)/5==Q(1,3) for x,y in zip(*p, strict=True))
    delta = [enclose(x-y) for x,y in zip(*p,strict=True)]
    for coeff, lo, hi in zip(directions(), [49,108], [50,109],strict=True):
        lag = laguerre_values(t,len(coeff))
        x = delta[0]*sum(enclose(a)*(lag[j-1]-lag[j]) for j,a in enumerate(coeff,1))/5
        assert lo < 1000*x < hi, x
    w = [(4-t)/5, (1+t)/5]
    s = t.gamma_upper(arb(3)/2)
    first = [pi.sqrt()/2-s,s]
    radial = sum((x*t/5)**2 for x in delta)
    ordinary = aligned = radial
    u1 = arb(0)
    for i in range(3):
        center = [(-r[0]/2-Q(1,6),r[0]/2-Q(1,6),Q(1,3))[i] for r in p]
        ang = [4*pi*enclose(x) for x in center]
        g = [w[j]*(2*pi*enclose(p[j][i])).sin()/(2*pi) for j in range(2)]
        ordinary += sum(sum(g[j]*fn(ang[j]) for j in range(2))**2
                        for fn in (arb.cos,arb.sin))
        aligned += sum(g)**2
        u1 += 2*sum(first[j]*(pi*enclose(p[j][i])).sin()/pi for j in range(2))**2
    g = 9/(16*pi**2)
    assert 33 < 1000*(ordinary-g) < 34 and 38 < 1000*(aligned-g) < 39
    assert u1 < enclose(Q(".164"))
    print("Two shells",float(ordinary-g),float(aligned-g),float(u1))


def windows():
    a, d = Q(".9025"), Q(".92")
    # Discard j > N or k > M in the cumulative expansion.
    err = Q(2,3)/(1-d)*(d**320+((d-a)/(1-a))**17)
    assert err < Q(".00014")*Q(".000000168")
    assert 2*err*a*(1-a) < Q(".0015")*Q(".001")**2
    assert 1+(1-K)*a-Q(".00014") > Q("1.0179")
    print("16 Bernstein tests, absolute remainder below", float(err))


def formal():
    from check_three_cell_d900_joint_moment_0920 import directions

    pi = arb.pi()
    c, e, w, h = map(Q, (".918", ".02", ".55", ".00018"))
    v = w*c
    d = [-e*c, e*(1-c*v), e*c, e*(w-1+c*v), 0, -e*w]

    def change(x):
        return e*x*(x-c)*(1+v*x+w*x*x)*(1-x*x)-h*x**50*(1-x**50)

    def even(j):
        return 3/(4*pi**2)*enclose((1-Q(1,4**j))*Q(2**(2*j-1),j**2*comb(2*j,j)))

    first = 9/(8*pi)
    assert 0 < first-enclose(c*e) < first*enclose(Q(".95"))
    assert min(d[1:5]) >= 0 and even(3) > enclose(e*w) and even(25) > enclose(h)
    assert 0 < d[1] < K*c*e
    assert change(Q(".9025")) < -Q(".00009")
    assert change(Q(".92")) > Q(".000008")
    assert h*Q(".999")**98*25 > e*(1-c)*(1+v+w)
    assert e*c*(1-v) > 25*h
    assert sum(d) == 0
    for i in range(-1024,1024):
        x = arb((2*i+1,-11),(1,-11))
        r = (4-x*x).sqrt()
        base = 3/(2*pi**2)*(1-(1-x*x)/r**2-3*x*(x/2).acos()/r**3)

        def second(n):
            return n*x**(n-2)*(n*(1-x*x)-1) if n > 1 else -x

        low = sum(enclose(a)*second(n) for n,a in enumerate(d,1))
        assert base+low-enclose(h)*(second(50)-second(100)) > 0

    # FMP5 moments, with the FMP4 bound evaluated at A=0.
    f = arb_mat([[enclose(a) for a in row] for row in directions()])
    b = arb_mat([[enclose(Q(v,10000)) for v in row]
                 for row in ((247,98,-345),(0,200,-200))])
    s = arb_mat([[row[0]] for row in f.tolist()])
    proj = (f*f.transpose()).solve(s)
    radial = sum(x**2 for x in (proj.transpose()*b).entries()).sqrt()
    radial += ((1-(s.transpose()*proj)[0,0])/6).sqrt()
    assert radial**2 > enclose(Q(".0117")) > enclose(d[1])
    print("Formal spectrum passes selective tests", float(change(Q(".92"))))


def shared_antipodal():
    from check_three_cell_d900_joint_moment_0920 import directions

    rows = directions()
    assert len(rows[0]) == len(rows[1]) == 64
    tails = [[sum(row[i:]) for i in range(64)] for row in rows]
    gram = arb_mat([[enclose(sum(x*y/j for j,(x,y) in
                        enumerate(zip(u,v,strict=True),1))) for v in tails] for u in tails])
    positive_pivots(gram)
    cross = arb_mat([[enclose(row[0])] for row in tails])
    lam = gram.solve(cross)
    rho = 1-(cross.transpose()*lam)[0,0]
    b = arb_mat([[enclose(Q(v,10000)) for v in row]
                 for row in ((247,98,-345),(0,200,-200))])
    m = sum(x**2 for x in (lam.transpose()*b).entries()).sqrt()
    assert 568 < 1000*lam[0,0] < 569 and 720 < 1000*lam[1,0] < 721
    assert 0 < rho < enclose(Q(".0166")) and m < enclose(Q(".0419"))
    pi = arb.pi()
    c = 3/(2*pi**2)
    scale = c/(c-rho)
    assert scale < enclose(Q("1.123"))
    assert scale*m*m < enclose(Q(".002"))
    assert scale*(m+(rho/6).sqrt())**2 < enclose(Q(".0101"))
    a = enclose(Q(".003"))
    mass = a*(1-a.log())
    err = (arb(3)/8).sqrt()*mass
    cap = scale*(m+(rho*3*mass/8).sqrt())**2+3*err/(2*pi)+err**2
    assert cap < enclose(Q(".0095")) < enclose(Q(".02")*(1-Q(".55")*Q(".918")**2))
    print("Shared antipodal bounds",float(scale*m*m),float(cap))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 384
    gram()
    widths()
    rotations()
    two_shell()
    windows()
    formal()
    shared_antipodal()
