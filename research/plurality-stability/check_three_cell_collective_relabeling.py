"""Directed checks for collective finite relabeling, CF1–CF4."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 144
    A, pi = arb, arb.pi()
    H, r = A(".008"), A(".9999")
    a, s, k = A(".14"), A(".28"), A(".091")
    g, c = A(".3658"), A(".6001")
    f = 1/(2*pi).sqrt()

    def phi(z):
        return f*(-z*z/2).exp()

    def tail(z):
        return (1-(z/A(2).sqrt()).erf())/2

    assert 1-H*H > r*r
    assert 3/(2*pi*r) < A(".478") and 1/(2*pi*r) < A(".16")
    assert (3*(A("1.5")-(-A(".431")**2/(1+r)).exp())/(2*pi*r)
            < A(".30"))
    assert tail(A(".431")) < A(1)/3
    assert 2*phi(A(1)) < A(".484")
    assert phi(A(".418")) < g
    assert tail(A(".418")) > A(1)/3+A(".20")*H+A(".061")*A(".20")**2
    assert A(".09")/r < k
    assert (A(".09")+a*H**2/r)**2/(2*(1+r)**2)+H**2*a*a/(4*r) < A(".00105")
    u = (A(5).sqrt()-1)/2
    assert (u+1)*phi(u)+u*phi(1+u) < c
    assert 1-(-a).exp() > A(".9")*a

    def G(j):
        return (-(s*j)**2/2).exp()/(k*s*j/2).cosh()

    scale = (-a*a/2-A(".00105")).exp()*a/3
    one = A(1)

    def cost(h, delta):
        eps = A(".061")*delta**2
        t = A(".242")*s+2*eps/s
        # Maximal perimeter at the vertices of two polygons.
        per = (4*g*g+t*t).sqrt()+(g*g+t*t).sqrt()+(g*g+4*t*t).sqrt()
        for p, q in [(0, 0), (g, g/2), (g/2, g), (g, g)]:
            for j in range(3):
                x = [A(p), A(q)-p, -A(q)]
                y = [t, -t, A(0)]
                # Include one edge for each difference of adjacent indices.
                total = A(0)
                for i in range(3):
                    z = x[i]-x[i-1]
                    w = y[(i+j) % 3]-y[(i+j-1) % 3]
                    total += (z*z+w*w).sqrt()
                assert total < per+A("1e-30")
        price = A(".08")*h+A(".12")*h*4*A(".24")*h/(pi*A(".9")*A(".52")*a)

        def upper(length, beta):
            m = (length+A("1e-30"))/(2*pi)
            assert m < c
            return (k*a).cosh()/a*(
                2*(eps+beta+2*a*m/3+(c-m)*a*a/4)+A(".478")*h
                + k*(A(".20")*h*4*a/(3*pi)+g*a*a/pi))

        big = upper(per, price)
        assert upper(A("1.04")+4*t, A(".2")*h) < big
        return big

    def chain(n, wrap):
        m = n//2
        total = one
        for j in range(1, m):
            loss = (1-(-k*s*j).exp())/(2*(1-(-k*s*m).exp()))
            total += 2*(G(j)-loss*(G(j)-wrap*G(j+1)))
        return scale*total

    rows = [
        (".008", ".05", 56, 20, ".90"),
        (".008", ".10", 84, 20, ".90"),
        (".008", ".12", 132, 24, "1.08"),
        (".004", ".15", 58, 18, ".81"),
        (".002", ".15", 40, 16, ".72"),
        (".0004", ".20", 58, 18, ".81"),
    ]
    for h, delta, n, m, radius in rows:
        bound = cost(A(h), A(delta))
        line, ring = chain(n, 0), chain(m, 1)
        assert line > bound and ring > bound
        assert A(radius)*(pi/m).sin() > a
        if (h, delta) == (".008", ".10"):
            assert bound < A(".391107") and line > A(".391437") and ring > A(".391260")
        print(h, delta, "cost, line, ring", *(z.str(9) for z in (bound, line, ring)))

    def fork(degree, n, delta):
        target = cost(H, A(delta))/scale
        residual = 1+degree*sum(G(i) for i in range(1, n+1))-target
        for i in range(1, n+1):
            val = G(i)-target+sum(G(i-j)+(degree-1)*G(i+j)
                                  for j in range(1, n+1))
            assert val > 0 or val < 0
            residual += degree*val*((-1 if val > 0 else 1)*k*s*i).exp()
        base = residual
        if degree == 3:
            for i in range(1, n+1):
                for j in range(1, n+1):
                    q = 6*(i*i+j*j)+(i-j)**2
                    if q < 4*(i+j)**2:
                        residual += 6*(-k*s*(i+j)/2).exp()*(
                            (-s*s*q/8).exp()-(-s*s*(i+j)**2/2).exp())
            assert A("-5.72") < base < A("-5.71") and residual > 1
        else:
            assert residual > A("1.58")
        assert residual > 0
        print("arms", degree, "steps", n, "base, final",
              base.str(8), residual.str(8))

    fork(3, 6, ".12")
    fork(4, 3, ".12")


if __name__ == "__main__":
    verify()
