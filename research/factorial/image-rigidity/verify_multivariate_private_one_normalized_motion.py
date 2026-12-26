"""Bounds in MULTIVARIATE_PRIVATE_ONE_NORMALIZED_MOTION.md, python-flint 0.9.0."""
from argparse import ArgumentParser

from flint import arb, ctx


def require(value):
    if not value:
        raise ArithmeticError("failed inequality or inconclusive enclosure")


def sections():
    # The finite chord check is in verify_multivariate_private_one_root_flow.py.
    d = arb
    pi = d.pi()
    require(d("2.3")**2 - 1 < d("2.08")**2)
    require(d("2.08")/(1-1/(16*d("1.35"))) < d("2.2"))
    r = 2*pi/d("2.2")
    require((1+r/2+2*pi**2/r)*(-r).exp() < 1)
    require((1+d(".27")**2).sqrt()+1/d(40) < 4*d(".27"))
    require((1-d(".27")*d("2.08"))/d("1.29") > d(".33"))
    require(d("3.2")/d(".33")*(d(257)/256).sqrt() *
            (1+d(".27")**2).sqrt()*d(".001").exp() < d("10.2"))
    require(d(".26")*(d("10.2")/16+1/(256*d(".27"))) < d(".17"))
    require(1/d(".996")*(1-(-d(".996")*d("1.64")).exp()) +
            d(".17")*d(".18").exp()*(-d(".996")*d("1.64")).exp() < 1)
    require((1+d(".17")**2)/2 + d("1.64")**2/512 +
            d("1.64")**3/(3*(256-d("1.64"))) < d(".54"))
    require(d("1.64")*d(".54")*(d(".17")+d(".54")/256).exp() < d("1.1"))
    require(d("1.1")/(1-2*d("1.1")/(256*d(".36"))) < d("1.15"))
    require(d(".36")*d(1).exp() < 1)
    require(d(".25").sin() > d(".247"))
    require((d("1.15")/d(".36")+d(".26")*d("2.15"))/256
            < d(".24")*d(".36")*d(".247"))
    require((d("1.15")/d(".75")+d(".26")*d("2.15"))/16
            < d(".24")*d(".75")*d(".98")*d("1.35"))


def box(top, bottom, step, count):
    K = 32
    R, T = arb("2.1"), arb("2.4")
    B = top/(1-top)
    b = B*step/count
    g = 1/(1+bottom/(1+top/14)*(step-1)/count)
    radius = arb("1.016")
    require((B/(1-B)/14).exp() < radius)
    C = radius*g
    d = [arb(min(j, 14))/14 for j in range(K+1)]
    require(K*R < (K-1)*T and (K+1)/(arb(K)-1) < T)

    def resolvent(y, r):
        a = [0]*(K+1)
        require(b*(1+r) < 1)
        a[K] = y[K]/(1-b*(1+r))
        for j in reversed(range(K)):
            a[j] = (y[j]+b*a[j+1])/(1-b*d[j])
        return a

    def multiple(s, r):
        # Eliminate a[j] = M[j]*y[j] + P[j] + Q[j]*a[0].
        M, P, Q = [[arb(0)]*(K+1) for _ in range(3)]
        require(b*(1+r) < 1)
        M[K] = 1/(1-b*(1+r))
        margin = r-C*M[K]
        require(margin > 0)
        s[K] += 2*s[K+1]/margin
        for j in reversed(range(1, K)):
            den = 1-b*d[j]-b*C*M[j+1]
            require(den > 0)
            M[j] = 1/den
            P[j] = b*M[j]*(P[j+1]+M[j+1]*s[j+1])
            Q[j] = b*M[j]*(Q[j+1]+M[j+1]*C*(j > 1))
        require(b*Q[1] < 1)
        a0 = b*(M[1]*s[1]+P[1])/(1-b*Q[1])
        y = [arb(0), s[1]]
        for j in range(1, K):
            a = M[j]*y[j]+P[j]+Q[j]*a0
            y.append(s[j+1]+C*(a+a0*(j > 1)))
        a = resolvent(y, r)
        require(y[K]*r > s[K+1]+C*(a[K]+a[0]))
        return y, a

    def norm(y, r):
        z = [arb(0)]+[y[j+1]/(j+1) for j in range(1, K)]+[y[K]*r/(K+1)]
        return resolvent(z, r)

    def mark(y):
        return [j*v for j, v in enumerate(y)]

    Y, A = multiple([arb(0)]+[arb(1)]*(K+1), R)
    su = [arb(0), arb(0)]+[g*(A[j]+A[0]*(j > 1)) for j in range(1, K+1)]
    Yu, _ = multiple(su, R)
    WA = [v+q*z for v, q, z in zip(A[1:]+[A[K]*R], d, A)]
    J = [b*B*(u/(1-b)+v)+b*w for u, v, w in
         zip(A, resolvent(WA, R), resolvent(mark(A), T))]
    sh = [arb(0), arb(0)]+[
        (j*(j-1)//2)*(1+C*A[0])+C*(J[j]+J[0]) for j in range(1, K+1)]
    Yh, _ = multiple(sh, T)
    Z = norm(Y, R)
    v = B/(1-b)+B*Z[1]-B
    vu = B*norm(Yu, R)[1]
    vh = (B**2/(1-b)**2+B*norm(Yh, T)[1]+B**2*resolvent(Z, R)[1]
          +B*b*resolvent(mark(Z), T)[1])
    return v, vu, vh


def verify(extra):
    ctx.prec = 160+extra
    sections()
    count = 64
    for top, bottom in [(arb(13)/100, arb(0)), (arb(3)/20, arb(13)/100)]:
        rows = [box(top, bottom, j, count) for j in range(1, count+1)]
        v, vu, vh = [sum(col)/count for col in zip(*rows)]
        U = arb("1.016")
        cost = v.exp()*((U*vu).exp()-1)/U
        require(cost < arb(".24") and vh*(1+U*cost) < arb(".245"))
        print("Integrated bounds", top, cost, vh*(1+U*cost))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    require(args.extra_bits >= 0)
    verify(args.extra_bits)
