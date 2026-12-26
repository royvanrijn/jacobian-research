"""Positive functional comparison for one private unit (python-flint 0.9.0)."""
from argparse import ArgumentParser

from flint import arb, ctx

from verify_multivariate_private_one_root_flow import require, sections


def inv(d):
    require(d > 0)
    return 1/d


def sums(y):
    out = []
    b = arb(0)
    for x in y:
        b += x
        out.append(b)
    return out


class Bound:
    """Truncated positive resolvent. Last entry begins the prescribed tail."""

    def __init__(self, H, p, u, J, c, uniform):
        self.H, self.p, self.u, self.J = H, p, u, J
        self.C = u*(1-p)
        self.d = [(j*H).min(c) for j in range(J)] + [c]
        self.r, self.R = (arb("1.5"), arb("1.6")) if uniform else (arb(1), arb(1))
        self.uniform = uniform
        self.di = [inv(1-p*x) for x in self.d]

    def res(self, y, r):
        a = [0]*len(y)
        a[-1] = y[-1]*inv(1-self.p*(self.d[-1]+r))
        for j in reversed(range(self.J)):
            a[j] = (y[j]+self.p*a[j+1])*self.di[j]
        return a

    def solve(self, f, r, end=0):
        J, p, H, C = self.J, self.p, self.H, self.C
        # For finite comparisons, the last entry is the boundary.
        L = J if self.uniform else J-1
        M, P, Q = [[arb(0)]*(L+1) for _ in range(3)]
        M[L] = inv(1-p*(self.d[L]+r))
        Q[L] = M[L]**2*p*end
        if self.uniform:
            margin = r-C*M[L]-H*r/(r-1)
            f[L] += 2000*(f[L+1]+1)*inv(margin)
        for j in reversed(range(L)):
            v = inv(1-p*self.d[j]-p*C*M[j+1])
            P[j] = p*(P[j+1]+H*M[j+1])*v
            M[j] = v+P[j]
            Q[j] = p*(Q[j+1]+M[j+1]*f[j+1])*v
        y = [f[0]]
        b = arb(0)
        for j in range(L):
            a = M[j]*y[j]+P[j]*b+Q[j]
            b += y[j]
            y.append(f[j+1]+C*a+H*b)
            require(y[j+1] > y[j])
        if self.uniform:
            pref = (b+y[L]).max(y[L]*r/(r-1))
            require(r*y[L] > f[L+1]+C*M[L]*y[L]+H*pref)
        else:
            y.append(y[-1]+end)
        return y

    def majorant(self, T):
        f = [arb(1)]+[(1-self.u).max(0)+arb("1e-8")]*(self.J+1)
        def trial(end):
            y = self.solve(f[:], self.r, end)
            return y, 1+self.u*self.p*self.res(y, self.r)[0]
        y, cap = trial(0)
        if not self.uniform and not (y[-1] > T*cap):
            y, cap = trial(2*T*cap)
        require(y[-1] > T*cap)
        return y, cap

    def changes(self, y, mark, T2):
        J, p, r, R = self.J, self.p, self.r, self.R
        a = self.res(y, r)
        wa = [v+d*w for v, d, w in zip(a[1:]+[r*a[-1]], self.d, a)]
        ma = [j*v for j, v in enumerate(a)]
        require(not self.uniform or R*J > r*(J+1))
        da = [mark*x+p*(v/3+w) for x, v, w in
              zip(a, self.res(wa, r), self.res(ma, R))]
        b = sums(y)
        if self.uniform:
            b[-1] = b[-1].max(y[-1]*r/(r-1))
        zu = self.solve([arb(0)]+[(1-p)*x for x in a], R)
        zh = self.solve([arb(0)]+[v+self.C*w for v, w in zip(b, da)], R,
                        0 if self.uniform else T2)
        require(zh[-1] > T2)
        return zu, zh

    def velocity(self, y, zu, zh, xs, t, n):
        J, H = (self.J if self.uniform else n), self.H
        vs = [arb(0), arb(0)]
        sy, su, sh = map(sums, (y, zu, zh))
        wy, wu, wh = sy, su, sh
        if not self.uniform:
            def weighted(z):
                out = [z[0]]
                for j in range(1, J+1):
                    out.append(z[j]+(1-arb(j)/(J+1))*out[-1])
                return out
            wy, wu, wh = map(weighted, (y, zu, zh))
        for x in xs:
            B = x/(1-x)
            a, b = B, arb(1)
            u1 = u2 = h1 = h2 = arb(0)
            mesh = B**2
            for j in range(1, J+1):
                b *= x/(1-x*((1+t*j)*H).min(1))
                u1 += a*zu[j]/(j+1)
                u2 += b*wu[j]/(j+1)
                h1 += a*zh[j]/(j+1)
                h2 += b*wh[j]/(j+1)
                mesh += a*(B*(j+t*j*(j+1)/2)*wy[j]+arb(j*(2*j+1))/6*sy[j])/(j+1)
                a *= t*B
                b *= t
            vs[0] += u1.max(u2)
            vs[1] += h1.max(h2)+mesh
            if self.uniform:
                # Geometric bound starting with the first omitted term.
                v = self.R*inv(1-t*B*self.R)
                w = self.r*(J+2)**2/(J+1)**2
                vs[0] += a*v*zu[J]
                vs[1] += a*(v*zh[J]+w*inv(1-t*B*w)*(B+1)*(J+1)**2*y[J])
        return vs


def boundary(n, K, low, q, uniform):
    if uniform:
        c = K*n/(n+1)
        D = 1/(1-c)-q/(1-q/n)
        l = ((1-c)/(low*(1-q/n))).log()+D/(2*n)
        rate = (c*c-l.max(0)**2/D)/2
        require(D > 0 and (rate+K*arb("1.5").log())*n > 3)
        return (n+1)/low*(c/2-rate*n-rate.min(0)-(n*K-36)*arb("1.5").log()).exp()

    def tail(m):
        d = arb(1)
        for i in range(1, K):
            d *= (m-i)/arb(m)
        total = arb(0)
        for i in range(1, m-K+1):
            d *= (m-K-i+1)/(low*(m-q*i))
            total += i*d
        return total/(m*low)
    return tail(n).max(tail(n+1))


def box(n, t, uniform, S):
    H = arb(1)/n
    xs = [arb(1)/4, S-arb(1)/4]
    Bs = [x/(1-x) for x in xs]
    B = sum(Bs)
    U, low = (B*H).exp(), arb(".525" if uniform else (".65" if n < 21 else ".57"))
    g = arb(1)
    for x in xs:
        g *= 1-t*x/(1-(1-t+H)*x)
    p = 1-g
    mark = t*sum(v*v for v in Bs)
    if uniform:
        c = arb(".27")
        J = K = 36
        require(n*c > J)
        d = c
    else:
        J, K = n+1, (36*n+99)//100
        d = (K-1)*H
    T = boundary(n, c if uniform else K, low, t*B, uniform)
    A = Bound(H, p, low, J, arb(1), uniform)
    F = Bound(H, p, U, K, d, uniform)
    y0, _ = A.majorant(arb(0))
    y1, cap = F.majorant(T)
    y = [v.max(w) for v, w in zip(y0, y1+[y1[-1]]*(J-K))]
    vel = []
    for model, yy, T2 in [(A, y, arb(0)), (F, y1, 2*T*cap*n*(n+1))]:
        zu, zh = model.changes(yy, mark, T2)
        if not uniform:
            yy, zu, zh = [z+[z[-1]]*(n+1-len(z)) for z in (yy, zu, zh)]
        vel.append(model.velocity(yy, zu, zh, xs, t, n))
    return U*vel[0][0].max(vel[1][0]), vel[0][1].max(vel[1][1])


def motion(n, steps, uniform, S):
    L = M = arb(0)
    for k in range(1, steps+1):
        a, b = box(n, arb(k)/steps, uniform, S)
        L += a/steps
        M += L.exp()*b/steps
    require(L < 1)
    return L.sin(), M

def scalar():
    """Constants in the unbounded initial comparison."""
    a = arb
    x, r = a("1.55"), a(".90")
    require(3*x+a(27)/96+a(3)/16+a("2.08").atan() < 2*a.pi())
    require(r*(a("4.5")-a(81)/(24*256))-x*x/2-x**3/(48*r)
            > (a("2.6")*(9+x*x).sqrt()/(a(".71")*r)).log())
    q = a("2.06")
    for low, radius in [("1.55", ".9"), ("1.6", ".8875"), ("1.8", ".8625"),
                        ("2.2", ".8125"), ("3", ".6875"), ("5", ".27")]:
        x, r = a(low), a(radius)
        l = (a("2.6")*q*x/(a(".71")*r)).log()
        require(l > 1 and q*q > 2+2*(1-r)/(3*r)+2*l/(x*x))
        require(l+a("1.6") < a("2.7")*x)
    b, w = a("1.81"), a(".375")
    f = (1+w*w).sqrt()
    require(q*q < 1+b*b and f/3+a(".0175") < w)
    require((1-w*b)/a("1.29") > a(".247"))
    require((1-w*w-a(".29")*f*f)/(1-a(".29")**2) > a(".247"))
    e = a("2.7")/a(".247")*f*(a(257)/256).sqrt()
    require(e/16**3 < a(".003") and e*a(".003").exp() < a("11.75"))
    require(a(100)*f*a(".002").exp() < a("11.75")*16)
    require(a("1.004")*(a("1.004")*a("11.75")/48+a("1.75")/256) < a(".26"))
    d, y = a("1.75"), a(".26")
    require((1-(-a(".996")*d).exp())/a(".996")
            + y*(a(".27")-a(".996")*d).exp() < 1)
    require((1+y*y)/2+d*d/514+d**3/(3*(257-d)) < a(".56"))
    require(d*a(".56")*(y+a(".56")/257).exp() < a("1.29"))
    require(a("1.29")/(1-a("1.29")*2/(256*a(".36"))) < a("1.36"))
    for radius, theta, frac, sine in [(".36", a.pi()/2, ".52", a(".479")),
                                       (".5", a(".5"), ".67", a(".247")),
                                       (".75", a(".25"), ".67", a(".98")*a("1.54")/16)]:
        r, k = a(radius), a(frac)
        ratio = (1+r)/(2*r.sqrt()*(theta/2).cos())
        require(k*k*(1+ratio*ratio) < 1)
        require(128*(1-a(".34")/k)*r*sine > a("1.34")*a("1.36")/r+a("1.8"))
    require(a(".5").sin() > a(".479") and a(".25").sin() > a(".247"))
    require(a("1.55")**2*256 > a("1.54")**2*257)


def identities():
    """Check the shifted recurrence coefficientwise and discrete summation."""
    from fractions import Fraction
    from math import prod
    for m in (3, 8, 14, 15):
        h = Fraction(1, m)
        t = Fraction(2, 3)
        slots = []
        for a, b in ((4, 5), (37, 35), (202, 204)):
            d = b-a
            s = 1 if d > 0 else -1
            for i in (range(1, d+1) if d > 0 else range(-d)):
                slots.append((s, abs(d)/(a+s*i*h)))
        p = 1
        accum = 0
        for k in range(m+1):
            w = k*h
            def P(j, z):
                return prod(z-i*h for i in range(j))
            for j in range(m+1):
                left = p*(w-1-h)*P(j+1, w)
                right = 0 if not k else previous*(w-h-1)*P(j, w-h)
                require(left == right)
            c = sum(b/(1+s*t*b) for s, b in slots)
            result = -c*w
            for j in range(1, m):
                coeff = sum((-s*t)**(j-1)*prod(b/(1+s*t*b*i*h)
                            for i in range(1, j+1)) for s, b in slots)
                result += coeff*P(j+1, w)/(j+1)
            require(result == accum)
            accum += h*(sum(b*w/(1+s*t*b*w) for s, b in slots)-c)
            previous = p*prod(((1+s*t*b*w)/(1+s*t*b))**s for s, b in slots)
            p = m*previous/(k+1)

def initial(extra):
    lower = sections(14, extra)
    count = 0
    for n in range(14, 256):
        upper = sections(n+1, extra)
        shift = arb("3.1")/(n*(n+1))
        def data(roots):
            return [(abs(z).log(), a) for z, a in roots]
        right = data(upper)
        for x, a in data(lower):
            for y, b in right:
                c = abs(a-b)
                require(c > ((x-y)**2+c*c).sqrt()/2+shift)
                count += 1
        lower = upper
    require(count == (255*256*257-13*14*15)//3)
    print("Finite initial comparisons passed", count, flush=True)


def verify(extra):
    ctx.prec = 160+extra
    identities()
    scalar()
    for n in range(14, 161):
        uniform = n == 160
        k, m = motion(n, 32, uniform, arb(".30"))
        require((3*k < 1 and m < arb("1.75")) if uniform
                else (2*k < 1 and m < arb("3.1")))
    print("Motion checks passed through 159 and uniformly from 160", flush=True)
    initial(extra)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--extra-bits", type=int, default=0)
    verify(parser.parse_args().extra_bits)
