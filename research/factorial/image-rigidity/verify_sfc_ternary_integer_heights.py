"""Rule out integer heights after zero or one fixed pair for the three moments of orders 2,3,4."""
from functools import cache
from math import comb

from flint import arb as R, arb_mat, arb_poly, arb_series, ctx, fmpq as Q

from verify_sfc_ternary_near_zeros import (
    BASE, INDICES, coefficients, next_height, pair, require,
)

G1, G2 = 10**7, 5*10**8
N, J, L = 200, 36, 44
KEYS = sorted({(i+j+k, abs(i-j), k) for i, j, k in INDICES})


def box(a, b):
    return R(a).union(R(b))


def weights(prefix):
    return {key: a*(pair(9, 1, *key) if prefix else 1) for key, a in BASE.items()}


def scales(prefix):
    return {(i+j+k, abs(i-j), k): a*380**k for (i, j, k), a in weights(prefix).items()}


def rows(entries, scale):
    w = {(i, j, k): entries[i+j+k, abs(i-j), k]*scale[i+j+k, abs(i-j), k]
         for i, j, k in INDICES}
    c, d = coefficients(w)[2:]
    return [[0]*i+a+[0]*(n-1-i) for a, n in [(c, 4), (d, 3)] for i in range(n)]


def regular(matrix):
    a = arb_mat(matrix)
    if not a.det().contains(0):
        return True
    b = arb_mat([[R(v).mid() for v in row] for row in matrix])
    return not (b.inv()*a).det().contains(0)


def large(scale):
    w = {}
    for m, r, k in KEYS:
        if r == m or k == m == 2:
            value = R(1)
        elif k == m:
            value = box(0, 1)
        else:
            power = Q(r*r, m*m)+Q(k, m)-1
            require(power < 0)
            value = box(0, (R(10)*power*m*Q(34, 35)).exp())
        w[m, r, k] = value
    require(regular(rows(w, scale)))


@cache
def terms(m, r, n):
    """Coefficient of tau^n in log A, as (z exponent, rational) pairs."""
    if n % 2 == 0:
        return [(n//2, -Q(r, m)**n/n)]
    return [((n-1+j)//2, Q(2*comb(n+1, j)*r**(n+1-j), n*(n+1)*m**n)
             * Q.bernoulli(j)) for j in range(0, n, 2)]


@cache
def log_poly(m, r, n):
    c = [Q(0)]*(n+1)
    for j, v in terms(m, r, n):
        c[j] += v
    return arb_poly(c)


@cache
def normalized(m, r, k, n):
    return log_poly(m, r, n)-log_poly(m, m, n)+log_poly(2, 2, n)*Q(k, 2)


def table(z, length):
    return {(m, r, k): arb_poly([0]+[normalized(m, r, k, n)(z)
                                     for n in range(1, length+1)])
            for m, r, k in KEYS}


def entries(t, p, length):
    err = 2*t*(t/17)**length/((length+1)*(1-t/17))
    return {(m, r, k): (p[m, r, k](t)+R(0, (m+r+k)*err)).exp()
            for m, r, k in KEYS}


def cover(a, b, u, v, length, scale, p=None):
    if p is None:
        p = table(box(u, v), length)
    if regular(rows(entries(box(a, b), p, length), scale)):
        return 1
    require(b-a > Q(1, 2**40))
    if b-a < (v-u)/2:
        mid = (u+v)/2
        return cover(a, b, u, mid, length, scale)+cover(a, b, mid, v, length, scale)
    mid = (a+b)/2
    return cover(a, mid, u, v, length, scale, p)+cover(mid, b, u, v, length, scale, p)


def medium(scale):
    bounds = [(Q(1, 2), 1, 10), (1, 2, 12), (2, 4, 16), (4, 8, 32), (8, 10, 50)]
    print("regular boxes", [cover(Q(a), Q(b), Q(0), Q(1, 289), length, scale)
                            for a, b, length in bounds])


class Series:
    """Rectangular truncation modulo (tau^N, z^J) via stride 2J-1."""
    stride = 2*J-1

    def __init__(self, p):
        self.p = p

    def __add__(self, other):
        return Series(self.p+(other.p if isinstance(other, Series) else other))

    __radd__ = __add__

    def __neg__(self):
        return Series(-self.p)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series(self.p*other)
        v = (self.p*other.p).truncate(self.stride*N).coeffs()
        for i in range(J, len(v), self.stride):
            v[i:i+J-1] = [0]*min(len(v)-i, J-1)
        return Series(arb_poly(v))

    __rmul__ = __mul__


def exponential(m, r):
    # tau f' = f * tau (log f)', with coefficients in the truncated z ring.
    p = [None]
    for n in range(1, L+1):
        cs = [Q(0)]*min(J, n+1)
        for j, c in terms(m, r, n):
            if j < J:
                cs[j] += n*c
        p.append(arb_series(cs))
    f = [arb_series([1])]
    for n in range(1, N):
        f.append(sum(p[j]*f[n-j] for j in range(1, min(n, L)+1))/n)
    flat = []
    for a in f:
        require(a.prec >= J)
        flat.extend(a[j] for j in range(J))
        flat.extend([0]*(J-1))
    return Series(arb_poly(flat))


def determinant(matrix):
    @cache
    def minor(cols):
        if not cols:
            return 1
        value = 0
        for i, j in enumerate(cols):
            y = matrix[7-len(cols)][j]
            if isinstance(y, Series):
                co = minor(cols[:i]+cols[i+1:])
                if isinstance(co, Series) or co == 1:
                    value += (-1)**i*(y*co)
            else:
                require(y == 0)
        return value

    return minor(tuple(range(7))).p


def polynomials(data, scale, order):
    p = determinant(rows({(m, r, k): data[m, r] for m, r, k in KEYS}, scale))
    require(all(p[i*Series.stride+j].contains(0) for i in range(order) for j in range(J)))
    return [arb_poly([p[i*Series.stride+j] for i in range(order, N)]) for j in range(J)]


def errors(scale, order, radius, zr, end, cap, target):
    delta = 8*end*(end/17)**L/((L+1)*(1-end/17))
    for m, r, k in KEYS:
        bound = sum(abs(c)*radius**n*zr**j
                    for n in range(1, L+1) for j, c in terms(m, r, n))
        require(scale[m, r, k]*R(bound+delta).exp() < cap)
    size = (432*cap**2)**4*(10368*cap**3)**3
    trunc = 4*size/radius**order*((end/radius)**N+(1/(289*zr))**J)
    require(trunc+17*size*delta/end**order < target)


def strip(t, prefix, cutoff, eta):
    z = box(0, Q(1, 289))

    def tail(x):
        return sum(t[j](x)*z**(j-2) for j in range(2, J))

    def sign(a, b, s, tolerance):
        x = box(a, b)
        value = t[0](x)+z*(t[1](x)+z*tail(x))
        if value*s > tolerance:
            return 1
        require(b-a > Q(1, 10**18))
        mid = (a+b)/2
        return sign(a, mid, s, tolerance)+sign(mid, b, s, tolerance)

    if prefix:
        a, b = Q(66, 10**8), Q(67, 10**8)
        require(1/b > 1400000 and 1/a < 1600000)
    else:
        a, b = Q(115, 1000), Q(119, 1000)
        require(1/b > 8 and 1/a < 9)
    print("signed intervals", sign(Q(0), a, -1, Q(1, 10**28)),
          sign(b, Q(1, 8), 1, Q(1, 10**28)), sign(Q(1, 8), Q(1, 2), 1, 1))
    I = box(a, b)
    d = t[0].derivative()
    require(d(I) > 0 and t[0](R(a)) < 0 < t[0](R(b)))
    for _ in range(152):
        x = (a+b)/2
        value = t[0](R(x))
        if value > 0:
            b = x
        else:
            require(value < 0)
            a = x
    x0 = box(a, b)
    b0 = -t[1](x0)/d(x0)
    alpha, beta = 1/x0, -b0/x0**2
    # In this step z >= 1/cutoff^2. Include the local truncation error twice,
    # first divided by z and then by z^2.
    b = -(t[1](I)+z*tail(I)+R(0, eta*cutoff**2))/d(I)
    c = -(b**2*d.derivative()(I)/2+b*t[1].derivative()(I)
          + tail(I)+R(0, eta*cutoff**4))/d(x0)
    error = (-c+b**2/I)/x0**2
    require(abs(error) < (Q(1, 10**6) if prefix else Q(54, 1000)))
    print("quadratic coefficients", alpha.str(40), beta.str(40))
    return alpha, beta


def inside(g, a, b, q):
    n = g*g
    y = a*n+b
    h = (y+q//2)//q
    return abs(h*q-y)*n <= q


def integer_test(alpha, beta, prefix, cutoff):
    if prefix:
        q = 1 << 128
        a = 508899693314405764975712638651571589925059895
        b = 185902640918886755634474522327898587042
    else:
        q = 1 << 112
        a = 44431681262663920777072687575028427
        b = 2274876291128855309027253331855236
    require(abs(q*alpha-a) < 1 and abs(q*beta-b) < 1)
    require(Q(54, 1000)+Q((cutoff**2+1)*cutoff**2, q) < 1)
    require(inside(17, 8*q, q, q) and not inside(17, 8*q, q//2, q))
    for g in range(17, cutoff):
        if inside(g, a, b, q):
            raise AssertionError(f"possible integer at gap {g}")
    print("no integer candidates for", cutoff-17, "gaps")


def prime_constants():
    # The factorial quotient counts each prime power once on [1,6).
    def mask(t):
        return t-t//2-t//3-t//5+t//30

    require(all(mask(t) >= 0 for t in range(30)))
    require(all(mask(t) == 1 for t in range(1, 6)))
    c = sum(R(d).log()/d for d in (2, 3, 5))-R(30).log()/30
    x = R(8*G1)
    require(6*c/5+5*(1+x.log())*(1+x.log()/R(6).log())/x < Q(111, 100))
    require((R(18)*G1**2).log() < 36 and 210**3 < G1)
    require(R(30*G1).log() > 19 and (1+R(G1).log())/G1 < Q(1, 100))
    require(8*Q(111, 100)+Q(5*36, 210) < 20*Q(499, 1000)-Q(1, 100))

    high = R(3200000)*G2**2
    require(high.root(3) > x and high.root(3) < G2*Q(19, 100))
    require(high.root(4)*high.log() < G2*Q(11, 100))
    require(R(5500000*G2).log() > Q(355, 10))
    require((16+Q(19, 100))*Q(111, 100)+Q(11, 100) < Q(365, 10)*Q(499, 1000)-Q(1, 100))


def controls():
    # Compare every log coefficient with direct sums, and medium-range
    # entries with actual rational factorial ratios on two boundary cases.
    for m, r, k in KEYS:
        g = 17
        for n in range(1, 51):
            exact = Q(sum((-1)**(n+1)*i**n+(i-1)**n for i in range(1, g*r+1)),
                      n*(m*g*g)**n)
            require(exact == sum(c*Q(1, g*g)**j for j, c in terms(m, r, n)))
    for g, h in [(17, 578), (20, 40)]:
        t, z = R(Q(g*g, h)), R(Q(1, g*g))
        w = entries(t, table(z, 50), 50)
        a2 = R(pair(h, g, 2, 0, 0)).sqrt()
        for i, j, k in INDICES:
            m = i+j+k
            exact = a2**k*pair(h, g, i, j, k)/pair(h, g, m, 0, 0)
            require(w[m, abs(i-j), k].overlaps(exact))
    # A singular matrix should never be accepted. Test the direct determinant
    # stage since the midpoint inverse would be undefined on this input.
    require(arb_mat(rows({key: R(1) for key in KEYS}, scales(False))).det().contains(0))


if __name__ == "__main__":
    ctx.prec, ctx.cap = 220, J
    controls()
    prime_constants()
    data = {(m, r): exponential(m, r) for m in (2, 3, 4) for r in range(m+1)}
    for prefix, cutoff in [(False, G1), (True, G2)]:
        print("fixed first pair", prefix)
        print("small brackets", [next_height(weights(prefix), g) for g in range(1, 17)])
        scale = scales(prefix)
        large(scale)
        medium(scale)
        order = 0 if prefix else 10
        errors(scale, order, Q(1), Q(1, 4), Q(1, 2), 120 if prefix else 100, Q(1))
        eta = Q(1, 10**28)
        errors(scale, order, Q(1, 3), Q(1, 4), Q(1, 8), 7 if prefix else 4, eta)
        if prefix:
            eta = Q(1, 10**60)
            errors(scale, order, Q(1, 64), Q(4), Q(1, 10**6), 2, eta)
        t = polynomials(data, scale, order)
        integer_test(*strip(t, prefix, cutoff, eta), prefix, cutoff)
    print("both integer-height certificates passed")
