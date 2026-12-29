# Second implementation, in Python, of the chord certificate at the top degrees 24, 25, 26, 62 and 99
# (section "The chord between two consecutive orders" of FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md).
#
# Written on 25 December 2026 by a separate agent during the internal second reading of that section. That agent
# did not read flat_top_linear_angular_two_window.gp or its output. This is a second implementation inside the
# project. It is not an independent replay and not an external review.
#
# Traces by products of the tridiagonal matrix with unit vectors, in integers; interpolation at the orders
# 3..k+4 with exact fractions; the sums over k <= 16 with exact fractions; the tails over 17 <= k <= 3000 summed
# term by term in decimals with 60 digits. The tails are therefore not exact here, and the terms beyond k = 3000
# are left out; they are below 10^-900. The exact tails are in the PARI/GP implementations.
#
# Run:  python3 -I flat_top_linear_angular_two_window_chord_second.py
# Recorded output: flat_top_linear_angular_two_window_chord_second_py.txt. The time line differs from run to run.
# Changes from the script as it ran in the second reading: this header only.
from fractions import Fraction as F
from math import isqrt
from decimal import Decimal, getcontext
import sys, time
getcontext().prec = 60
KK = 16

def traces(D, m, K):
    tr = [0]*(K+1)
    low = [0]+[-i*(D*m+3-i) for i in range(1, m+1)]
    for j in range(m+1):
        v = {j: 1}
        for t in range(1, K+1):
            w = {}
            for i, x in v.items():
                # column i of W: contributes to rows i-1 (upper entry 1), i (diag), i+1 (lower entry)
                w[i] = w.get(i, 0) + (2*i-2)*x
                if i-1 >= 0:
                    w[i-1] = w.get(i-1, 0) + x          # W[i-1][i] = 1
                if i+1 <= m:
                    w[i+1] = w.get(i+1, 0) + low[i+1]*x  # W[i+1][i] = -(i+1)(Dm+3-(i+1))
            v = w
            tr[t] += v.get(j, 0)
    return tr

def polymul(a, b):
    r = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for jj, y in enumerate(b):
            r[i+jj] += x*y
    return r

def lagrange(xs, ys):
    n = len(xs)
    res = [F(0)]*n
    for i in range(n):
        num = [F(1)]
        den = F(1)
        for jj in range(n):
            if jj != i:
                num = polymul(num, [F(-xs[jj]), F(1)])
                den *= (xs[i]-xs[jj])
        c = F(ys[i])/den
        for d in range(len(num)):
            res[d] += c*num[d]
    return res  # coefficients, low degree first

def divide_by_m_plus_1(p):
    # synthetic division by (m+1); returns quotient, remainder
    n = len(p)-1
    q = [F(0)]*n
    q[n-1] = p[n]
    for d in range(n-1, 0, -1):
        q[d-1] = p[d] - q[d]
    rem = p[0] - q[0]
    return q, rem

def cert(D, verbose=True):
    m0 = 200
    rho = F(43, 50); rhos = F(849, 1000); R = 1/rho; h = F(14, 93)
    ms = list(range(3, KK+5))        # 3..20 : enough nodes for every k<=16
    T = {m: traces(D, m, KK) for m in ms}
    Tchk = {m: traces(D, m, KK) for m in (1, 2, 27, 200)}
    mu = [F(0)]*(KK+1); eta = [F(0)]*(KK+1)
    for k in range(1, KK+1):
        xs = ms[:k+2]
        p = lagrange(xs, [T[m][k] for m in xs])
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        assert len(p)-1 <= k+1
        for m in Tchk:
            assert sum(c*m**d for d, c in enumerate(p)) == Tchk[m][k], (D, k, m)
        assert sum(c*(-1)**d for d, c in enumerate(p)) == 0
        q, rem = divide_by_m_plus_1(p)
        assert rem == 0
        # check q*(m+1) == p
        assert polymul(q, [F(1), F(1)])[:len(p)] == p
        while len(q) > 1 and q[-1] == 0:
            q.pop()
        assert len(q)-1 <= k
        a = [(-(q[k-jj]) if k-jj < len(q) else F(0))/(k*F(D)**k) for jj in range(k+1)]
        mu[k] = D*sum(abs(a[jj])/F(m0)**jj for jj in range(k+1))
        eta[k] = D*sum(jj*abs(a[jj])/F(m0)**jj for jj in range(1, k+1))
    N = 10**12
    inv = F(N, isqrt(D*N*N))
    ab = F(2, D)+2*inv
    e1b = F(3, D)+F(281, 100)*inv
    epb = 2*F(isqrt((16*D+1)*N*N)+1, 4*N)/D
    f = F(4*D+3, 16*D+1)
    Cm = D*f*epb**2
    Ce = D*e1b*ab+D*f*epb**2/17
    s = [F(0)]*9
    s[1] = sum(mu[1:]); s[2] = sum(mu[k]*R**k for k in range(1, KK+1))
    s[3] = sum(k*k*mu[k] for k in range(1, KK+1)); s[4] = sum(k*mu[k]*R**k for k in range(1, KK+1))
    s[5] = sum(k*mu[k]/rhos**k for k in range(1, KK+1)); s[6] = sum(k*k*mu[k]/rhos**k for k in range(2, KK+1))
    s[7] = sum(k*k*eta[k] for k in range(1, KK+1)); s[8] = sum(k*eta[k]*R**k for k in range(1, KK+1))
    # tails by direct summation in 60-digit decimals, k=17..3000
    dec = lambda x: Decimal(x.numerator)/Decimal(x.denominator)
    y = dec(ab); Rd = dec(R); rsd = dec(rhos); Cmd = dec(Cm); Ced = dec(Ce)
    t = [Decimal(0)]*9
    for k in range(17, 3001):
        muk17 = Cmd*y**(k-2)/17      # as T8: 1/k <= 1/17 in s1, s2
        muk = Cmd*y**(k-2)/k
        etak = Ced*y**(k-2)
        t[1] += muk17; t[2] += muk17*Rd**k; t[3] += k*k*muk; t[4] += k*muk*Rd**k
        t[5] += k*muk/rsd**k; t[6] += k*k*muk/rsd**k; t[7] += k*k*etak; t[8] += k*etak*Rd**k
    sd = [None]+[dec(s[i])+t[i] for i in range(1, 9)]
    Dd = Decimal(D); hd = dec(h); rhod = dec(rho)
    ok13 = (rhos <= rho-(1+R)/(m0+1)) and sd[1]+sd[2] < Dd*hd and sd[4] < Dd and sd[5] < Dd
    sig = sd[3]/(Dd-sd[4])
    kap = (Rd*Rd-1)*sig/(2*hd*rhod)
    v1 = ((1-kap)/2-Decimal(1)/201)*(1-sd[5]/Dd)/(Rd*Rd)
    v2 = max(Decimal(0), sd[6]-(1-Decimal(2)/201)*rhod)/(Dd*rsd**3)
    v3 = (sd[7]+sig*sd[8])/(2*rhod*Dd)
    marg = Decimal(200)/201*(v1-v2)-v3
    if verbose:
        print("D=%d  s1..s8 = %s" % (D, " ".join("%.6f" % x for x in sd[1:])))
        print("D=%d  sigma=%.7f kappa=%.7f v1=%.7f v2=%.7f v3=%.7f margin=%.7f  (13): %s  (1-kappa)/2>1/201: %s" %
              (D, sig, kap, v1, v2, v3, marg, ok13, (1-kap)/2 > Decimal(1)/201))
    return marg

t0 = time.time()
for D in (24, 25, 26, 62, 99):
    cert(D)
print("time %.1f s" % (time.time()-t0))
