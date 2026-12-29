"""Checks for FLAT_TOP_LINEAR_ANGULAR_TERM_LARGE_ORDERS.md.

Run:  python3 flat_top_linear_angular_large_orders.py > flat_top_linear_angular_large_orders.txt

The script tests identities and constants of the note. It is not part of a
proof. Parts A, B and F, the orders printed at the end of part H, the first
three tests of part I and the last test of part J use exact arithmetic. Part
K uses rational arithmetic with truncated series and rounding at 90 digits.
The other parts use double precision. Needs Python 3 and numpy.
"""
from fractions import Fraction as Fr
from math import comb, factorial, sqrt, log, exp
import cmath
import numpy as np

FAIL = 0


def report(name, ok, text=''):
    global FAIL
    if not ok:
        FAIL += 1
    print('%s: %s%s' % (name, 'ok' if ok else 'FAILED', ('; ' + text) if text else ''))


def poch(q, k):
    r = Fr(1)
    for i in range(k):
        r *= (q + i)
    return r


# ---------------------------------------------------------------- A
def H_coeffs(n, D, m):
    N = m + n - 1
    q = (D - 1) * m + n
    return [comb(N, N - i) * poch(q, N - i) for i in range(N + 1)]


def charpoly_J(n, D, m):
    N = m + n - 1
    sig = D * m + 2 * n - 1
    prev, cur = [Fr(0)], [Fr(1)]
    for k in range(N):
        a = 2 * k + 1 - sig
        b2 = -k * (sig - k)
        nxt = [Fr(0)] * (len(cur) + 1)
        for i, v in enumerate(cur):
            nxt[i + 1] += v
            nxt[i] -= a * v
        for i, v in enumerate(prev):
            nxt[i] -= b2 * v
        prev, cur = cur, nxt
    return cur


cases = 0
ok = True
for n in (2, 3, 4, 5):
    for D in (Fr(2), Fr(3), Fr(7), Fr(7, 2), Fr(50)):
        for m in range(1, 8):
            cases += 1
            ok = ok and H_coeffs(n, D, m) == charpoly_J(n, D, m)
report('A det(c-J_m)=H_m(c), exact', ok, '%d cases' % cases)


# ---------------------------------------------------------------- B
def traces_W(n, D, m, kmax):
    """exact traces of W_m^k for k<=kmax; similar matrix with 1 below and w_j above the diagonal"""
    N = m + n - 1
    sig = D * m + 2 * n - 1
    dg = [Fr(2 * (j - n + 1)) for j in range(N)]
    up = [Fr(-(j + 1)) * (sig - (j + 1)) for j in range(N - 1)]
    out = [Fr(0)] * kmax
    for s in range(N):
        v = [Fr(0)] * N
        v[s] = Fr(1)
        for k in range(kmax):
            nv = [dg[j] * v[j] for j in range(N)]
            for j in range(N - 1):
                nv[j] += up[j] * v[j + 1]
                nv[j + 1] += v[j]
            v = nv
            out[k] += v[s]
    return out


def lagrange(xs, ys, x):
    tot = Fr(0)
    for i, xi in enumerate(xs):
        t = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                t *= Fr(x - xj, xi - xj)
        tot += t
    return tot


KMAX = 7
cases = 0
ok = True
for n in (2, 3, 5):
    for D in (Fr(7), Fr(1600)):
        ms = list(range(1, KMAX + 7))
        tr = {m: traces_W(n, D, m, KMAX) for m in ms}
        for k in range(1, KMAX + 1):
            xs = ms[:k + 1]
            ys = [tr[m][k - 1] / (m + n - 1) for m in xs]
            for m in ms[k + 1:]:
                cases += 1
                ok = ok and lagrange(xs, ys, m) == tr[m][k - 1] / (m + n - 1)
report('B tr W_m^k = N_m pi_k(m) with deg pi_k <= k, exact', ok, '%d values outside the interpolation' % cases)


# ---------------------------------------------------------------- C
def tri(n, D, m):
    """diagonal and off-diagonal entries of A_m"""
    N = m + n - 1
    sig = D * m + 2 * n - 1
    d = np.array([2.0 * (j - n + 1) for j in range(N)]) / (m * D)
    b = np.array([sqrt((j + 1) * (sig - (j + 1))) for j in range(N - 1)]) * 1j / (m * D)
    return d, b


def dense(d, b):
    return np.diag(d).astype(complex) + np.diag(b, 1) + np.diag(b, -1)


def norm_traces(d, b, kmax):
    """tr A^k / N for k<=kmax, by products with all unit vectors"""
    N = len(d)
    P = np.eye(N, dtype=complex)
    out = []
    for k in range(kmax):
        Q = d[:, None] * P
        Q[1:, :] += b[:, None] * P[:-1, :]
        Q[:-1, :] += b[:, None] * P[1:, :]
        P = Q
        out.append(np.trace(P).real / N)
    return out


def logabsdet(M):
    return np.linalg.slogdet(M)[1]


rng = np.random.default_rng(20261225)
worst = 0.0
for (n, D, m) in ((2, 40.0, 12), (4, 60.0, 25), (6, 200.0, 40)):
    N = m + n - 1
    d0, b0 = tri(n, D, m)
    d1, b1 = tri(n, D, m + 1)
    A0, A1 = dense(d0, b0), dense(d1, b1)
    I0, I1 = np.eye(N), np.eye(N + 1)
    al0, al1 = norm_traces(d0, b0, 300), norm_traces(d1, b1, 300)
    for _ in range(5):
        z = complex(rng.uniform(0.7, 1.4), rng.uniform(-0.8, 0.8))
        zp = 1 + (z - 1) * m / (m + 1)
        lhs = (logabsdet(zp * I1 - A1) - logabsdet(I1 - A1)) - (logabsdet(z * I0 - A0) - logabsdet(I0 - A0))
        w = 1 / z
        u = (1 - w) / (m + 1)
        t = log(abs(z))
        th = abs(1 - w)
        S1 = S2 = S3 = S4 = 0
        for k in range(1, 301):
            a1, a0 = al1[k - 1], al0[k - 1]
            S1 += a1 * ((1 - w ** k) / k - (1 - w) * w ** k)
            S2 += a1 * w ** k
            S3 += (a1 - a0) / k * (1 - w ** k)
            S4 += (N + 1) * a1 / k * w ** k * ((1 - u) ** (-k) - 1 - k * u)
        E1 = (exp(-2 * t) - 1 + 2 * t) / 2
        E3 = (N + 1) * (cmath.log(1 - u) + u).real
        # (6): theta^2/2 - (right side without the lambda term) must equal -(lhs), since lhs = lambda_{m+1}-lambda_m at a root
        rhs = E1 - (n - 1) / (m + 1) * (1 - w).real + E3 + S1.real - (n - 1) / (m + 1) * ((1 - w) * S2).real \
            + N * S3.real - S4.real
        worst = max(worst, abs(th * th / 2 - rhs + lhs))
report('C identity (6) at 15 points z, floating point', worst < 1e-12, 'largest defect %.1e' % worst)

# ---------------------------------------------------------------- D
ok = True
lines = []
for (n, D, m) in ((2, 6400.0, 400), (3, 6400.0, 900), (5, 6400.0, 2500), (3, 1.0e6, 900)):
    eps = 4 / sqrt(D)
    d0, b0 = tri(n, D, m)
    d1, b1 = tri(n, D, m + 1)
    rowbound = max(np.max(np.abs(d0)) + 2 * np.max(np.abs(b0)), np.max(np.abs(d1)) + 2 * np.max(np.abs(b1)))
    al0, al1 = norm_traces(d0, b0, 10), norm_traces(d1, b1, 10)
    ra = rg = 0.0
    for k in range(1, 11):
        Mk = max(4 * k * k, n)
        ra = max(ra, abs(al0[k - 1]) / eps ** k, abs(al1[k - 1]) / eps ** k)
        if m >= Mk:
            rg = max(rg, abs(al1[k - 1] - al0[k - 1]) / (8 / 3 * k * k * Mk * eps ** k / (m * (m + 1))))
    ok = ok and rowbound <= eps and ra <= 1 and rg <= 1
    lines.append('(n,D,m)=(%d,%g,%d): norm bound/eps %.3f, largest |alpha_k|/eps^k %.3f, largest |gamma_k|/bound %.5f'
                 % (n, D, m, rowbound / eps, ra, rg))
d0, b0 = tri(2, 6400.0, 400)
true_norm = np.linalg.norm(dense(d0, b0), 2)
lines.append('(n,D,m)=(2,6400,400): norm of A_m by singular values / eps %.3f' % (true_norm / (4 / sqrt(6400.0))))
report('D norm, traces and consecutive orders for k<=10, floating point', ok and true_norm <= 0.05)
for s in lines:
    print('   ' + s)

# ---------------------------------------------------------------- E
eps = 1 / 20
x = 1 / 18
umax = 19 / (9 * 401)
c = {}
quot = max(((n - 2) * log(40 * n * n) + 1.03) / (n * n) for n in range(3, 100001))
eta = 3 * quot / 80 + eps / (1 - x)
c[1] = 9 / 4 * eta ** 2
c[2] = 3 / 320
c[3] = 1.005 / (2 * 401 * (1 - umax))
c[4] = eps * (2 - x) / (2 * (1 - x) ** 2)
c[5] = c[2] * x / (1 - x)
s4 = (1 + 11 * x + 11 * x * x + x ** 3) / (1 - x) ** 5
s2 = (1 + x) / (1 - x) ** 3
xp = x / (1 - umax)
c[7] = 1.005 / 401 / (1 - umax) ** 2 * xp * (2 - xp) / (2 * (1 - xp) ** 2)
c[8] = 7 / 3 * (3 / 80) ** 2 / 9
print('E terms that do not depend on the constant C: ' + ', '.join('c%d=%.6f' % (i, c[i]) for i in (1, 2, 3, 4, 5, 7, 8)))
print('   largest quotient for lambda_m/N %.4f, eta %.4f; sums of k^4 x^(k-1) and k^2 x^(k-1) at x=1/18: %.4f, %.4f'
      % (quot, eta, s4, s2))
for (CM, name, floor_R, limit, lim6a, lim6b) in ((8, 'the elementary inequality, C=8', 600, 0.32, 0.198, 0.029),
                                                 (1, 'the inequality of Markov, C=1', 0, 0.11, 0.0142, 1e-9)):
    radius = lambda n: max(40 * n * n, floor_R)
    # term 6 for k<=K: (N/(m+1)) (theta/m) (8C/3) eps (4C s4 + s2 n), with theta/m <= 3 theta^2/(2R)
    c6a = max(1.005 * 3 / (2 * radius(n)) * 8 * CM / 3 * eps * (4 * CM * s4 + s2 * n) for n in range(2, 100001))
    # term 6 for k>K: N theta 2 eps x^K/(1-x), with theta <= 3 m theta^2/(2R), N <= 1.005*1.0025 m, K > sqrt(m/(4C))-1
    c6b = 1.005 * 1.0025 * 3 / (2 * radius(2)) * 2 * eps / (1 - x) \
        * max(m * m * 18.0 ** (1 - sqrt(m / (4 * CM))) for m in range(400, 200001))
    total = sum(c.values()) + c6a + c6b
    report('E the eight constants with ' + name + ', floating point',
           total < limit and c6a <= lim6a and c6b <= lim6b and eta <= 0.1 and quot <= 1.25,
           'term 6 for k<=K %.6f, for k>K %.1e, sum of the eight %.4f' % (c6a, c6b, total))
ok = all(0.322 * (100 * n * n + 1) > 1.03 + (n - 2) * log(1.82 * 100 * n * n) for n in range(2, 100001))
ok = ok and log(1.38) >= 0.322 and log(14 / 5) <= 1.03 and 58 / 63 * 1.5 >= 1.38 and 5 / 3 * 63 / 58 <= 1.82
report('E the inequality of the lemma on the annulus at m=100n^2 for 2<=n<=10^5, floating point', ok)

# ---------------------------------------------------------------- F
PRIME = (1 << 61) - 1


def P_mod(n, D, m):
    N = m + n - 1
    q = (D - 1) * m + n
    co = []
    pk = 1
    for k in range(m + 1):
        co.append(comb(N, k) % PRIME * pk % PRIME)
        pk = pk * ((q + k) % PRIME) % PRIME
    return co  # coefficients from the top degree down


def poly_rem(a, b):
    a = a[:]
    inv = pow(b[0], PRIME - 2, PRIME)
    while len(a) >= len(b):
        f = a[0] * inv % PRIME
        if f:
            for i in range(len(b)):
                a[i] = (a[i] - f * b[i]) % PRIME
        a.pop(0)
    while a and a[0] == 0:
        a.pop(0)
    return a


def gcd_degree(a, b):
    while b:
        a, b = b, poly_rem(a, b)
    return len(a) - 1


ok = True
lines = []
for (n, D, m) in ((3, 6400, 900), (3, 6401, 901), (4, 6400, 1600), (5, 7000, 2500)):
    a, b = P_mod(n, D, m + 1), P_mod(n, D, m)
    g = gcd_degree(a, b)
    ok = ok and g == 0 and a[0] == 1 and b[0] == 1
    lines.append('(n,D,m)=(%d,%d,%d): degree of gcd(P_m,P_(m+1)) modulo 2^61-1 is %d' % (n, D, m, g))
report('F coprime at four triples with D>=6400 and m>=100n^2, exact modulo a prime', ok)
for s in lines:
    print('   ' + s)


# ---------------------------------------------------------------- G
def M_fun(n, D, m, h):
    tot = 0
    u = 1.0
    for k in range(0, min(m, 150) + 1):
        tot += u * h ** k / factorial(k + n - 1)
        u *= (1 - k / m) / (1 + (n - 1 - k) / (D * m))
    return tot


def I_fun(n, h, order=0):
    tot = 0
    for k in range(order, 160):
        f = 1
        for i in range(order):
            f *= (k - i)
        tot += f * h ** (k - order) / factorial(k + n - 1)
    return tot


def A_fun(n, D, h):
    return -(1 - 1 / D) * h * h * I_fun(n, h, 2) / 2 - (n - 1) / D * h * I_fun(n, h, 1)


ok = True
lines = []
for (n, D) in ((2, 5.0), (3, 2.0), (3, 40.0), (5, 7.5)):
    h = complex(1.3, 2.1)
    m = 20000
    e1 = abs(m * (M_fun(n, D, m, h) - I_fun(n, h)) - A_fun(n, D, h))
    z0 = complex(2.0 + n, 7.0)
    for _ in range(60):
        z0 = z0 - I_fun(n, z0) / I_fun(n, z0, 1)
    formula = (n * (D - 3) + 2 - (D - 1) * z0) / (2 * D * factorial(n - 2))
    e2 = abs(A_fun(n, D, z0) - formula)
    ok = ok and e1 < 1e-3 and e2 < 1e-10 and abs(I_fun(n, z0)) < 1e-12 and abs(z0.imag) > 1
    lines.append('(n,D)=(%d,%g): |m(M_m-I)-A_D| at m=20000: %.1e; zero of I at %.6f%+.6fi; |A_D(zero)-formula| %.1e'
                 % (n, D, e1, z0.real, z0.imag, e2))
report('G the first correction and its value at a zero of I, floating point', ok)
for s in lines:
    print('   ' + s)

# ---------------------------------------------------------------- H
# the two cases of the proposition on a bounded disc
worst_id = 0.0
least_re = 10.0
worst_a1 = 0.0
least_a0 = 10.0
pts = 0
for (n, D, R) in ((2, 2.0, 3.0), (2, 9.5, 12.0), (3, 2.0, 8.0), (3, 40.0, 20.0), (4, 6.0, 15.0), (6, 100.0, 25.0)):
    kap = 1 / factorial(n - 2)
    dl = 1 / D
    for _ in range(400):
        rad = R * sqrt(rng.uniform(0, 1))
        ang = rng.uniform(0, 2 * np.pi)
        h = complex(rad * np.cos(ang), rad * np.sin(ang))
        if pts % 2:
            h = complex(h.real, rng.uniform(-1, 1))
            if abs(h) > R:
                h = complex(-sqrt(R * R - h.imag ** 2), h.imag)
        pts += 1
        Ih = I_fun(n, h)
        a0 = -kap * ((1 - dl) * (h - n) + 2 * (n - 1) * dl) / 2
        a1 = -(1 - dl) / 2 * (h + (h - n) * (h - n + 1)) - (n - 1) * dl * (h - n + 1)
        scale = max(1.0, abs(a0), abs(a1 * Ih))
        worst_id = max(worst_id, abs(A_fun(n, D, h) - a0 - a1 * Ih) / scale)
        worst_a1 = max(worst_a1, abs(a1) / (R + 2 * n) ** 2)
        if abs(h.imag) <= 1:
            least_re = min(least_re, Ih.real / (2 * kap / (5 * (R + 2 * n))))
        else:
            least_a0 = min(least_a0, abs(a0) / (kap / 4))
report('H A_D=a_0+a_1 I and the bounds of the two cases at %d points, floating point' % pts,
       worst_id < 1e-7 and worst_a1 <= 1 and least_re >= 1 and least_a0 >= 1,
       'defect %.1e, |a_1|/(R+2n)^2 <= %.3f, Re I/bound >= %.3f, |a_0|/bound >= %.3f'
       % (worst_id, worst_a1, least_re, least_a0))
# the order of the proposition for small cases, exact up to the truncation of the series
for (n, R) in ((2, 1), (2, 10), (3, 10), (3, 600), (4, 640)):
    tot = Fr(0)
    term = Fr(1, factorial(n - 1))
    k = 0
    while True:
        add = (n + k) ** 10 * term
        tot += add
        k += 1
        term = term * R / (k + n - 1)
        if k > 2 * R + 60 and add * 10 ** 30 < tot:
            break
    m1 = 48 * factorial(n - 2) * 384 * tot
    digits = len(str(m1.numerator // m1.denominator))
    print('   (n,R)=(%d,%d): the order 48 (n-2)! C(n,R) of the proposition has %d digits' % (n, R, digits))


# ---------------------------------------------------------------- I
# the section on the disc through the determinants: exact identities
ok = True
cases = 0
for n in range(2, 9):
    for D in (Fr(2), Fr(7, 2), Fr(6400)):
        dl = 1 / D
        hD = (n * (D - 3) + 2) / (D - 1)
        for h in (Fr(3, 7), Fr(-5, 2), Fr(11)):
            X = (1 - dl) * h * h / 2 - (n - 1) * (1 - 2 * dl) * h
            lhs = Fr(0)
            for i in range(n - 1):
                eta_i = sum((n - l) - (2 * n - 1 - l) * dl for l in range(1, i + 1))
                ok = ok and eta_i == -(1 - dl) / 2 * i * (i - 1) + (n - 1) * (1 - 2 * dl) * i
                lhs += (X + eta_i) * h ** i / factorial(i)
            cases += 1
            ok = ok and lhs == (D - 1) / (2 * D * factorial(n - 2)) * h ** (n - 1) * (h - hD)
report('I identity (13), exact', ok, '%d cases' % cases)

ok = True
cases = 0
for n in (2, 3, 5, 8):
    for D in (Fr(1), Fr(2), Fr(7, 2), Fr(6400)):
        for m in (1, 2, 5, 9):
            N = m + n - 1
            q = (D - 1) * m + n
            b = [comb(N, m - i) * poch(q, m - i) for i in range(m + 1)]
            for i in range(m):
                cases += 1
                ok = ok and b[i] / b[i + 1] == Fr(n + i) * (D * m + n - 1 - i) / (m - i) and b[i] / b[i + 1] >= n * D
report('I quotients of the coefficients of P_m are at least nD, exact', ok, '%d quotients' % cases)


def inverse_traces_J(n, D, m):
    """exact tr J^-1 and tr J^-2, for the similar matrix with 1 below and -j(sigma-j) above the diagonal"""
    N = m + n - 1
    sig = D * m + 2 * n - 1
    A = [[Fr(0)] * N for _ in range(N)]
    for j in range(N):
        A[j][j] = Fr(2 * j + 1) - sig
        if j:
            A[j][j - 1] = Fr(1)
            A[j - 1][j] = -Fr(j) * (sig - j)
    inv = [[Fr(int(i == j)) for j in range(N)] for i in range(N)]
    for col in range(N):
        piv = next(r for r in range(col, N) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        inv[col], inv[piv] = inv[piv], inv[col]
        f = A[col][col]
        A[col] = [v / f for v in A[col]]
        inv[col] = [v / f for v in inv[col]]
        for r in range(N):
            if r != col and A[r][col] != 0:
                g = A[r][col]
                A[r] = [a - g * bb for a, bb in zip(A[r], A[col])]
                inv[r] = [a - g * bb for a, bb in zip(inv[r], inv[col])]
    t1 = sum(inv[i][i] for i in range(N))
    t2 = sum(inv[i][j] * inv[j][i] for i in range(N) for j in range(N))
    return t1, t2


ok = True
cases = 0
for n in (2, 3, 5):
    for D in (Fr(2), Fr(7, 2), Fr(6400)):
        for m in range(1, 7):
            N = m + n - 1
            sig = D * m + 2 * n - 1
            q = (D - 1) * m + n
            t1, t2 = inverse_traces_J(n, D, m)
            cases += 1
            ok = ok and t1 == -N / (sig - 1) and t2 == N * (q - 1) / ((sig - 1) ** 2 * (sig - 2))
report('I traces of the inverse and of its square, exact', ok, '%d cases' % cases)


def poly_through(xs, ys):
    """coefficients, lowest first, of the polynomial through the points, exact"""
    co = [Fr(0)] * len(xs)
    for i, xi in enumerate(xs):
        num = [Fr(1)]
        den = Fr(1)
        for j, xj in enumerate(xs):
            if j != i:
                num = [Fr(0)] + num
                for a in range(len(num) - 1):
                    num[a] -= xj * num[a + 1]
                den *= (xi - xj)
        for a, v in enumerate(num):
            co[a] += ys[i] * v / den
    return co


# the three sum rules, from the exact trace polynomials pi_k for k<=9: Q_k(0) and Q_k'(0) are the two top
# coefficients of pi_k divided by D^k; the remainders are compared with the bounds (9) for k>=10
ok = True
lines = []
KQ = 9
for (n, D) in ((2, Fr(6400)), (3, Fr(6400)), (4, Fr(10 ** 5))):
    eps = 4 / sqrt(float(D))
    ms = list(range(1, KQ + 2))
    tr = {m: traces_W(n, D, m, KQ) for m in ms}
    s0 = s1 = sd = Fr(0)
    for k in range(1, KQ + 1):
        xs = ms[:k + 1]
        co = poly_through(xs, [tr[m][k - 1] / (m + n - 1) for m in xs])
        q0, qd = co[k] / D ** k, co[k - 1] / D ** k
        ok = ok and abs(q0) <= eps ** k
        s0 += q0
        s1 += k * q0
        sd += qd
    t0 = sum(4 / 3 * eps ** k for k in range(KQ + 1, 200))
    t1 = sum(4 / 3 * k * eps ** k for k in range(KQ + 1, 200))
    td = sum(64 / 3 * k * k * max(32 * k * k, n) * eps ** k for k in range(KQ + 1, 200))
    r0, r1, rd = abs(float(s0)), abs(float(s1 + 1 / D)), abs(float(sd + 2 * (n - 1) / D))
    ok = ok and r0 <= t0 and r1 <= t1 and rd <= td
    lines.append('(n,D)=(%d,%d): |sum Q_k(0)| %.1e, |sum k Q_k(0)+1/D| %.1e, |sum Q_k\'(0)+2(n-1)/D| %.1e over k<=9; '
                 'bounds for the remainders %.1e, %.1e, %.1e' % (n, D, r0, r1, rd, t0, t1, td))
report('I the three sum rules from the exact trace polynomials for k<=9, exact up to the remainders', ok)
for s in lines:
    print('   ' + s)

ok = True
lines = []
for (n, D, m) in ((2, 6400.0, 400), (3, 6400.0, 900), (5, 6400.0, 2500)):
    d0, b0 = tri(n, D, m)
    al = norm_traces(d0, b0, 40)
    sig = D * m + 2 * n - 1
    q = (D - 1) * m + n
    s0 = sum(al)
    s1 = sum((k + 1) * a for k, a in enumerate(al))
    f0 = -2 * (n - 1) / (D * m + 2 * n - 2)
    f1 = (m * D) ** 2 * (q - 1) / ((sig - 1) ** 2 * (sig - 2)) - m * D / (sig - 1)
    ok = ok and abs(s0 - f0) < 1e-12 and abs(s1 - f1) < 1e-12
    lines.append('(n,D,m)=(%d,%g,%d): sum alpha_k %.3e, formula %.3e; sum k alpha_k %.6e, formula %.6e, -1/D %.6e'
                 % (n, D, m, s0, f0, s1, f1, -1 / D))
report('I the two sums of the normalized traces against their closed forms, floating point', ok)
for s in lines:
    print('   ' + s)

least = 1e9
for (n, D, m) in ((2, 6400.0, 60), (3, 6400.0, 60), (5, 50.0, 80), (4, 2.0, 40), (7, 9.5, 50), (3, 1.0, 30)):
    co = []
    u = 1.0
    for k in range(m + 1):
        co.append(u / factorial(k + n - 1) * float(m) ** k)
        u *= (1 - k / m) / (1 + (n - 1 - k) / (D * m))
    r = np.roots(co[::-1]) * m
    least = min(least, min(abs(r)) / n)
report('I least |h|/n over the roots of P_m at six triples, floating point', least >= 1, 'least quotient %.3f' % least)

# ---------------------------------------------------------------- J
# the constants of the lemma to the second order and of the theorem in the disc
om = 100 / 99
nu = 1.001
rho = om / 20
Sg = [sum(k ** p * rho ** k for k in range(1, 400)) for p in range(9)]
lim = {0: 0.0532, 1: 0.0561, 2: 0.0620, 3: 0.0749, 4: 0.1037, 5: 0.1713, 6: 0.3404, 8: 2.1377}
ok = all(Sg[p] <= lim[p] for p in lim)
S = lim
# first bound, coefficients of t and t^2; the coefficient of t is written as const + lin*n
a = 64 / 3 * nu * om
ok = ok and a * 32 * S[4] <= 71.6 and a * S[2] + 4 / 3 * om * S[0] <= 1.42 and 2 / 3 * nu * om ** 2 * (S[1] + S[0]) <= 0.075
ok = ok and om <= 1.011 and nu / 2 * om ** 2 <= 0.511
ok = ok and 71.6 - 1.011 <= 72 and 1.42 + 1.011 <= 2.5 and 0.075 + 0.511 <= 0.6
# second bound
p1 = 1024 / 3 * nu * om
ok = ok and p1 * 1024 * S[8] <= 755600 and p1 * 64 * S[6] <= 7530 and p1 * S[4] <= 36
p2 = 128 / 3 * om
ok = ok and p2 * 32 * S[4] <= 143.1 and p2 * S[2] <= 2.68
p2b = 128 / 3 / 2 * nu * om ** 2
ok = ok and p2b * 32 * (S[5] + S[4]) <= 191.8 and p2b * (S[3] + S[2]) <= 2.99
ok = ok and 4 / 3 * om ** 2 * (S[1] + S[0]) <= 0.149 and 4 / 9 * nu * om ** 3 * (S[2] + 3 * S[1] + 2 * S[0]) <= 0.155
ok = ok and om ** 2 <= 1.021 and 2 / 3 * nu * om ** 3 <= 0.688
ok = ok and 0.155 + 0.688 <= 0.85
ok = ok and 191.8 - 0.149 - 1.021 <= 191 and 2.99 + 0.149 + 1.021 <= 4.2
ok = ok and 755600 - 143.1 <= 755500 and 7530 + 143.1 - 2.68 <= 7680 and 36 + 2.68 <= 39
tail = 18 + sqrt(1e6 / 32) * log(rho) / log(10)
ok = ok and tail < -200 and 3 / 1e6 + log(rho) / (2 * sqrt(32e6)) < 0
report('J the sums and the constants of the two bounds of the lemma, floating point', ok,
       'sums ' + ', '.join('%.5f' % Sg[p] for p in sorted(lim)) + '; log10 of m^3 rho^sqrt(m/32) at m=10^6: %.1f' % tail)


def B1(n, t):
    return 0.6 * t * t + (72 + 2.5 * n) * t


def B2(n, t):
    return t ** 3 + (200 + 5 * n) * t * t + (8e5 + 8000 * n + 40 * n * n) * t


def m0(n):
    return 2e6 * n + 100 * n ** 4


ok = log(2) - 0.27 >= 0.42 and 1 / (2 + sqrt(3)) <= 0.27 and 6399 / 12800 >= 0.4999
worst = 0.0
for n in range(2, 20001):
    Rn = max(40 * n * n, 600)
    mm = m0(n)
    ok = ok and Rn <= mm / 1000 and (B1(n, n + 1) + n * n) / 0.42 < mm
    ok = ok and 4.1 * n * n + 76 * n + 73 >= B1(n, n + 1) + n * n
    poly = 1.0003 * (n + 1) * (44.1 * n ** 3 + 48.3 * n * n + 9244 * n + 840400)
    ok = ok and poly < mm
    for i in range(13):
        t = n * (Rn / n) ** (i / 12)
        ok = ok and B2(n, t) / mm <= t * t
        ok = ok and B2(n, t) / (t * t) <= 40 * n * n + 45 * n + 8800 + 8e5 / n
        rhs = n * (n + 1) / (2 * 0.4999 * t * t) * (1.01 * n * n * (1.5 * t * t + n * n / 2) + 1.01 * (1.04 * B2(n, t) + n ** 3))
        ok = ok and rhs <= poly
        worst = max(worst, rhs / mm)
report('J the inequalities of the two cases of the theorem for 2<=n<=20000, floating point', ok,
       'largest quotient of the bound for m by m_0(n): %.4f' % worst)

ok = True
cases = 0
for n in (2, 3, 4, 6, 9):
    for D in (Fr(6400), Fr(max(6400, 2 * n)) + Fr(1, 3), Fr(10 ** 9)):
        m = int(m0(n))
        dl = 1 / D
        th0 = th1 = Fr(1)
        for i in range(1, n - 1):
            th0 *= D * (m + n - i) / (D * m + 2 * n - 1 - i)
            th1 *= D * (m + 1 + n - i) / (D * (m + 1) + 2 * n - 1 - i)
            eta_i = -(1 - dl) / 2 * i * (i - 1) + (n - 1) * (1 - 2 * dl) * i
            psi = m * (m + 1) * (1 - th1 / th0)
            cases += 1
            ok = ok and 0 <= eta_i - psi <= Fr(n ** 3, m) and 1 <= th0 <= 1 + Fr(101 * n * n, 100 * m) and 0 <= eta_i <= Fr(n * n, 2)
report('J the numbers psi_i, eta_i and Theta_i at the order m_0(n), exact', ok, '%d cases' % cases)


# ---------------------------------------------------------------- K
# the lemma to the second order at orders from 10^6 on, with rational arithmetic
def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cdiv(x, y):
    d = y[0] * y[0] + y[1] * y[1]
    return ((x[0] * y[0] + x[1] * y[1]) / d, (x[1] * y[0] - x[0] * y[1]) / d)


def cround(x, digits=90):
    s = 10 ** digits
    return (Fr(round(x[0] * s), s), Fr(round(x[1] * s), s))


def V_series(n, D, m, h, terms):
    """sum of Theta_j(m) h^j/j! for j<=terms; with D=None the series of the exponential function"""
    term = (Fr(1), Fr(0))
    tot = term
    for j in range(1, terms + 1):
        f = Fr(1, j) if D is None else Fr(D * (m + n - j), j * (D * m + 2 * n - 1 - j))
        term = cmul(term, h)
        term = cround((term[0] * f, term[1] * f), 140)
        tot = (tot[0] + term[0], tot[1] + term[1])
    return tot


def clog1p(x, terms):
    tot = (Fr(0), Fr(0))
    p = (Fr(1), Fr(0))
    for j in range(1, terms + 1):
        p = cround(cmul(p, x))
        sgn = Fr((-1) ** (j + 1), j)
        tot = (tot[0] + sgn * p[0], tot[1] + sgn * p[1])
    return tot


def cabs(x):
    return sqrt(float(x[0]) ** 2 + float(x[1]) ** 2)


w1 = w2 = w3 = 0.0
pts = 0
for n in (2, 3, 5):
    for D in (6400, 10 ** 6):
        dl = Fr(1, D)
        for m in (10 ** 6, int(m0(n))):
            for h in ((Fr(3), Fr(7)), (Fr(-4), Fr(2)), (Fr(n), Fr(3, 2)), (Fr(1, 2), Fr(11)), (Fr(25), Fr(3)),
                      (Fr(0), Fr(40)), (Fr(-30), Fr(10))):
                t = cabs(h)
                terms = int(80 + 7 * t)
                V0 = V_series(n, D, m, h, terms)
                V1 = V_series(n, D, m + 1, h, terms)
                EX = V_series(n, None, m, h, terms)
                dlt = clog1p(cround(cdiv((V1[0] - V0[0], V1[1] - V0[1]), V0)), 6)
                h2 = cmul(h, h)
                X = ((1 - dl) * h2[0] / 2 - (n - 1) * (1 - 2 * dl) * h[0], (1 - dl) * h2[1] / 2 - (n - 1) * (1 - 2 * dl) * h[1])
                val = (m * (m + 1) * dlt[0] - X[0], m * (m + 1) * dlt[1] - X[1])
                lmh = clog1p(cround(cdiv((V0[0] - EX[0], V0[1] - EX[1]), EX)), 16)
                pts += 1
                w1 = max(w1, m * cabs(val) / B2(n, t))
                w2 = max(w2, m * cabs(val) / (t ** 3 + n * t * t + n * n * t))
                w3 = max(w3, m * cabs(lmh) / B1(n, t))
report('K the two bounds of the lemma to the second order at %d points with m>=10^6, rational arithmetic' % pts,
       w1 <= 1 and w3 <= 1,
       'm|m(m+1)Delta-X_D|/B_2 <= %.2e, the same against t^3+nt^2+n^2t <= %.3f, m|l_m-h|/B_1 <= %.4f' % (w1, w2, w3))


# ---------------------------------------------------------------- L
# at roots of P_m: the order m+1 against the main term of (13), an illustration below the order of the theorem
def V_and_tau(n, D, m, h):
    N = m + n - 1
    term = 1.0 + 0j
    V = term
    tau = term
    for j in range(1, N + 1):
        term = term * h / j * (D * (m + n - j)) / (D * m + 2 * n - 1 - j)
        V += term
        if j <= n - 2:
            tau += term
        if j > 60 and abs(term) < 1e-18 * abs(V):
            break
    return V, tau


lines = []
worst = 0.0
for (n, D, m) in ((3, 6400.0, 3000), (4, 6400.0, 3000), (5, 6400.0, 3000)):
    kap = 1 / factorial(n - 2)
    hD = (n * (D - 3) + 2) / (D - 1)
    found = []
    for k in range(1, 4):
        h = complex(log(2 * np.pi * k) * (n - 1) * 0.8, 2 * np.pi * k + 1.0 * n)
        good = True
        for _ in range(60):
            V, tau = V_and_tau(n, D, m, h)
            e = 1e-6 * (1 + abs(h))
            V2, tau2 = V_and_tau(n, D, m, h + e)
            dv = ((V2 - tau2) - (V - tau)) / e
            if dv == 0:
                good = False
                break
            step = (V - tau) / dv
            h = h - step
            if abs(step) < 1e-13 * (1 + abs(h)):
                break
        V, tau = V_and_tau(n, D, m, h)
        if good and abs(V - tau) < 1e-9 * abs(tau) and all(abs(h - g) > 1e-6 for g in found):
            found.append(h)
            V1, tau1 = V_and_tau(n, D, m + 1, h)
            main = kap * h ** (n - 1) * (D - 1) * (h - hD) / (2 * D)
            quo = m * (m + 1) * (V1 - tau1) / main
            worst = max(worst, abs(quo - 1))
            lines.append('(n,D,m)=(%d,%g,%d): root of P_m at h=%.4f%+.4fi; m(m+1)(V-tau)_(m+1)(h) / right side of (13) = %.4f%+.4fi'
                         % (n, D, m, h.real, h.imag, quo.real, quo.imag))
report('L the order m+1 at %d roots of P_m with m=3000, floating point' % len(lines), len(lines) >= 6 and worst < 0.05,
       'largest distance of the quotient from 1: %.4f' % worst)
for s in lines:
    print('   ' + s)

print('failures: %d' % FAIL)
