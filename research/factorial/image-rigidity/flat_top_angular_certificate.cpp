// Interval proof in FLAT_TOP_ALL_DIMENSIONS.md. Run from flat_top_all_dimensions.py.
// All endpoints are signed integers in units of 2^(-50). Compile as C++20
// so signed right shifts round toward minus infinity.
#include <algorithm>
#ifdef NDEBUG
#error Assertions are required
#endif
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

using I = int64_t;
using Wide = __int128;
constexpr int bits = 50;
constexpr I U = I(1) << bits;
struct Split {};
I check(Wide x) {
    if (x > 2048 * U || x < -2048 * U)
        throw Split{};
    return I(x);
}
struct A {
    I l, h;
    A(int x = 0) : l(check(Wide(x) * U)), h(l) {}
    A(I a, I b) : l(check(a)), h(check(b)) { assert(l <= h); }
    I absmax() const { return max(-l, h); }
};
A operator+(A a, A b) { return {a.l + b.l, a.h + b.h}; }
A operator-(A a, A b) { return {a.l - b.h, a.h - b.l}; }
A operator-(A a) { return {-a.h, -a.l}; }
A operator*(A a, A b) {
    Wide l = Wide(a.l) * b.l, h = Wide(a.h) * b.h, u = Wide(a.h) * b.l, v = Wide(a.l) * b.h;
    return {check(min(min(l, h), min(u, v)) >> bits),
            check((max(max(l, h), max(u, v)) + U - 1) >> bits)};
}
A inv(A a) {
    assert(a.l > 0);
    return {check(Wide(U) * U / a.h), check((Wide(U) * U + a.l - 1) / a.l)};
}
A operator/(A a, A b) { return a * inv(b); }
A frac(int a, int b) {
    assert(a >= 0 && b > 0);
    return {I(Wide(a) * U / b), I((Wide(a) * U + b - 1) / b)};
}
A lo(A a) { return {a.l, a.l}; }
A hi(A a) { return {a.h, a.h}; }
A band(A a, A b) { return {a.l, b.h}; }
A pos(A a) { return {max(I(0), a.l), max(I(0), a.h)}; }
A sq(A a) { return pos(a * a); }
A ab(A a) { return {a.absmax(), a.absmax()}; }
using Poly = vector<A>;
int N;
Poly mul(const Poly &a, const Poly &b) {
    Poly c(N + 1);
    for (int i = 0; i <= N; i++)
        for (int j = 0; j <= N - i; j++)
            c[i + j] = c[i + j] + a[i] * b[j];
    return c;
}
struct Range {
    int r, m, power, rho;
}; // Minimum r and m, Taylor degree and radius in hundredths.
constexpr Range rows[] = {{5, 256, 600, 105}, {6, 128, 200, 115}, {7, 64, 140, 123},
                          {9, 50, 94, 140},   {12, 32, 68, 160},  {16, 11, 60, 170},
                          {32, 11, 40, 230},  {64, 11, 32, 300}};

// F and h/m of the unit shift. z is W A'/(M R A).
// Use direct coefficient comparison through degree ten. Subsequently
// keep the four outer terms at either end of the square separate,
// and substitute up to ten rows backwards to reduce interval growth.
struct Pair {
    Poly F, H;
};
Pair series(A R, A t, A l, A u) {
    A p = 1 + R * t, k = l * p, v = R * l * t, a = R * u;
    Poly mid(N + 1), T(N + 1), z(N + 1), f(N + 1), c(N + 1), g(N + 1), h(N + 1);
    f[0] = 1;
    for (int i = 1; i <= N; i++) {
        A one = k - a - v * (i - 1), two = R * (k + l - v * (i - 2));
        if (i <= 10) {
            z[i] = (i == 1 ? u : i == 2 ? l : 0) + one * z[i - 1] - k * R * c[i - 1];
            if (i >= 2)
                z[i] = z[i] - two * z[i - 2] + k * R * R * c[i - 2];
        } else {
            T[i] = -k * R * (mid[i - 1] - R * mid[i - 2]);
            A coeff[17] = {};
            coeff[0] = 1;
            int stop = min(10, i - 10);
            for (int j = 0; j < stop; j++) {
                z[i] = z[i] + coeff[j] * T[i - j];
                coeff[j + 1] = coeff[j + 1] + coeff[j] * (k - a - v * (i - j - 1));
                coeff[j + 2] = coeff[j + 2] - coeff[j] * R * (k + l - v * (i - j - 2));
                for (int d = 1; d <= 4; d++) {
                    A x = 2 * coeff[j] * k * R * z[d];
                    coeff[j + d + 1] = coeff[j + d + 1] - x;
                    coeff[j + d + 2] = coeff[j + d + 2] + R * x;
                }
            }
            for (int j = stop; j < stop + 6; j++)
                z[i] = z[i] + coeff[j] * z[i - j];
        }
        f[i] = -(a - l * (1 - R) + v * (i - 1)) * f[i - 1] - k * R * g[i - 1];
        if (i >= 2) {
            f[i] = f[i] - R * (l - v * (i - 2)) * f[i - 2] + k * R * R * g[i - 2];
        }
        h[i] = p * (A(i == 1) + z[i] - R * z[i - 1]);
        for (int j = 1; j < i; j++) {
            if (i <= 10)
                c[i] = c[i] + z[j] * z[i - j];
            if (j >= 5 && i - j >= 5)
                mid[i] = mid[i] + z[j] * z[i - j];
            g[i] = g[i] + z[j] * f[i - j];
        }
        g[i] = g[i] + z[i];
        if (ab(f[i]).h > 2 * U || ab(z[i]).h > 2 * U)
            throw Split{};
    }
    return {f, h};
}

// Forward evaluation of (22), including the multiplier at j=r.
Poly finite_sum(int r, A R, A t, A l) {
    Poly S(N + 1);
    for (int j = 0; j <= r; j++) {
        A u = l * t * j;
        auto [f, h] = series(R, t, l, u);
        if (j == r) {
            Poly a(N + 1);
            a[0] = 1;
            a[1] = R * u;
            for (int i = 2; i <= N; i++)
                a[i] = R * l * h[i - 1];
            S = mul(S, a);
            for (int i = 1; i <= N; i++)
                S[i] = S[i] + l * R * f[i - 1];
        } else {
            A c = l / (1 + u + l * (1 + t));
            auto tmp = mul(h, S);
            A factor = 1 - c * (1 + t);
            for (int i = 0; i <= N; i++)
                S[i] = factor * S[i] + c * (tmp[i] + f[i]);
        }
    }
    return S;
}
A expneg(A a) {
    auto f = [](A x) {
        A p = 1;
        for (int i = 16; i >= 1; i--)
            p = 1 - x * p / i;
        return p;
    };
    return pos(band(f(hi(a)) - frac(1, 1000000000), f(lo(a)) + frac(1, 1000000000)));
}
// r >= 192. Enclose the term with i=r-1-j=floor(r*x) for x in
// each integration bin. Power k selects k of the i nonconstant factors.
// y encloses i/r and J encloses the current j/q.
Poly infinite_sum(A R, A t, A L, A b) {
    A l = L * b, u = t * L;
    Poly S(N + 1);
    const int nb = 32;
    for (int s = 0; s < nb; s++) {
        A x = band(frac(s, nb), frac(s + 1, nb));
        A y = pos(x - b);
        A shift = u * pos(1 - x - b);
        A J = band(shift, u * (1 - x));
        auto f = series(R, t, l, J).F;
        A hshift = band(u * (1 - x), u);
        auto h = series(R, t, l, hshift).H;
        h[1] = 1 + R * t;
        for (int i = 2; i <= N; i++)
            h[i] = h[i] / (1 + hshift);
        A d = 1 + J + l * (1 + t), mu = L * (1 + t);
        A weight = expneg(y * mu / (1 + hshift + band(0, l * (1 + t)))) / d;
        Poly p(N + 1);
        p[0] = 1;
        A fac = 1;
        for (int k = 1; k <= N; k++) {
            fac = fac * L * pos(y - b * (k - 1)) / k;
            // compose by Horner below
            p[k] = fac;
        }
        Poly acc(N + 1);
        for (int k = N; k >= 0; k--) {
            for (int i = N - k; i >= 1; i--) {
                A val = 0;
                for (int a = 1; a <= i; a++)
                    val = val + h[a] * acc[i - a];
                acc[i] = val;
            }
            acc[0] = p[k];
        }
        auto term = mul(acc, f);
        for (int i = 0; i <= N; i++)
            S[i] = S[i] + weight * term[i];
    }
    for (auto &x : S)
        x = x * L / nb;
    auto last = series(R, t, l, u);
    Poly a(N + 1);
    a[0] = 1;
    a[1] = R * u;
    for (int i = 2; i <= N; i++)
        a[i] = R * l * last.H[i - 1];
    S = mul(S, a);
    for (int i = 1; i <= N; i++)
        S[i] = S[i] + l * R * last.F[i - 1];
    return S;
}

constexpr int K = 72, Q = 128;
I table[2 * Q + 1][K + 1];
void init() {
    for (int j = 0; j <= 2 * Q; j++) {
        I v = j < Q ? j : 2 * Q - j;
        I x = I(Wide(U) * (Q * Q - v * v) / (Q * Q + v * v)) * (j < Q ? -1 : 1);
        auto &a = table[j];
        a[0] = 0;
        a[1] = U;
        for (int i = 2; i <= K; i++)
            a[i] = I((Wide(x) * 2 * a[i - 1]) >> bits) - a[i - 2];
    }
}
// Check the imaginary part divided by sin(theta) on the upper semicircle
// after multiplication by 1-gamma W. Derivative and recurrence errors
// extend the mesh check to all angles. Degrees above K use |U_(i-1)|<=i.
bool positive(Poly e, A t) {
    e[0] = e[0] - inv(1 + t);
    for (auto g : {0, 25, 40, 55, 75, 95}) {
        I a[K + 1] = {};
        Wide err = (U + 99) / 100; // Cauchy tail
        A gamma = frac(g, 100);
        for (int i = 1; i <= N + 1; i++) {
            A x = (i <= N ? e[i] : A(0)) - gamma * e[i - 1];
            if (i <= K) {
                if (x.absmax() > 16 * U)
                    throw Split{};
                a[i] = (x.h + x.l) / 2;
                err += Wide(i) * ((x.h - x.l + 1) / 2);
                err += (Wide(i) * i * abs(a[i]) + Q - 1) / Q + 100000000;
            } else
                err += Wide(i) * x.absmax();
        }

        if (err < 100 * U) {
            Wide best = Wide(100) * U * U;
            for (auto &row : table) {
                Wide s = 0;
                for (int k = 1; k <= K; k++)
                    s += Wide(row[k]) * a[k];
                best = min(s, best);
                if (s <= err * U)
                    break;
            }

            if (best > err * U)
                return true;
        }
    }

    return false;
}

// The real-part bounds are needed on the entire disc. We use X = Re W,
// 2X^2-rho^2 <= Re W^2 <= rho^2 and check both ends of each segment.
void discs() {
    constexpr int M = 128;
    for (auto row : rows) {
        A rho = frac(row.rho, 100), t = band(0, frac(1, row.m)), l = band(0, frac(1, row.r));
        for (int i = 0; i < M; i++)
            for (int j = -2 * M; j < 2 * M; j++) {
                A R = band(frac(i, M), frac(i + 1, M)), X = rho * band(A(j), A(j + 1)) / (2 * M);
                A y = 2 * sq(X) - rho * rho, k = l * (1 + R * t);
                A b2 = sq(k * rho * R) * (1 - 2 * R * X + sq(R * rho));
                A base = 1 + R * t * X, cost = t * rho + l * rho * rho;
                A d1 = base + l * R * y;
                A d0 = d1 + k * (R * y - X);
                A f0 = base + l * (R * y - (1 - R) * X);
                A f1 = base + l * R * ((1 + t) * X - R * t * rho * rho);
                for (A test : {d0 - cost, d1 - cost, f0 - frac(1, 20), f1 - frac(1, 20)})
                    assert(test.l > 0 && sq(test).l > b2.h);
            }
        printf("r >= %d, m >= %d, radius %d/100, degree %d\n", row.r, row.m, row.rho, row.power);
    }
}

// Test both signs, a point where A is nonconstant, and a deliberately
// invalid sign. The Python controls also compare coefficients with direct
// polynomial arithmetic, without using the differential recurrences.
void controls() {
    assert(table[0][2] == -2 * U && table[Q][2] == 0 && table[2 * Q][2] == 2 * U);
    A x = frac(1, 3);
    assert((3 * x).l < U && (3 * x).h > U && (-3 * x).l < -U && (-3 * x).h > -U);
    N = 32;
    Poly p(N + 1);
    p[1] = 1;
    assert(positive(p, 0));
    p[1] = -1;
    assert(!positive(p, 0));
    discs();
}

long long passed = 0;
I gap(A a) { return a.h - a.l; }
A left(A a) { return {a.l, (a.h + a.l) / 2}; }
A right(A a) { return {(a.h + a.l) / 2, a.h}; }
void run(int r, int power, A R, A t, A L, A b, int dep = 0) {
    bool ok = false;
    try {
        if (r) {
            A l = band(lo(R) / (1 + (r - 1 + 2 * hi(t)) * lo(R)),
                       hi(R) / (1 + (r - 1 + 2 * lo(t)) * hi(R)));
            // A failed preliminary test only triggers subdivision.
            N = min(power, 48);
            if (positive(finite_sum(r, R, t, l), t)) {
                if (N == power)
                    ok = true;
                else {
                    N = power;
                    ok = positive(finite_sum(r, R, t, l), t);
                }
            }
        } else {
            N = power;
            ok = positive(infinite_sum(R, t, L, b), t);
        }
    } catch (Split &) {
    }
    if (ok) {
        passed++;
        return;
    }
    if (dep >= 35) {
        fputs("Unresolved interval\n", stderr);
        exit(1);
    }
    if (!r && gap(L) * 8 >= max(gap(R), gap(t) * 6)) {
        run(r, power, R, t, left(L), b, dep + 1);
        run(r, power, R, t, right(L), b, dep + 1);
    } else if (gap(R) > gap(t) * (r ? 4 : 6)) {
        run(r, power, left(R), t, L, b, dep + 1);
        run(r, power, right(R), t, L, b, dep + 1);
    } else {
        run(r, power, R, left(t), L, b, dep + 1);
        run(r, power, R, right(t), L, b, dep + 1);
    }
}

int main(int argc, char **argv) {
    init();
    if (argc == 1) {
        controls();
        return 0;
    }
    int r = atoi(argv[1]);
    if (r == -1) {
        assert(argc == 5);
        int m = atoi(argv[2]), n = atoi(argv[3]), d = atoi(argv[4]);
        N = 32;
        A R = frac(m, m + n - 2), t = frac(1, m), l = frac(m, (d - 1) * m + n);
        auto e = d <= 192 ? finite_sum(d - 1, R, t, l)
                          : infinite_sum(R, t, (d - 1) * l, band(0, frac(1, 192)));
        for (auto c : e)
            printf("%lld %lld\n", (long long)c.l, (long long)c.h);
        return 0;
    }
    assert(argc == 4);
    int a = atoi(argv[2]), n = atoi(argv[3]);
    assert((r == 0 || (5 <= r && r < 192)) && a >= 0 && a < n && n <= 1024);
    Range row = rows[0];
    for (auto rw : rows)
        if (!r || r >= rw.r)
            row = rw;
    run(r, row.power, band(frac(a, n), frac(a + 1, n)), band(0, frac(1, row.m)), band(0, 1),
        band(0, frac(1, 192)));
    printf("%lld\n", passed);
}
