// Lattice search for odd powerful centers N whose upper neighbour passes the
// powerful test of ERDOS_137_ODD_CENTERS.md ("Two lattices for the upper test").
//
// For odd squarefree s write N = s h^2 with s | h.  With omega = sqrt(-s),
//   delta = 1, theta = omega           if s = 1 mod 4,
//   delta = 2, theta = (1 + omega)/2   if s = 3 mod 4,
// O = Z[theta], theta^2 = e*theta - c with e = delta - 1, and
// alpha = (1 + h omega)/delta has norm m = (N+1)/delta^2.  Put rho = 2 if
// v_2(m) = 1 and rho = 1 otherwise, C = m/rho.  The upper test says C is
// powerful.  For each ideal R of index rho with R Rbar = rho O and each
// reduced ideal J = Za + Z(x + theta) with J Jbar = aO we search the lattices
//   U = Rbar J^3 (scale rho a^3),   V = R Jbar^2 (scale rho a^2)
// for primitive u, v with q_U(u)^2 q_V(v)^3 = C <= bound and
//   l(u^2 v^3 / (rho^2 a^6)) = +-1,  l = Re (delta = 1) or Tr (delta = 2).
// The vector of smaller normalized norm is listed directly; the other solves a
// binary quadratic or cubic by Stern-Brocot subdivision of unimodular cones,
// as in Section 16.2 of the OpenAI powerful-progressions manuscript.
//
// Usage: odd_centers AL AH SLO SHI JJ NJ [HEIGHT]
//   a in [AL, AH], squarefree odd s in [SLO, SHI], short-vector index
//   j = 1 + JJ (mod NJ).  HEIGHT bounds N s^3 (default 5 * 2^129, which
//   requires s >= 3; a test height must be below 2^128).
// Output: one line per hit, then "done ..." with counters.
// All arithmetic that can overflow is checked; an overflow aborts the run.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <utility>
#include <vector>

using namespace std;
using Z = long long;
using I = __int128;
using U = unsigned __int128;

[[noreturn]] static void die(const char* what) {
    fprintf(stderr, "fatal: %s\n", what);
    fflush(stdout);
    abort();
}
#define REQUIRE(cond) do { if (!(cond)) die(#cond); } while (0)

template <class T> static inline T add(T a, T b) { T r; if (__builtin_add_overflow(a, b, &r)) die("add overflow"); return r; }
template <class T> static inline T sub(T a, T b) { T r; if (__builtin_sub_overflow(a, b, &r)) die("sub overflow"); return r; }
template <class T> static inline T mul(T a, T b) { T r; if (__builtin_mul_overflow(a, b, &r)) die("mul overflow"); return r; }

static I iabs(I x) { return x < 0 ? -x : x; }
static I igcd(I a, I b) { a = iabs(a); b = iabs(b); while (b) { I t = a % b; a = b; b = t; } return a; }

static void print_u(U x, char* buf) {
    char tmp[64]; int n = 0;
    if (x == 0) tmp[n++] = '0';
    while (x) { tmp[n++] = char('0' + int(x % 10)); x /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
}
static U parse_u(const char* s) {
    U x = 0;
    REQUIRE(*s);
    for (; *s; ++s) { REQUIRE(*s >= '0' && *s <= '9'); x = add<U>(mul<U>(x, 10), U(*s - '0')); }
    return x;
}

template <class T> static T power(T x, int d) { T z = 1; for (int i = 0; i < d; i++) z = mul<T>(z, x); return z; }

// floor(x^(1/d)) for d = 2, 3, 5, exact after a floating estimate.
static U root(U x, int d) {
    double g = pow(double(x), 1.0 / d);
    REQUIRE(g >= 0 && g < 0x1p64);
    U r = U((unsigned long long)g);
    auto le = [&](U t) {  // t^d <= x, with overflow treated as false
        U z = 1;
        for (int i = 0; i < d; i++) { if (t && z > (~U(0)) / t) return false; z *= t; }
        return z <= x;
    };
    while (le(r + 1)) ++r;
    while (r > 0 && !le(r)) --r;
    return r;
}

// ---- the order O = Z[theta], theta^2 = e theta - c ----
static Z S, E, C0, DELTA;  // s, e, c, delta

struct V { I x = 0, y = 0; };
static V vadd(V p, V q) { return {add(p.x, q.x), add(p.y, q.y)}; }
static V vneg(V p) { return {-p.x, -p.y}; }
static V vscale(V p, I k) { return {mul(p.x, k), mul(p.y, k)}; }
static V vmul(V p, V q) {
    I yy = mul(p.y, q.y);
    return {sub(mul(p.x, q.x), mul(I(C0), yy)), add(add(mul(p.x, q.y), mul(p.y, q.x)), E ? yy : I(0))};
}
static V conj(V p) { return {add(p.x, E ? p.y : I(0)), -p.y}; }
static I trace(V p) { return add(mul(I(2), p.x), E ? p.y : I(0)); }
static I ell(V p) { return E ? trace(p) : p.x; }  // Re for delta = 1, Tr for delta = 2
// Tr(p * conj(q)): twice the bilinear form of the norm.
static I tform(V p, V q) {
    I t = add(mul(I(2), mul(p.x, q.x)), mul(mul(I(2), I(C0)), mul(p.y, q.y)));
    if (E) t = add(t, add(mul(p.x, q.y), mul(p.y, q.x)));
    return t;
}
static V vpow(V p, int d) { V z{1, 0}; for (int i = 0; i < d; i++) z = vmul(z, p); return z; }

struct Lattice {
    V ray[4];
    I scale;
    // doubled normalized form Tr(p qbar)/scale, an integer on the lattice
    I Q(V p, V q) const { I t = tform(p, q); REQUIRE(t % scale == 0); return t / scale; }
    I qn(V p) const { I t = Q(p, p); REQUIRE(t % 2 == 0); return t / 2; }
};

// Basis of the Z-span of gens; its index must be `scale`.  Then Gauss-reduce.
static Lattice make_lattice(const vector<V>& gens, I scale) {
    I g = 0;
    V v{0, 0};
    for (V w : gens) {
        while (w.y != 0) {
            I q = v.y / w.y;
            v = vadd(v, vscale(w, -q));
            if (g) v.x %= g;
            swap(v, w);
        }
        g = igcd(g, w.x);
        if (g) v.x %= g;
    }
    REQUIRE(g > 0 && v.y != 0);
    if (v.y < 0) v = vneg(v);
    REQUIRE(mul(g, v.y) == scale);
    V u{g, 0};
    Lattice L;
    L.scale = scale;
    while (true) {
        if (tform(u, u) > tform(v, v)) swap(u, v);
        if (tform(u, v) > 0) v = vneg(v);
        I d = tform(u, u), p = -tform(u, v);
        if (2 * p <= d) break;
        v = vadd(v, vscale(u, (p + d / 2) / d));
    }
    // integrality of the normalized forms on the basis
    (void)L.qn(u); (void)L.qn(v); (void)L.Q(u, v);
    L.ray[0] = u; L.ray[1] = vadd(u, v); L.ray[2] = v; L.ray[3] = vneg(u);
    return L;
}

// ---- search state ----
// The default height 5 * 2^129 = 40 * 2^126 exceeds 128 bits, so we only ever
// form floor(HEIGHT / k) for k >= 27.  A test height must fit in 128 bits.
static bool custom_height = false;
static U HEIGHT;
static U height_over(U k) {
    REQUIRE(k > 0);
    if (custom_height) return HEIGHT / k;
    REQUIRE(k >= 27);
    U t = U(1) << 126;
    return add<U>(mul<U>(U(40), t / k), mul<U>(U(40), t % k) / k);
}
static U bound;        // bound on C = q_U^2 q_V^3
static Z cut;          // floor(bound^(1/5))
static Z RHO, RIDX, AA, XX;
static I den;          // rho^2 a^6
static Z nj = 1, jj = 0;
static unsigned long long hits = 0, shorts = 0, cones = 0, visits = 0, lattices = 0, wide = 0;

static U factor;       // m^(5-r) for the fixed short vector
static I stop2;        // twice the long-side norm cutoff
static Z shortnorm;
static bool short_is_U;

static void hit(I f, I qd, int r) {
    if (f != 1 && f != -1) return;
    REQUIRE(qd > 0 && qd % 2 == 0);
    U m2 = U(qd / 2);
    U c = mul<U>(factor, power<U>(m2, r));
    REQUIRE(c <= bound);
    U n = sub<U>(mul<U>(U(DELTA * DELTA * RHO), c), U(1));
    if (n <= 1) return;
    U s3 = U(S) * U(S) * U(S);
    if (n % s3) return;
    ++hits;
    char nb[64], db[64], eb[64];
    U D = short_is_U ? U(shortnorm) : m2, Ev = short_is_U ? m2 : U(shortnorm);
    print_u(n, nb); print_u(D, db); print_u(Ev, eb);
    printf("hit s=%lld delta=%lld rho=%lld R=%lld a=%lld x=%lld D=%s E=%s N=%s\n",
           S, DELTA, RHO, RIDX, AA, XX, db, eb, nb);
}

template <int n, class T>
static array<T, n> split(array<T, n>& a) {  // a becomes the right child, returns the left child
    array<T, n> left;
    for (int i = 0; i < n; i++) {
        left[i] = a[0];
        for (int j = 0; j < n - 1 - i; j++) a[j] = add<T>(a[j], a[j + 1]);
    }
    return left;
}

template <int r, class T>
static void visit(array<T, 3> q, array<T, r + 1> f) {
    while (true) {
        ++visits;
        bool pos = false, neg = false;
        for (T z : f) { pos |= z > 0; neg |= z < 0; }
        if (!pos || !neg) return;
        auto l = split<3, T>(q);
        if (I(q[0]) > stop2) return;
        auto g = split<r + 1, T>(f);
        hit(I(f[0]), I(q[0]), r);
        if (l[0] < q[2]) { swap(l, q); swap(g, f); }
        visit<r, T>(l, g);
    }
}

static const I LIM64 = I(1) << 60;

template <int r>
static void longside(const Lattice& L, V shortpt, Z m) {
    factor = power<U>(U(m), 5 - r);
    U st = root(bound / factor, r);
    stop2 = mul<I>(I(2), I(st));
    V c = vpow(shortpt, 5 - r);
    for (int i = 0; i < 3; i++) {
        V u = L.ray[i], v = L.ray[i + 1];
        array<I, 3> q{L.Q(u, u), L.Q(u, v), L.Q(v, v)};
        if (q[0] > stop2) continue;
        ++cones;
        array<I, r + 1> f;
        bool small = stop2 < LIM64 && q[2] < LIM64;
        for (int j = 0; j <= r; j++) {
            V z = vmul(vmul(c, vpow(u, r - j)), vpow(v, j));
            REQUIRE(z.x % den == 0 && z.y % den == 0);  // product lies in rho^2 a^6 R
            f[j] = ell(V{z.x / den, z.y / den});
            if (iabs(f[j]) >= LIM64) small = false;
        }
        hit(f[0], q[0], r);
        if (small) {
            array<Z, 3> q64; array<Z, r + 1> f64;
            for (int t = 0; t < 3; t++) q64[t] = Z(q[t]);
            for (int t = 0; t <= r; t++) f64[t] = Z(f[t]);
            visit<r, Z>(q64, f64);
        } else {
            ++wide;
            visit<r, I>(q, f);
        }
    }
}

// Short vectors from S (exponent 5-r), long vectors from L (exponent r).
template <int r>
static void search(const Lattice& Sh, const Lattice& L, bool shortU) {
    short_is_U = shortU;
    for (int i = 0; i < 3; i++) {
        V u = Sh.ray[i], v = Sh.ray[i + 1];
        I qu = Sh.qn(u);
        for (Z j = 1 + jj; mul<I>(qu, mul<I>(j, j)) <= cut; j += nj)
            for (Z k = 0;; k++) {
                V w = vadd(vscale(u, j), vscale(v, k));
                I mm = Sh.qn(w);
                if (mm > cut) break;
                if (std::gcd(j, k) != 1) continue;
                Z m = Z(mm);
                if (std::gcd(m, S) > 1) continue;      // m divides C, which is prime to s
                if (RHO == 2 && !(m & 1)) continue;    // C is odd when rho = 2
                ++shorts;
                shortnorm = m;
                longside<r>(L, w, m);
            }
    }
}

static vector<char> notsqfree;

static void run_ideal(Z a, Z x, Z rho, Z ridx, const vector<V>& Rg) {
    RHO = rho; RIDX = ridx; AA = a; XX = x;
    U Hs = height_over(U(S) * U(S) * U(S));
    if (Hs < U(S) * U(S) * U(S)) return;  // N >= s^3
    bound = (Hs + 1) / U(DELTA * DELTA * rho);
    cut = Z(root(bound, 5));
    den = mul<I>(I(rho * rho), power<I>(I(a), 6));
    V z{x, 1}, zb = conj(z);
    vector<V> ug, vg;
    for (V g : Rg) {
        V gb = conj(g);
        for (int i = 0; i <= 3; i++) ug.push_back(vmul(gb, vscale(vpow(z, i), power<I>(I(a), 3 - i))));
        for (int i = 0; i <= 2; i++) vg.push_back(vmul(g, vscale(vpow(zb, i), power<I>(I(a), 2 - i))));
    }
    Lattice Ul = make_lattice(ug, mul<I>(I(rho), power<I>(I(a), 3)));
    Lattice Vl = make_lattice(vg, mul<I>(I(rho), power<I>(I(a), 2)));
    ++lattices;
    search<3>(Ul, Vl, true);
    search<2>(Vl, Ul, false);
}

static void run_triple(Z a, Z x) {
    // the ideals R of index rho with R Rbar = rho O that can occur
    if (DELTA == 1) {
        run_ideal(a, x, 2, 0, {V{2, 0}, V{1, 1}});           // (2, 1 + omega), ramified
    } else if (S % 8 == 3) {
        run_ideal(a, x, 1, 0, {V{1, 0}});                    // 2 inert: rho = 1
    } else {                                                 // s = 7 mod 8: 2 splits
        run_ideal(a, x, 1, 0, {V{1, 0}});
        run_ideal(a, x, 2, 1, {V{2, 0}, V{0, 1}});           // (2, theta)
        run_ideal(a, x, 2, 2, {V{2, 0}, V{-1, 1}});          // (2, theta - 1)
    }
}

int main(int argc, char** argv) {
    REQUIRE(argc == 7 || argc == 8);
    Z al = atoll(argv[1]), ah = atoll(argv[2]), slo = atoll(argv[3]), shi = atoll(argv[4]);
    jj = atoll(argv[5]); nj = atoll(argv[6]);
    if (argc == 8) { custom_height = true; HEIGHT = parse_u(argv[7]); }
    REQUIRE(1 <= al && al <= ah && 1 <= slo && slo <= shi && shi <= 4000000);
    REQUIRE(0 <= jj && jj < nj && nj <= 4096);
    REQUIRE(custom_height || slo >= 3);  // s = 1 (square centers) is excluded separately
    // N >= s^3 and N s^3 <= HEIGHT force s^6 <= HEIGHT.
    while (shi >= slo && height_over(U(shi) * U(shi) * U(shi)) < U(shi) * U(shi) * U(shi)) --shi;
    notsqfree.assign(shi + 1, 0);
    for (Z p = 3; p * p <= shi; p += 2)
        for (Z t = p * p; t <= shi; t += 2 * p * p) notsqfree[t] = 1;
    unsigned long long triples = 0;
    // delta = 1: s = a c - x^2, s = 1 mod 4, 0 <= 2x <= a <= c, gcd(a, 2x, c) = 1
    for (Z a = al; a <= ah && 3 * a * a <= 4 * shi; a++)
        for (Z x = 0; 2 * x <= a; x++)
            for (Z c = max(a, (slo + x * x + a - 1) / a);; c++) {
                Z s = a * c - x * x;
                if (s > shi) break;
                if (s < slo || s % 4 != 1 || notsqfree[s] || std::gcd(std::gcd(a, 2 * x), c) != 1) continue;
                S = s; E = 0; C0 = s; DELTA = 1;
                ++triples;
                run_triple(a, x);
            }
    // delta = 2: s = 4ac - t^2, t = 2x + 1, 0 < t <= a <= c, gcd(a, t, c) = 1
    for (Z a = al; a <= ah && 12 * a * a <= 4 * shi; a++)
        for (Z t = 1; t <= a; t += 2)
            for (Z c = max(a, (slo + t * t + 4 * a - 1) / (4 * a));; c++) {
                Z s = 4 * a * c - t * t;
                if (s > shi) break;
                if (s < slo || notsqfree[s] || std::gcd(std::gcd(a, t), c) != 1) continue;
                S = s; E = 1; C0 = (s + 1) / 4; DELTA = 2;
                ++triples;
                run_triple(a, (t - 1) / 2);
            }
    printf("done hits %llu triples %llu lattices %llu shorts %llu cones %llu visits %llu wide %llu\n",
           hits, triples, lattices, shorts, cones, visits, wide);
    return 0;
}
