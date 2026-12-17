// Direct enumeration on a window of s, independent of the lattice search.
// Lists every odd N = r^2 s^3 (s odd squarefree in [SLO, SHI], r odd) with
// N s^3 <= HEIGHT whose upper neighbour passes the powerful test:
// (N+1)/2 powerful if N = 1 mod 4, N+1 powerful if N = 3 mod 4.
// Usage: odd_window SLO SHI [HEIGHT]   (default HEIGHT = 5 * 2^129, needs SLO >= 3)
// Powerfulness: remove all primes p <= B with B^5 > M, rejecting a simple prime;
// the cofactor then has at most four prime factors, each > B, and is powerful
// exactly when it is 1, a square or a cube.  Exact integer roots throughout.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using Z = long long;
using U = unsigned __int128;

[[noreturn]] static void die(const char* w) { fprintf(stderr, "fatal: %s\n", w); abort(); }
#define REQUIRE(c) do { if (!(c)) die(#c); } while (0)

static U parse_u(const char* s) {
    U x = 0;
    for (; *s; ++s) { REQUIRE(*s >= '0' && *s <= '9'); U y = x * 10 + U(*s - '0'); REQUIRE(y / 10 == x); x = y; }
    return x;
}
static void print_u(U x) {
    char t[64]; int n = 0;
    if (!x) t[n++] = '0';
    while (x) { t[n++] = char('0' + int(x % 10)); x /= 10; }
    while (n) putchar(t[--n]);
}
static bool pow_le(U r, int d, U x) {  // r^d <= x without overflow
    U z = 1;
    for (int i = 0; i < d; i++) { if (r && z > (~U(0)) / r) return false; z *= r; }
    return z <= x;
}
static U iroot(U x, int d) {
    U r = U((unsigned long long)pow(double(x), 1.0 / d));
    while (pow_le(r + 1, d, x)) ++r;
    while (r && !pow_le(r, d, x)) --r;
    return r;
}
static bool is_power(U x, int d) { U r = iroot(x, d); U z = 1; for (int i = 0; i < d; i++) z *= r; return z == x; }

static vector<Z> primes;
static bool powerful(U m) {
    REQUIRE(m >= 1);
    U b = iroot(m, 5) + 1;  // b^5 > m
    for (Z p : primes) {
        if (U(p) > b) break;
        if (m % U(p)) continue;
        int k = 0;
        while (m % U(p) == 0) { m /= U(p); k++; }
        if (k == 1) return false;
        if (U(p) * U(p) > m) break;
    }
    if (m == 1) return true;
    // all remaining prime factors exceed b (or the loop stopped with m prime / 1)
    return is_power(m, 2) || is_power(m, 3);
}

int main(int argc, char** argv) {
    REQUIRE(argc == 3 || argc == 4);
    Z slo = atoll(argv[1]), shi = atoll(argv[2]);
    bool custom = argc == 4;
    U H = custom ? parse_u(argv[3]) : 0;
    REQUIRE(1 <= slo && slo <= shi && (custom || slo >= 3));
    auto height_over = [&](U k) -> U {
        if (custom) return H / k;
        U t = U(1) << 126;
        return U(40) * (t / k) + (U(40) * (t % k)) / k;
    };
    // primes up to 2^26 suffice for m < 2^130
    Z P = Z(1) << 26;
    vector<char> comp(P + 1, 0);
    for (Z i = 2; i <= P; i++) if (!comp[i]) { primes.push_back(i); for (Z j = i * i; j <= P; j += i) comp[j] = 1; }
    unsigned long long tested = 0, found = 0;
    for (Z s = slo | 1; s <= shi; s += 2) {
        bool sqf = true;
        for (Z p = 3; p * p <= s; p += 2) if (s % (p * p) == 0) { sqf = false; break; }
        if (!sqf) continue;
        U s3 = U(s) * U(s) * U(s);
        U top = height_over(s3);
        if (top < s3) continue;
        U rmax = iroot(top / s3, 2);
        for (U r = 1; r <= rmax; r += 2) {
            U N = r * r * s3;
            if (N <= 1 || N > top) continue;
            ++tested;
            U up = (N % 4 == 1) ? (N + 1) / 2 : N + 1;
            if (powerful(up)) {
                ++found;
                printf("%lld ", s); print_u(N); putchar('\n');
            }
        }
    }
    printf("done tested %llu found %llu\n", tested, found);
}
