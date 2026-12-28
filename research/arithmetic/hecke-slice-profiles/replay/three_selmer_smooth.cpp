// Bound signed reciprocal sums of 2^26-smooth numbers for the two characters.
// Build with g++ -O3 -std=c++17. All inequalities are integer checks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = uint64_t;
using Wide = __uint128_t;
using Pair = std::array<U, 2>; // positive and negative character, both unsigned
constexpr int Z = 1 << 26;
constexpr U W = U(1) << 44;
constexpr Wide R = Wide(1) << 40;
constexpr int B = 240; // mesh base (B+1)/B
void check(bool b) {
    if (!b) throw std::runtime_error("certificate failure");
}

// Return floor(log_base p) with certified bracketing powers.
struct Mesh {
    std::vector<Wide> lo{R}, hi{R};
    Mesh() {
        while (lo.back() <= (R << 78)) {
            lo.push_back(lo.back() * (B+1) / B);
            hi.push_back((hi.back() * (B+1) + B-1) / B);
        }
        check(lo.size() < 20000);
    }
    int index(int p) const {
        int j = std::upper_bound(hi.begin(), hi.end(), R*p) - hi.begin() - 1;
        check(j >= 0 && lo.at(j+1) > R*p);
        return j;
    }
};

// Euler's criterion, odd prime p. The two discriminants are -4m and -8m.
int symbol(U a, U p) {
    U v = 1;
    for (U e = p/2; e; e >>= 1, a = a*a % p)
        if (e & 1) v = v*a % p;
    check(v == 0 || v == 1 || v == p-1);
    return v == p-1 ? -1 : int(v);
}

struct Series {
    std::vector<Pair> kernel;
    bool upper;
    Series(int n, bool up): kernel(n), upper(up) {}
    void add(U p, int sign, int degree) {
        U a = W * degree;
        Wide power = p;
        for (int j = degree, k = 1; j < int(kernel.size()); j += degree, ++k) {
            U w = a/power + (upper && a%power != 0);
            U& cell = kernel[j][sign < 0 && k%2];
            cell += w;
            check(cell < (U(1)<<54));
            if (power <= a) power *= p; // higher weights round to 0 or 1
        }
    }

    // Logarithmic derivative recurrence, then prefix sums.
    std::vector<Pair> prefixes() const {
        std::vector<Pair> c(kernel.size());
        c[0][0] = W;
        for (int j = 1; j < int(c.size()); ++j) {
            Wide s[2] = {};
            for (int i = 1; i <= j; ++i) {
                auto a = kernel[i], b = c[j-i];
                s[0] += Wide(a[0])*b[0] + Wide(a[1])*b[1];
                s[1] += Wide(a[0])*b[1] + Wide(a[1])*b[0];
            }
            U den = W*j;
            for (int e = 0; e < 2; ++e) {
                Wide q = (s[e] + (upper ? den-1 : 0)) / den;
                check(q < (U(1)<<54));
                c[j][e] = q;
            }
        }
        for (int j = 1; j < int(c.size()); ++j)
            for (int e = 0; e < 2; ++e) {
                c[j][e] += c[j-1][e];
                check(c[j][e] < (U(1)<<54));
            }
        return c;
    }
};

int main() {
    Wide m = 0;
    for (char c : std::string("94574786321691514818630542453164741573"))
        m = 10*m + (c-'0');
    Mesh mesh;
    int n = mesh.lo.size()-1;
    Series low[] = {{n,false},{n,false}}, high[] = {{n,true},{n,true}};
    std::vector<bool> composite(Z+1);
    int count = 0;
    for (int p = 3; p <= Z; p += 2) {
        if (composite[p]) continue;
        if (p <= Z/p)
            for (int j = p*p; j <= Z; j += 2*p) composite[j] = true;
        ++count;
        int d = mesh.index(p);
        int chi = symbol((p - m%p)%p, p);
        if (!chi) continue;
        for (int i = 0; i < 2; ++i) {
            high[i].add(p,chi,d);
            low[i].add(p,chi,d+1);
            if (p%8 == 3 || p%8 == 5) chi = -chi;
        }
    }
    std::cout << count << " odd primes, " << n << " bins\n";
    for (int i = 0; i < 2; ++i) {
        auto l = low[i].prefixes(), h = high[i].prefixes();
        U worst = 0, bulk = 0;
        for (int j = 0; j < n; ++j) {
            for (int e = 0; e < 2; ++e) {
                check(l[j][e] <= h[j][e]);
                U u = h[j][e], v = l[j][1-e];
                U bound = u > v ? u-v : 0;
                worst = std::max(worst, bound);
                if (j >= mesh.index(128)) bulk = std::max(bulk, bound);
            }
        }
        std::cout << "multiplier " << i+1 << ", numerator maxima over " << W
                  << ": " << worst << " (all), " << bulk << " (from 128)\n";
        check(i ? 5*worst <= 8*W : worst <= W && 2*bulk <= W);
    }
}
