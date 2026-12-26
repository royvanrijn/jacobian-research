// Supplement to the all-width density proof. No primality or rounding oracle.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
constexpr U top = 10000000000000000000ULL;
static void require(bool ok) {
    if (!ok) throw std::logic_error("failed bound or survivor");
}

static void low_starts() {
    constexpr int limit = 1 << 26, end = limit + 511;
    std::vector<int> simple(end + 1);
    for (int p = 2; p <= end; ++p) {
        if (simple[p]) continue;
        for (int m = p, j = 1; m <= end; m += p, ++j) {
            if (j % p) simple[m] = p;
            else if (!simple[m]) simple[m] = -1;
        }
    }
    int total = 0;
    for (int a = 4; a < limit; ++a) {
        int p = 0, seen = 0;
        for (int k = 3; k <= 511 && k < a; k = std::max(k + 1, p)) {
            while (seen < k) p = std::max(p, simple[a + seen++]);
            if (p <= k) {
                require(a == 48 && k == 3);
                ++total;
            }
        }
    }
    require(total == 1);
    std::cout << "low_starts 4.." << limit - 1 << " exceptions (50,3)\n";
}

static U root(Wide n) {
    U x = std::sqrt(static_cast<double>(n));
    while (Wide(x) * x > n) --x;
    while (Wide(x+1) * (x+1) <= n) ++x;
    return x;
}

static constexpr int mod = 4 * 27 * 5 * 7 * 11;

static int ceiling_bits(int n) {
    int b = 137;
    b += n % 2 ? 207 : n % 4 ? 153 : 49;
    int r = (n % 27) * (n % 27) % 27;
    if (n % 3 == 0) b += n % 9 ? 243 : 78;
    else if (r != 1) b += r % 9 == 1 ? 165 : 329;
    for (int p : {5, 7, 11}) {
        if (n % p == 0) b += p == 5 ? 114 : p == 7 ? 138 : 170;
        if (n % p == 1 || n % p == p - 1) b += p == 5 ? 242 : p == 7 ? 292 : 360;
    }
    return (b + 9) / 10;
}

static bool covered(int a, int k) {
    int m = k < 5 ? 1 : k < 7 ? 5 : k < 11 ? 35 : 385;
    for (int j = 1; j < k - 1; ++j) {
        int n = a + j;
        if (std::gcd(n-1, m) == 1 && std::gcd(n+1, m) == 1 &&
            std::gcd(n, m) <= 5) return true;
    }
    return false;
}

static int inverse(int a, int m) {
    int u = 1, v = 0, b = m;
    while (b) {
        int q = a / b;
        a -= q * b; std::swap(a, b);
        u -= q * v; std::swap(u, v);
    }
    require(a == 1);
    return (u % m + m) % m;
}

static std::map<int, std::vector<std::vector<int>>> roots;
static const std::vector<int>& solutions(int m, int residue) {
    auto& t = roots[m];
    if (t.empty()) {
        t.resize(m);
        for (int i = 0; i < m; ++i) t[i*i % m].push_back(i);
    }
    return t[residue];
}

// In a block [a,a+10], a prime p>11 has at most one multiple.
static bool witness(Wide a, U p) {
    U z = U(a % (p*p));
    U j = (p - z%p) % p;
    return j <= 10 && z+j != 0 && z+j != p*p;
}

static std::vector<int> primes;
static U tested = 0, late = 0, last = 0, rough = 0;
static void check(Wide a) {
    ++tested;
    if (witness(a,13) || witness(a,17) || witness(a,19) || witness(a,23) ||
        witness(a,29) || witness(a,31) || witness(a,37) || witness(a,41)) return;
    ++late;
    for (int p : primes) {
        if (p > 41 && witness(a,p)) {
            last = std::max(last, U(p));
            return;
        }
    }
    ++rough;
    // Remove small primes. A powerful remainder below 2^85 whose primes
    // exceed 2^17 must be a square or a cube.
    for (U j = 0; j <= 10; ++j) {
        Wide n = a+j;
        require(n > 0 && n < (Wide(1) << 85));
        for (int p : primes)
            while (n % p == 0) n /= p;
        U r = root(n);
        if (Wide(r)*r == n) continue;
        U t = std::cbrt(static_cast<double>(n));
        while (Wide(t)*t*t > n) --t;
        while (Wide(t+1)*(t+1)*(t+1) <= n) ++t;
        if (Wide(t)*t*t != n) return;
    }
    throw std::logic_error("unresolved width-eleven block");
}

static void large_centres(int residue, int j, int bits, int c) {
    constexpr U low = top - 11;
    const Wide bound = Wide(1) << bits;
    for (U b = 1; ; ++b) {
        U d = b / std::gcd(b, U(6));
        if (b % 6 == 0 && Wide(low) * root(d*d*d) > bound) break;
        if (std::gcd(b, U(c)) != 1) continue;
        Wide h = Wide(c) * b*b*b;
        U scale = root(d*d*d);
        Wide high = bound / scale;
        if (high < low || h > high) continue;
        int g = std::gcd(int(h % mod), mod);
        if (residue % g) continue;
        int m = mod / g;
        int target = (residue / g) * inverse(int((h/g) % m), m) % m;
        const auto& allowed = solutions(m, target);
        if (allowed.empty()) continue;
        U lo = root((low-1)/h) + 1, hi = root(high/h);
        for (int t : allowed) {
            U start = lo + (t + m - lo % m) % m;
            for (U x = start; x <= hi; x += m) check(h*x*x - j);
        }
    }
}

int main() {
    low_starts();
    for (int k = 3; k <= 10; ++k)
        for (int a = 0; a < 385; ++a) require(covered(a,k));
    std::vector<bool> composite(131073);
    for (int p = 2; p <= 131072; ++p) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (int t = p+p; t <= 131072; t += p) composite[t] = true;
    }
    int left = 0, keep = 0, maxbits = 0;
    for (int a = 0; a < mod; ++a) {
        if (covered(a,11)) continue;
        ++left;
        int j = 1;
        for (int i = 2; i < 10; ++i)
            if (ceiling_bits(a+i) < ceiling_bits(a+j)) j = i;
        int n = a+j, bits = ceiling_bits(n);
        maxbits = std::max(maxbits, bits);
        require(bits <= 84);
        if (bits <= 63) continue;
        ++keep;
        int c0 = (n % 4 == 2 ? 2 : 1) * (n % 3 == 0 && n % 9 ? 3 : 1);
        for (int s = 1; s <= 385; ++s)
            if (385 % s == 0 && n % s == 0) large_centres(n,j,bits,c0*s);
    }
    std::cout << "modulus " << mod << " uncovered " << left << " above_63 " << keep
              << " max_bits " << maxbits << "\ncandidates " << tested
              << " past_41 " << late << " largest_direct_prime " << last << " rough " << rough << '\n';
}
