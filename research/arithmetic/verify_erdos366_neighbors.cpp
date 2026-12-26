// Neighbours of fourth-full integers and cubes. See ERDOS_366_FULL_NEIGHBORS.md.
// Use -fsanitize=signed-integer-overflow -fno-sanitize-recover=all.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

using I = __int128_t;
using Z = long long;
constexpr int limit = 1 << 17;
static std::vector<int> primes;

static void check(bool ok) {
    if (!ok) std::abort();
}
static I power(I t, int e) {
    I v = 1;
    while (e--) v *= t;
    return v;
}
static Z root(I n, int e) {
    Z x = std::pow(double(n),1.0/e);
    while (power(x,e) > n) --x;
    while (power(x+1,e) <= n) ++x;
    return x;
}

static bool powerful(I n) {
    check(n >= 1 && n <= (I(1)<<68));
    for (int p : primes) {
        if (p >= (1<<14)) break;
        if (n%p) continue;
        n /= p;
        if (n%p) return false;
        while (n%p == 0) n /= p;
    }
    // With at most four factors left, the only nonempty powerful
    // multiplicity patterns are 2, 3, 4 and 2+2.
    return power(root(n,2),2) == n || power(root(n,3),3) == n;
}

static Z fourth_count;
static void fourth(I a, std::size_t first) {
    constexpr I top = I(1)<<68;
    if (a > 1) {
        ++fourth_count;
        check(!powerful(a-1) && !powerful(a+1));
    }
    for (std::size_t i = first; i < primes.size(); ++i) {
        I p = primes[i], q = power(p,4);
        if (q > (top-1)/a) break;
        for (I v = q*a; v < top; v *= p) fourth(v,i+1);
    }
}

static Z candidates[2], hits[2];
static const Z max_z = root((I(1)<<88)-1,3);
static void cubes(Z t, std::size_t first) {
    for (int i = 0; i < 2; ++i) {
        int sign = 2*i-1;
        Z z = t-sign;
        if (z < 2 || z > max_z) continue;
        ++candidates[i];
        I q = I(z)*z-sign*z+1;
        check(I(t)*q == power(z,3)+sign);
        if (t%3 == 0) {
            check(q%9 == 3);
            q /= 3;
        }
        if (powerful(q)) {
            ++hits[i];
            check(sign == 1 && (z == 2 || z == 23));
            std::printf("cube hit z %lld sign %d\n",z,sign);
        }
    }
    for (std::size_t i = first; i < primes.size(); ++i) {
        Z p = primes[i], q = p == 3 ? p : p*p;
        if (q > (max_z+1)/t) {
            if (p == 2) continue;  // 3 is allowed to exponent one
            break;
        }
        for (Z v = q*t; v <= max_z+1; v *= p) cubes(v,i+1);
    }
}

int main() {
    std::vector<bool> composite(limit+1);
    for (int p = 2; p <= limit; ++p) if (!composite[p]) {
        primes.push_back(p);
        for (int j = p+p; j <= limit; j += p) composite[j] = true;
    }
    check(power(limit,4) == (I(1)<<68) && I(limit)*limit > max_z+1);
    fourth(1,0);
    std::printf("fourth-full %lld hits 0\n",fourth_count);
    cubes(1,0);
    check(hits[0] == 0 && hits[1] == 2);
    std::printf("max_z %lld candidates %lld %lld hits %lld %lld\n",
                max_z,candidates[0],candidates[1],hits[0],hits[1]);
}
