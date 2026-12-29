// Exact low bits for LEHMER_E8_INCIDENCES.md. No eigenvalue tables.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Row = std::array<U, 5>;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

U power(U a, int k) {
    U n = 1;
    while (k-- > 0) n *= a;
    return n;
}

U inverse(U a) {
    require(a % 2, "even denominator");
    U x = 1;
    for (int j = 0; j < 6; ++j) x *= 2 - a*x;
    require(x*a == 1, "inverse");
    return x;
}

U divide(U x, int shift) {
    require((x >> shift) << shift == x, "inexact power of two division");
    return x >> shift;
}

bool prime(U p) {
    for (U j = 2; j <= p/j; ++j) if (p % j == 0) return false;
    return p > 1;
}

U sigma(U n, int k) {
    U s = 0;
    for (U d = 1; d <= n; ++d) if (n % d == 0) s += power(d, k);
    return s;
}

// Both complex coordinates have integral real and imaginary parts.
// Even total squared length is exactly the D4 condition.
struct Shells {
    std::vector<U> count, fourth, eighth, odd_divisors;
    explicit Shells(U n) : count(2*n+1), fourth(2*n+1),
                            eighth(2*n+1), odd_divisors(n+1) {
        for (U d = 1; d <= n; d += 2)
            for (U i = d; i <= n; i += d) odd_divisors[i] += d;
        for (U x = 0; x*x <= 2*n; ++x) {
            for (U y = 0; x*x+y*y <= 2*n; ++y) {
                U a = x*x-y*y, b = 2*x*y, c = a*a-b*b, d = 2*a*b;
                U i = x*x+y*y, m = (x ? 2 : 1)*(y ? 2 : 1);
                count[i] += m;
                fourth[i] += m*c;
                eighth[i] += m*(c*c-d*d);
            }
        }
    }

    std::array<U,2> moments(U n) const {
        U six = 0, eight = 0;
        for (U i = 0; i <= 2*n; ++i) {
            const U j = 2*n-i;
            six += fourth[i]*(i-5*j)*count[j];
            eight += eighth[i]*count[j];
        }
        // Divide by -96 and 80, retaining at least 59 bits.
        return {divide(six,5)*inverse(U(0)-3), divide(eight,4)*inverse(5)};
    }

    U branch(U n) const {
        U g = 0;
        for (U b = 1; 4*b < n; b += 2)
            g += odd_divisors[n-4*b]*odd_divisors[b];
        return g;
    }

    U tau(U n) const {
        require(n%2 == 1, "odd index required");
        U t = power(n,4)*odd_divisors[n];
        for (U b = 2; b < n; b += 2) {
            const U a = n-b, ab = a*b;
            U harmonic = power(n,4)-14*n*n*ab+42*ab*ab;
            t += 24*odd_divisors[a]*odd_divisors[b]*harmonic;
        }
        return t;
    }

    Row row(U p) const {
        require(prime(p) && (p+1)%16384 == 0, "prime progression");
        auto [c,d] = moments(p);
        U g = branch(p), h = (128*g-1-power(p,3))*inverse(7);
        U u = (p+1)/16384, v = divide(g,4);
        c = divide(c,13);
        d = divide(d,13);
        U t = divide(tau(p),14);
        require((372*u-144*v-605*p*c+137*d-4*t)%65536 == 0, "E1");
        U a = inverse(0-p);
        Row z = {u,divide(h,11)*a,c*power(a,3),d*power(a,4),t*power(a,5)};
        require((372*u-144*(7*z[1]+24*u)+605*z[2]+137*z[3]-4*z[4])%65536 == 0,
                "calibration functional");
        return z;
    }
};

void small(const Shells& s) {
    require(!prime(1) && !prime(49) && prime(7), "trial division");
    require(s.branch(7) == 4 && s.tau(7) == U(0)-16744, "shell seven");
    const U f8[] = {302,358,416,342,270,486,510,310};
    const U f10[] = {358,430,32,62,134,238,278,350,96,96};
    // Product identities in the note, independently of the angular sums.
    U f[81]{}, a[81]{1}, c[81]{}, d[81]{}, e[81]{1};
    for (int n = 1; n <= 80; ++n) {
        f[n] = sigma(n,3) - (n%2 ? 0 : sigma(n/2,3));
        e[n] = (n%2 ? 0 : 240*sigma(n/2,3))-16*f[n];
        a[n] = 24*s.odd_divisors[n];
        for (int i = 1; i <= n; ++i) c[n] += f[i]*e[n-i];
        for (int i = 1; i <= n; ++i) d[n] += c[i]*a[n-i];
        auto [x,y] = s.moments(n);
        require((x-c[n])%(U(1)<<59) == 0 && (y-d[n])%(U(1)<<59) == 0,
                "angular sums");
        if (n%2) {
            U t = 0;
            for (int i = 1; i <= n; ++i) t += c[i]*e[n-i];
            require(t == s.tau(n), "D1 vs (2)");
        }
        if (n%8 != 5) continue;
        if (n <= 64)
            require(x%512 == f8[n/8] && x%512 == sigma(n,7)%512, "weight 8");
        require(y%512 == f10[n/8] && y%512 == sigma(n,9)%512, "weight 10");
    }
    require(c[3] == 12 && d[3] == U(0)-156, "Frobenius at three");
}

U determinant(const std::array<Row,4>& z) {
    U sum = 0;
    std::array<int,4> perm = {0,1,2,3};
    do {
        U term = 1;
        for (int i = 0; i < 4; ++i) {
            term *= z[i][perm[i]];
            for (int j = 0; j < i; ++j) if (perm[j] > perm[i]) term = 0-term;
        }
        sum += term;
    } while (std::next_permutation(perm.begin(),perm.end()));
    return sum;
}

int main() {
    const U primes[] = {81919,131071,245759,671743};
    const Row expected[] = {
        {5,47823,2665,53551,28736}, {8,24640,17776,16784,46296},
        {15,29173,9059,58789,34616}, {41,5874,64608,12048,38377}
    };
    const Shells s(primes[3]);
    small(s);
    std::array<Row,4> z;
    for (int i = 0; i < 4; ++i) {
        z[i] = s.row(primes[i]);
        std::cout << primes[i];
        for (int j = 0; j < 5; ++j) {
            U r = z[i][j]%65536;
            require(r == expected[i][j], "calibration row");
            std::cout << ' ' << r;
        }
        std::cout << '\n';
    }
    require(determinant(z)%262144 == 131072, "index valuation");
    std::cout << "Sturm rows and four calibrations passed, v2(det) = 17\n";
}
