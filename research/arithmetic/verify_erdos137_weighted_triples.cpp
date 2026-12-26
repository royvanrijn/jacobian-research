// Restricted triples under the weighted height in ERDOS_137_WEIGHTED_TRIPLES.md.
// Compile with -fsanitize=signed-integer-overflow -fno-sanitize-recover=all.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <set>
#include <vector>

using I = __int128_t;
using Z = long long;
constexpr int small = (1 << 26) + 1;
constexpr I low = I(1) << 63;
static void check(bool ok) {
    if (!ok) std::abort();
}
static I power(I t, int r) {
    I z = 1;
    while (r--) z *= t;
    return z;
}
static Z root(I n, int r) {
    check(n >= 0);
    Z t = std::pow(double(n), 1.0 / r);
    while (power(t,r) > n) --t;
    while (power(t+1,r) <= n) ++t;
    return t;
}

// Enumerate all t with w(t) dividing the squarefree mask, allowing repeats.
static std::vector<bool> smooth_simple(int mask) {
    std::vector<bool> ok(small+2);
    for (Z c = 1; c <= mask; ++c) if (mask % c == 0)
        for (Z b = 1; c*b*b*b <= small+1; ++b) {
            Z t = c*b*b*b;
            for (Z j = 1; t*j*j <= small+1; ++j) ok[t*j*j] = true;
        }
    return ok;
}
static const auto neighbor = smooth_simple(6);
static void small_lists() {
    auto center = smooth_simple(30);
    std::vector<int> t, t5;
    for (int n = 2; n <= small; ++n)
        if (neighbor[n-1] && center[n] && neighbor[n+1])
            (neighbor[n] ? t : t5).push_back(n);
    check(t == std::vector<int>({2,3,49}) && t5 == std::vector<int>({5}));
    std::puts("small centers 2 3 49 / 5");
}

static std::vector<int> primes;
static bool lower_ok(I m) {
    check(0 < m && m < (I(1)<<80));
    for (int p : primes) {
        if (m % p) continue;
        m /= p;
        if (p > 3 && m % p) return false;
        while (m % p == 0) m /= p;
    }
    // Remaining primes exceed 2^16 and there are at most four with multiplicity.
    return power(root(m,2),2) == m || power(root(m,3),3) == m;
}

// theta^2 = e theta - t. Pairing is twice the Euclidean scalar product.
static Z e, t;
struct Point { I x, y; };
static Point operator+(Point u, Point v) { return {u.x+v.x, u.y+v.y}; }
static Point operator*(I k, Point u) { return {k*u.x, k*u.y}; }
static Point operator*(Point u, Point v) {
    return {u.x*v.x-t*u.y*v.y, u.x*v.y+u.y*v.x+e*u.y*v.y};
}
static Point conj(Point u) { return {u.x+e*u.y,-u.y}; }
static I pair2(Point u, Point v) {
    return 2*u.x*v.x+2*t*u.y*v.y+e*(u.x*v.y+u.y*v.x);
}
static I gcd128(I x, I y) {
    while (y) { I r = x%y; x = y; y = r; }
    return x < 0 ? -x : x;
}

struct Lattice {
    std::array<Point,4> ray;
    I index;
    I q2(Point u, Point v) const {
        I n = pair2(u,v);
        check(n % index == 0);
        return n/index;
    }
};

// Multiply the two generators of R or Rbar successively by a and z.
// Compute a triangular basis, then Gauss reduce to three acute cones.
static Lattice lattice(Z rho, Point r, Z a, Point z, int degree) {
    std::vector<Point> gens{{rho,0},r};
    for (int i = 0; i < degree; ++i) {
        auto last = gens.back();
        for (auto& u : gens) u = a*u;
        gens.push_back(last*z);
    }
    // Include all mixed products from the rational generator of R too.
    Point w{rho,0};
    for (int j = 1; j <= degree; ++j) {
        w = w*z;
        gens.push_back(power(a,degree-j)*w);
    }
    I idx = 0;
    for (auto u : gens) for (auto v : gens)
        idx = gcd128(idx,u.x*v.y-u.y*v.x);
    check(idx == rho*power(a,degree));
    Point v{0,0};
    for (auto u : gens) {
        while (u.y) {
            v = v + (- (v.y/u.y))*u;
            v.x %= idx;
            std::swap(v,u);
        }
    }
    check(v.y != 0 && idx % v.y == 0);
    if (v.y < 0) v = -1*v;
    Point u{idx/v.y,0};
    for (auto w1 : gens) {
        check(w1.y % v.y == 0);
        check((w1.x-w1.y/v.y*v.x) % u.x == 0);
    }
    for (;;) {
        if (pair2(u,u) > pair2(v,v)) std::swap(u,v);
        if (pair2(u,v) > 0) v = -1*v;
        I m = pair2(u,u), d = -pair2(u,v);
        if (2*d <= m) break;
        v = v + ((d+m/2)/m)*u;
    }
    return {{u,u+v,v,-1*u},idx};
}

static Z families, lattices, vectors, tests, high, matched, small_hits;
static std::set<I> candidates;
struct Family {
    Z s, b;
    I height;
    std::set<int> seen;
    void record(I n) {
        if (n < 2) return;
        check(n <= height && n % s == 0 && power(root(n/s,2),2) == n/s);
        if (n <= small) seen.insert(int(n));
        if (n <= low) return;
        ++high;
        if (n % (s*b*b)) return;
        ++matched;
        candidates.insert(n);
        check(!lower_ok(n-1));
    }
    void compare() const {
        std::set<int> brute;
        for (Z h = 1; s*h*h <= small; ++h) {
            Z n = s*h*h;
            if (n >= 2 && neighbor[n+1]) brute.insert(int(n));
        }
        check(seen == brute);
        small_hits += Z(brute.size());
    }
};

template<std::size_t n>
static auto left_half(std::array<I,n>& right) {
    std::array<I,n> left;
    for (std::size_t i = 0; i < n; ++i) {
        left[i] = right[0];
        for (std::size_t j = 0; j+1 < n-i; ++j) right[j] += right[j+1];
    }
    return left;
}

template<int r> struct Partners {
    using Form = std::array<I,r+1>;
    using Norm = std::array<I,3>;
    Family& family;
    I multiplier, limit;
    void test(I f, I q) const {
        if (f != 1 && f != -1) return;
        check(q > 0 && q%2 == 0 && q <= limit);
        family.record(multiplier*power(q/2,r)-1);
    }
    void interior(Form f, Norm q) const {
        for (;;) {
            ++tests;
            I middle = q[0]+2*q[1]+q[2];
            if (middle > limit) return;
            auto [lo,hi] = std::minmax_element(f.begin(),f.end());
            // With a single weak sign the middle has least absolute value.
            bool one_sign = *lo >= 0 || *hi <= 0;
            if (one_sign && (*lo < -1 || *hi > 1)) return;
            auto left = left_half(f);
            test(f[0],middle);
            if (one_sign && (f[0] < -1 || f[0] > 1)) return;
            auto first = left_half(q);
            if (first[0] < q[2]) { std::swap(first,q); std::swap(left,f); }
            interior(left,first);
        }
    }
};

template<int r>
static void search(Family& family, const Lattice& sh, const Lattice& other,
                   I den, Z rho, Z scale) {
    Z cut5 = root((family.height+1)/scale,5);
    for (int i = 0; i < 3; ++i) {
        Point a = sh.ray[i], b = sh.ray[i+1];
        for (Z j = 1; sh.q2(a,a)*j*j <= 2*cut5; ++j)
            for (Z k = 0;; ++k) {
                Point w = j*a+k*b;
                I q = sh.q2(w,w);
                if (q > 2*cut5) break;
                check(q > 0 && q%2 == 0);
                if (std::gcd(j,k) != 1 || std::gcd(Z(q/2),rho*family.s) != 1) continue;
                ++vectors;
                I mult = scale*power(q/2,5-r);
                Partners<r> partners{family,mult,2*root((family.height+1)/mult,r)};
                Point fixed = w*w;
                if (r == 2) fixed = fixed*w;
                for (int l = 0; l < 3; ++l) {
                    Point u = other.ray[l], v = other.ray[l+1];
                    typename Partners<r>::Norm norm{other.q2(u,u),other.q2(u,v),other.q2(v,v)};
                    if (norm[0] > partners.limit) continue;
                    check(norm[1] >= 0);
                    typename Partners<r>::Form form;
                    for (int z = 0; z <= r; ++z) {
                        auto p = fixed;
                        for (int f = 0; f < r; ++f) p = p*(f < z ? v : u);
                        check(p.x % den == 0 && p.y % den == 0);
                        form[z] = (e ? 2*p.x+p.y : p.x)/den;
                    }
                    partners.test(form[0],norm[0]);
                    partners.interior(form,norm);
                }
            }
    }
}

static bool ideal(Z a, Z x) {
    Z n = x*x+e*x+t;
    return n%a == 0 && std::gcd(std::gcd(a,2*x+e),n/a) == 1;
}
static void run(Z s, Z b, I height) {
    Family family{s,b,height,{}};
    ++families;
    for (Z delta = 1; delta <= 2; ++delta) {
        if (delta == 2 && s%4 != 3) continue;
        e = delta-1;
        t = (s+e)/(delta*delta);
        for (Z rho : {1,2,3,6}) for (Z y = 0; y < rho; ++y) {
            if (std::gcd(s,rho) != 1 || !ideal(rho,y)) continue;
            Point r{y,1};
            for (Z a = 1; 3*delta*delta*a*a <= 4*s; ++a)
                for (Z x = -(a+e)/2; 2*x+e <= a; ++x) {
                    if (!ideal(a,x) || x*x+e*x+t < a*a) continue;
                    Point z{x,1};
                    auto u = lattice(rho,conj(r),a,z,3);
                    auto v = lattice(rho,r,a,conj(z),2);
                    ++lattices;
                    I den = rho*rho*power(a,6);
                    search<3>(family,u,v,den,rho,rho*delta*delta);
                    search<2>(family,v,u,den,rho,rho*delta*delta);
                }
        }
    }
    family.compare();
}

int main() {
    small_lists();
    for (int p = 2; p < (1<<16); ++p) {
        bool prime = true;
        for (int j = 2; j*j <= p; ++j) if (p%j == 0) { prime = false; break; }
        if (prime) primes.push_back(p);
    }
    for (Z c : {1,2,3,6,5,10,15,30}) {
        Z start = families;
        for (Z b = 1; b < 10000; ++b) {
            if (std::gcd(b,c) != 1) continue;
            bool squarefree = true;
            for (Z j = 2; j*j <= b; ++j) if (b%(j*j) == 0) squarefree = false;
            if (!squarefree) continue;
            Z cost = 137 + (c%2 == 0 ? 153 : b%2 == 0 ? 49 : 207)
                         + (c%3 == 0 ? 243 : b%3 == 0 ? 78 : 329)
                         + (c%5 == 0 ? 114 : 0);
            Z d = b/std::gcd(b,6LL);
            I height = (I(1)<<((cost+9)/10))/root(d*d*d,2);
            if (height > low) run(c*b,b,height);
        }
        std::printf("c %lld families %lld\n",c,families-start);
        std::fflush(stdout);
    }
    check(candidates.size() == 9);
    for (I n : candidates)
        std::printf("center %lld%09lld\n",Z(n/1000000000),Z(n%1000000000));
    std::printf("total %lld lattices %lld vectors %lld cones %lld\n"
                "direct matches %lld high %lld divisible %lld\n",
                families,lattices,vectors,tests,small_hits,high,matched);
}
