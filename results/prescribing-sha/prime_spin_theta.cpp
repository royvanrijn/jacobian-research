// Count one representative per pair +/- in a ternary Gross lattice.
// Input n <= 10^12. All discriminants and products below are < 10^16.
// The floating-point square root only seeds the checked integer root.
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Z = std::int64_t;
struct Form { Z weight, a, b, c, A, B, C; };

Z root(Z d) {
    assert(d >= 0);
    Z r = std::sqrt(static_cast<double>(d));
    while (r*r > d) --r;
    while ((r+1)*(r+1) <= d) ++r;
    return r;
}

Z count(const Form& f, Z n) {
    auto [weight, a, b, c, A, B, C] = f;
    if (std::gcd(a,c) > std::gcd(a,b)) {
        std::swap(b,c);
        std::swap(A,C);
    }
    const Z D = A*C - B*B;
    assert(a > 0 && a <= 200 && std::abs(b) <= 200 && std::abs(c) <= 200);
    assert(A > 0 && A <= 1000 && C > 0 && C <= 1000 && D == 4*a);
    assert(n > 0 && n <= 1000000000000LL);
    // l=a*x+b*y+c*z. Choose one of its two nonzero residues.
    Z start = 1;
    while (start < 431 && (start*start - a*n) % 431) ++start;
    assert(start < 431);
    Z h = root(a*n), res = 0;
    for (Z l = start - 431*((h+start)/431); l <= h; l += 431) {
        const Z m = (a*n-l*l)/431;
        // A*y^2 + 2*B*y*z + C*z^2 = m, l=b*y+c*z mod a.
        const Z bound = root(C*m/D);
        const Z g = std::gcd(a,c), step = g/std::gcd(b,g);
        Z y = -bound;
        while (y < -bound+step && (l-b*y) % g) ++y;
        if (y == -bound+step) continue;
        for (; y <= bound; y += step) {
            Z s = C*m - D*y*y;
            if ((s&2) || (s&7)==5 || (s&15)==8 || (s&15)==12) continue;
            Z t = root(s);
            if (t*t != s) continue;
            for (Z u : {t,-t}) {
                if ((u-B*y)%C == 0 && (l-b*y-c*((u-B*y)/C))%a == 0) ++res;
                if (!t) break;
            }
        }
    }
    return weight*res;
}

int main() {
    int k;
    std::cin >> k;
    std::vector<Form> forms(k);
    for (auto& f : forms)
        std::cin >> f.weight >> f.a >> f.b >> f.c >> f.A >> f.B >> f.C;
    Z n;
    while (std::cin >> n) {
        Z ans = 0;
        for (auto& f : forms) ans += count(f,n);
        std::cout << n << " " << ans << '\n';
    }
}
