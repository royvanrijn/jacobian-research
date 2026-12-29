// Finite arithmetic checks for LEHMER_SUPERSINGULAR_INTERSECTIONS.md, S2-S5.
// No input files or modular form coefficients.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint32_t;
using Residue = std::uint16_t;
using Exact = __int128_t;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// F4 = F2[w]/(w^2+w+1), in the basis (1,w).
int product(int a, int b) {
    int t = (b & 1) ? a : 0;
    if (b & 2) t ^= ((a << 1) ^ ((a & 2) ? 7 : 0));
    return t;
}

using Weights = std::array<int, 7>;
Weights weights(bool hexacode) {
    constexpr int matrix[3][3] = {{1,1,1},{1,2,3},{1,3,2}};
    Weights result{};
    for (int code = 0; code < 64; ++code) {
        const int x[3] = {code & 3, (code >> 2) & 3, code >> 4};
        int weight = 0;
        for (int i = 0; i < 3; ++i) {
            int y = 0;
            for (int j = 0; j < 3; ++j)
                y ^= product(hexacode ? matrix[i][j] : int(i == j), x[j]);
            weight += (x[i] != 0) + (y != 0);
        }
        ++result[weight];
    }
    return result;
}

constexpr int limit = 63;
using Poly = std::array<Exact, 2 * limit + 1>; // exponents in half-units

Exact sigma(int n, int j) {
    Exact s = 0;
    for (int d = 1; d <= n; ++d) {
        if (n % d) continue;
        Exact power = 1;
        for (int i = 0; i < j; ++i) power *= d;
        s += power;
    }
    return s;
}

Poly counts(const Weights& w) {
    Poly zero{}, unit{}, total{};
    zero[0] = 1;
    for (int i = 1; i <= 2 * limit; ++i) {
        int odd = i;
        while (odd % 2 == 0) odd /= 2;
        if (i % 2) unit[i] = 8 * sigma(i, 1);
        else zero[i] = 24 * sigma(odd, 1);
    }
    for (int h = 0; h <= 6; ++h) {
        if (!w[h]) continue;
        Poly p{};
        p[0] = w[h];
        for (int j = 0; j < 6; ++j) {
            const Poly& factor = (j < h) ? unit : zero;
            Poly next{};
            for (int i = 0; i <= 2 * limit; ++i)
                for (int b = 0; b + i <= 2 * limit; ++b)
                    next[i+b] += p[i] * factor[b];
            p = next;
        }
        for (int i = 0; i <= 2 * limit; ++i) total[i] += p[i];
    }
    return total;
}

void small_counts() {
    const auto w0 = weights(false), wh = weights(true);
    require(w0 == Weights{1,0,9,0,27,0,27}, "split enumerator");
    require(wh == Weights{1,0,0,0,45,0,18}, "hexacode enumerator");
    const auto r0 = counts(w0), rh = counts(wh);
    require(r0[2] == 720 && rh[2] == 144, "degree one");
    for (int n = 1; n <= limit; n += 2) {
        Exact x = 0, y = 0, z = 0;
        for (int b = 1; 2*b < n; ++b) {
            x += sigma(n-2*b, 3) * sigma(b, 7);
            if (4*b < n) {
                y += sigma(n-4*b, 7) * sigma(b, 3);
                z += sigma(n-4*b, 3) * sigma(b, 7);
            }
        }
        const Exact l = 119*sigma(n, 3) + 16*sigma(n, 7);
        const Exact j = 9*x - 8*y - 128*z;
        const Exact diff = r0[2*n] - rh[2*n];
        require(diff % 576 == 0 && 135*(diff/576) == l - 480*j, "binary sum");
    }
    std::cout << "PASS both enumerators, degree one, odd degrees 1 through 63\n";
}

bool prime(Word n) {
    if (n < 2) return false;
    for (Word i = 2; i <= n/i; ++i)
        if (n % i == 0) return false;
    return true;
}

void joint_survivor() {
    // All products and accumulators here use unsigned reduction mod 2^32.
    // Store low 16 bits of the divisor sums. Multiplying J by 480 recovers
    // the required residue mod 2^21 without a lift of the high bits.
    constexpr Word p = 22642687;
    static_assert(p + 1 == 691u * (1u << 15));
    require(prime(p) && !prime(691u*691u), "trial division");
    std::vector<Residue> s(p), t(p);
    for (Word d = 1; d < p; ++d) {
        const Word cube = d*d*d, seventh = cube*cube*d;
        for (Word i = d; i < p; i += d) {
            s[i] = Residue(s[i] + cube);
            t[i] = Residue(t[i] + seventh);
        }
    }
    Word x = 0, y = 0, z = 0;
    for (Word b = 1; 2*b < p; ++b)
        x += Word(s[p-2*b]) * t[b];
    for (Word b = 1; 4*b < p; ++b) {
        y += Word(t[p-4*b]) * s[b];
        z += Word(s[p-4*b]) * t[b];
    }
    const Word j = Residue(9*x - 8*y - 128*z);
    require(Residue(x) == 2048 && Residue(y) == 45440 &&
            Residue(z) == 14976 && j == 31744, "summand residues");
    const Word cube = p*p*p;
    const Word l = 119*(1 + cube) + 16*(1 + cube*cube*p);
    const Word difference = (l - 480*j) % (1u << 21);
    require(j % 2048 == 1024 && difference == 983040 &&
            difference % (1u << 17) == (1u << 16), "cancellation depth");
    std::cout << "PASS p=" << p << " (X,Y,Z',J) mod 65536 = "
              << Residue(x) << " " << Residue(y) << " " << Residue(z) << " "
              << j << ", L-480J mod 2^21 = " << difference << "\n";
}

int main() {
    small_counts();
    joint_survivor();
}
