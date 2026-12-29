// Finite checks for LEHMER_BRANCH_PRECISION.md. No eigenvalue tables.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Low = std::uint16_t;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

bool prime(Word n) {
    if (n < 2) return false;
    for (Word i = 2; i <= n/i; ++i)
        if (n % i == 0) return false;
    return true;
}

Word power(Word a, int k) {
    Word r = 1;
    while (k-- > 0) r *= a;
    return r;
}

Word divisor_sum(Word n, int k) {
    Word s = 0;
    for (Word i = 1; i <= n; ++i)
        if (n % i == 0) s += power(i, k);
    return s;
}

Word direct_pairs(Word p) {
    Word g = 0;
    for (Word b = 1; 4*b < p; b += 2)
        g += divisor_sum(b, 1)*divisor_sum(p-4*b, 1);
    return g;
}

// p = 8n-1. For b = 2i+1, the other norm is 8(n-1-i)+3.
// Visiting odd multiples of d in each residue class gives both sums.
Word pairs(Word p) {
    require(p % 8 == 7, "need degree seven modulo eight");
    const Wide n = (Wide(p)+1)/8;
    std::vector<Low> odd(n), three(n);
    for (Wide d = 1; d < p; d += 2) {
        for (Wide i = d/2; i < n; i += d)
            odd[i] = Low(odd[i]+d);
        // d is its own inverse mod 8.
        for (Wide i = d*((3*d)%8)/8; i < n; i += d)
            three[i] = Low(three[i]+d);
    }
    Word g = 0;
    for (Wide i = 0; i < n; ++i) g += Word(odd[i])*three[n-1-i];
    return g % 4096;
}

void small() {
    // h = U - 32 V(q)V(q^2), tested on the full Sturm range for level 16.
    for (Word n = 1; n <= 8; n += 2) {
        Word u = divisor_sum(n, 3), h = u;
        for (Word b = 1; 2*b < n; b += 2)
            h -= 32*divisor_sum(n-2*b, 1)*divisor_sum(b, 1);
        require(128*direct_pairs(n) == (n%4 == 1 ? u-h : u+7*h), "level 16");
    }
    for (Word n = 7; n <= 255; n += 8)
        require(pairs(n) == direct_pairs(n)%4096, "pair sieve");
    require(!prime(1) && !prime(691*691) && prime(7), "trial division");
}

// Coefficient of f^3 by nondecreasing triples. Intermediate arithmetic
// modulo 2^32 suffices for every requested output.
Word triple(Word p) {
    std::vector<Word> f(p);
    for (Word d = 1; d < p; ++d)
        for (Word i = d; i < p; i += 2*d) f[i] += d*d*d;
    Word sum = 0;
    for (Word i = 1; 3*i <= p; ++i) {
        for (Word j = i; 2*j <= p-i; ++j) {
            Word k = p-i-j;
            Word m = (i == k) ? 1 : (i == j || j == k) ? 3 : 6;
            sum += m*f[i]*f[j]*f[k];
        }
    }
    return sum;
}

void trace_congruence() {
    // All nonautomatic rows of the projection to 5 modulo 8, bound 96.
    constexpr Word f3[] = {4,4,0,4,4,4,4,4,0,0,8,0};
    constexpr Word s11[] = {14,6,0,6,14,6,14,6,0,0,12,0};
    for (Word n = 5; n <= 96; n += 8) {
        Word f = triple(n)%16, s = divisor_sum(n, 11)%16;
        require(f == f3[n/8] && s == s11[n/8], "trace table");
        require((f+2*s)%16 == 0, "discriminant congruence");
    }
}

void calibrate(Word p, Word expected_g, Word expected_t) {
    require(prime(p) && (p+1)%8192 == 0, "calibration domain");
    Word g = pairs(p);
    Word t = (1 + power(p, 11) - 176896*triple(p)) % (1u << 22);
    require(g == expected_g && t == 8192*expected_t, "calibration data");
    require((75*((p+1)/8192) + 2*169*(g/16))%512 == expected_t, "calibration");
    std::cout << "p=" << p << " g mod 4096 = " << g
              << " T/8192 mod 512 = " << t/8192 << '\n';
}

int main() {
    small();
    trace_congruence();
    require(triple(3) == 1 && triple(7) == 11178, "triple controls");
    calibrate(8191, 0, 75);
    calibrate(73727, 2064, 245);
    constexpr Word p = 407568383;
    static_assert(p+1 == 36*691*16384);
    require(prime(p), "example prime");
    Word g = pairs(p);
    Word d = (75*((p+1)/16384) + 169*(g/16))%256;
    require(g == 192 && d == 208 && d%8 == 0, "new exclusion");
    std::cout << "PASS p=" << p << " g mod 4096 = " << g
              << " T/16384 mod 256 = " << d << '\n';
}
