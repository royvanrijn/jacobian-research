// Second search for Erdős #939. Bound all three terms by 2^74-1.
// No input files or prime tables. All products use signed 128-bit arithmetic.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Int = __int128_t;
using Count = std::uint64_t;
using List = std::vector<Int>;

// Generate u^4 v^5 w^6 z^7, with no squarefreeness or coprimality tests.
void generate(List& values, Int limit, Int value = 1, int exponent = 7) {
    for (Int base = 1; ; ++base) {
        Int product = value;
        for (int i = 0; i < exponent; ++i) product *= base;
        if (product > limit) return;
        if (exponent == 4) values.push_back(product);
        else generate(values, limit, product, exponent - 1);
    }
}

Int magnitude(Int x) { return x < 0 ? -x : x; }

bool coprime(Int x, Int y) {
    x = magnitude(x);
    y = magnitude(y);
    while (y) {
        Int r = x % y;
        x = y;
        y = r;
    }
    return x == 1;
}

// Each filter is necessary only. Always confirm membership by binary search.
struct Filter {
    std::vector<Count> bits;
    explicit Filter(int logSize) : bits(Count(1) << (logSize - 6)) {}
    void add(Count k) { bits[(k / 64) % bits.size()] |= Count(1) << (k % 64); }
    bool has(Count k) const { return (bits[(k / 64) % bits.size()] >> (k % 64)) & 1; }
};

struct Result {
    Count pairs, sums, hits;
};

Result scan(const List& values) {
    std::array<List, 8> groups;
    List even;
    Filter low(26), high(28);
    for (Int n : values) {
        if (n % 2) {
            unsigned r = n % 16;
            if (r < 8) groups[r].push_back(n);
            else groups[16 - r].push_back(-n);
        } else {
            if (n % 16) throw std::logic_error("invalid even input");
            even.push_back(n);
            low.add(n >> 4);
            high.add(n >> 30);
        }
    }
    Count pairs = 0, sums = 0, hits = 0;
    for (auto& group : groups) {
        if (group.empty()) continue;
        std::sort(group.begin(), group.end());
        const auto size = group.size();
        pairs += size * (size - 1) / 2;
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:sums,hits)
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                Int d = group[i] - group[j];
                if (!low.has(d >> 4) || !high.has(d >> 30)) continue;
                if (!std::binary_search(even.begin(), even.end(), d)) continue;
                ++sums;
                if (coprime(group[i], group[j])) ++hits;
            }
        }
    }
    return {pairs, sums, hits};
}

int main() {
    // Synthetic inputs test a sum, both signs of a difference and rejection
    // of the nonprimitive 625 + 50000 = 50625. Only these controls relax fullness.
    for (const List& values : {List{7, 9, 16}, List{1, 16, 17}, List{15, 16, 31}}) {
        if (scan(values).hits != 1) return 1;
    }
    auto control = scan({625, 50000, 50625});
    if (control.sums != 1 || control.hits != 0) return 1;

    for (int height : {42, 74}) {
        List values;
        generate(values, (Int(1) << height) - 1);
        std::sort(values.begin(), values.end());
        values.erase(std::unique(values.begin(), values.end()), values.end());
        if (values.size() != (height == 42 ? 9325 : 3144682)) return 1;
        auto r = scan(values);
        std::cout << "height < 2^" << height << " values " << values.size()
                  << " pairs " << r.pairs << " sums " << r.sums
                  << " coprime " << r.hits << std::endl;
        if (r.hits != 0) return 1;
        if (height == 42 && (r.pairs != 879339 || r.sums != 2966)) return 1;
        if (height == 74 && (r.pairs != 83809794470 || r.sums != 2040859)) return 1;
    }
}
