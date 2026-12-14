// Enumerate four-term powerful progressions as (first term, step).
// g++ -O3 -std=c++17 -fopenmp verify_powerful_progressions.cpp -o ap4
// OMP_NUM_THREADS=8 ./ap4 1000000000000 > pairs.txt
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using U = std::uint64_t;
using Pair = std::pair<U, U>;

int main(int argc, char **argv) {
    if (argc != 2 && argc != 3) return 2;
    const U X = std::stoull(argv[1]);
    // The limit also ensures that all products and differences below fit in U.
    const bool endpoints = argc == 3 && std::string(argv[2]) == "endpoints";
    if (!X || X > 1000000000000ULL || (argc == 3 && !endpoints)
        || (endpoints && X > 1000000000ULL)) return 2;
    std::vector<U> full;
    for (U y = 1; y*y*y <= X; ++y) {
        const U cube = y*y*y;
        for (U x = 1; x*x*cube <= X; ++x) full.push_back(x*x*cube);
    }
    std::sort(full.begin(), full.end());
    full.erase(std::unique(full.begin(), full.end()), full.end());

    // In the default search this bit table is only a filter. Confirm every
    // hit on both remaining entries against the sorted list, without hashing.
    const U mask = endpoints ? (1ULL<<30)-1 : (1ULL<<25)-1;
    std::vector<U> bits((mask+1)/64);
    for (U x : full) bits[(x & mask)/64] |= U(1) << (x%64);
    auto hit = [&](U x) { return (bits[(x & mask)/64] >> (x%64)) & 1; };
    auto exact = [&](U x) { return std::binary_search(full.begin(), full.end(), x); };
    std::vector<Pair> pairs;
    #pragma omp parallel
    {
        std::vector<Pair> local;
        #pragma omp for schedule(dynamic,64)
        for (std::size_t i = 0; i < full.size(); ++i) {
            U a = full[i];
            if (endpoints) {
                // Both endpoints are prescribed. The table is exact for X<=10^9.
                for (std::size_t j = i+1; j < full.size(); ++j) {
                    U diff = full[j]-a;
                    if (diff%3) continue;
                    U d = diff/3;
                    if (hit(a+d) && hit(a+2*d)) local.emplace_back(a,d);
                }
            } else {
                const U last = a+(X-a)/3;
                for (std::size_t j = i+1; j < full.size() && full[j] <= last; ++j) {
                    U d = full[j]-a;
                    U c = a+2*d, b = c+d;
                    if (hit(c) && hit(b) && exact(c) && exact(b)) local.emplace_back(a,d);
                }
            }
        }
        #pragma omp critical
        pairs.insert(pairs.end(),local.begin(),local.end());
    }
    std::sort(pairs.begin(),pairs.end());
    std::cerr << "X=" << X << " powerful=" << full.size() << " A4=" << pairs.size() << '\n';
    for (auto [a,d] : pairs) std::cout << a << ' ' << d << '\n';
    return std::cout ? 0 : 1;
}
