#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int prime = 257;
constexpr int modulus = prime * prime * prime;
constexpr int early_sites = 192;
constexpr int late_sites = prime - early_sites;
constexpr int witness_cap = 24;
constexpr int retry_count = 12;

int main() {
    std::array<int, prime> weight{};
    weight[0] = 1;
    for (int j = 1; j < prime; ++j) {
        weight[j] = static_cast<int>(
            std::int64_t(weight[j-1]) * (modulus - prime + j) % modulus);
    }

    auto scan_four_site_masks = [&](auto record) {
        for (int a = 0; a < early_sites; ++a) {
            for (int b = a+1; b < early_sites; ++b) {
                const int ab = (weight[a] + weight[b]) % modulus;
                const auto first = std::uint32_t(a) | (std::uint32_t(b) << 8);
                for (int c = b+1; c < early_sites; ++c) {
                    const int abc = (ab + weight[c]) % modulus;
                    const auto third = first | (std::uint32_t(c) << 16);
                    for (int d = c+1; d < early_sites; ++d) {
                        record((abc + weight[d]) % modulus,
                               third | (std::uint32_t(d) << 24));
                    }
                }
            }
        }
    };
    std::vector<std::uint32_t> starts(modulus+1);
    scan_four_site_masks([&](int sum, std::uint32_t) { ++starts[sum+1]; });
    for (int sum = 0; sum < modulus; ++sum) starts[sum+1] += starts[sum];
    if (starts.back() != 54'870'480) return 1;

    std::vector<std::uint32_t> masks(starts.back());
    {
        auto positions = starts;
        scan_four_site_masks([&](int sum, std::uint32_t mask) {
            masks[positions[sum]++] = mask;
        });
    }

    std::array<int, retry_count> attempts{};
    std::array<int, early_sites> used_at_target{};
    auto find_witnesses = [&](int target, std::uint32_t seed, int stamp) {
        int matched = 0;
        for (int shift = 0; shift < late_sites && matched < witness_cap; ++shift) {
            const int late = early_sites + (shift + int(seed % late_sites)) % late_sites;
            const int residue = (target - weight[late] + modulus) % modulus;
            const auto first = starts[residue];
            const auto size = starts[residue+1] - first;
            if (size == 0) continue;
            auto offset = (seed + std::uint32_t(late)) % size;
            for (std::uint32_t visit = 0; visit < size; ++visit) {
                const auto mask = masks[first+offset];
                if (++offset == size) offset = 0;
                const std::array<unsigned,4> sites{
                    mask & 255u, (mask >> 8) & 255u,
                    (mask >> 16) & 255u, mask >> 24};
                if (std::any_of(sites.begin(), sites.end(), [&](unsigned site) {
                    return used_at_target[site] == stamp;
                })) continue;
                for (auto site : sites) used_at_target[site] = stamp;
                ++matched;
                break;
            }
        }
        return matched;
    };
    for (int target = 0; target < modulus; ++target) {
        std::uint32_t seed = std::uint32_t(target)*0x9E3779B9u;
        int matched = 0;
        for (int pass = 0; pass < retry_count && matched < witness_cap; ++pass) {
            ++attempts[pass];
            matched = find_witnesses(target, seed, retry_count*target+pass+1);
            seed = seed*1664525u + 1013904223u;
        }
        if (matched < witness_cap) {
            std::cerr << "A target lacks enough disjoint masks: " << target << "\n";
            return 1;
        }
    }
    std::cout << "Targets: " << modulus << "; " << witness_cap
              << " disjoint five-site masks for each target\n";
    for (int pass = 0; pass < retry_count; ++pass) {
        std::cout << "pass " << pass << ": " << attempts[pass] << "\n";
    }
}
