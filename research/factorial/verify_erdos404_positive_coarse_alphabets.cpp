#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int prime = 257;
constexpr int two_digit_modulus = prime * prime;
constexpr int three_digit_modulus = two_digit_modulus * prime;
constexpr int absent = prime;

std::array<int, prime> layer_weights(int modulus) {
    std::array<int, prime> weights{};
    weights[0] = 1;
    for (int site = 1; site < prime; ++site) {
        const auto product = std::int64_t(weights[site - 1]) * (site - prime);
        weights[site] = static_cast<int>((product % modulus + modulus) % modulus);
    }
    return weights;
}

struct PairMask {
    int first;
    int second;
    int residue;
};

bool check_two_digits() {
    constexpr int witnesses = 48;
    const auto weights = layer_weights(two_digit_modulus);
    std::vector<std::vector<PairMask>> buckets(two_digit_modulus);
    std::vector<PairMask> masks;
    auto add = [&](int first, int second, int residue) {
        PairMask mask{first, second, residue};
        masks.push_back(mask);
        buckets[residue].push_back(mask);
    };
    add(absent, absent, 0);
    for (int first = 0; first < prime; ++first) {
        add(first, absent, weights[first]);
        for (int second = first + 1; second < prime; ++second) {
            add(first, second, (weights[first] + weights[second]) % two_digit_modulus);
        }
    }

    const int mask_count = static_cast<int>(masks.size());
    for (int target = 1; target < two_digit_modulus; ++target) {
        std::array<bool, prime + 1> used{};
        int count = 0;
        // Rotate the list order between targets. Only exact representatives count.
        int next = 12731 * target % mask_count;
        for (int visited = 0; visited < mask_count && count < witnesses; ++visited) {
            const auto& left = masks[next];
            next = (next + 1) % mask_count;
            if (used[left.first] || used[left.second]) {
                continue;
            }
            const auto complement = (target + two_digit_modulus - left.residue)
                                    % two_digit_modulus;
            auto blocked = [&](int site) {
                return site != absent
                    && (used[site] || site == left.first || site == left.second);
            };
            for (const auto& right : buckets[complement]) {
                if (blocked(right.first) || blocked(right.second)) {
                    continue;
                }
                for (int site : {left.first, left.second, right.first, right.second}) {
                    if (site != absent) {
                        used[site] = true;
                    }
                }
                ++count;
                break;
            }
        }
        if (count < witnesses) {
            std::cerr << "Two-digit target " << target << " has only "
                      << count << " disjoint witnesses\n";
            return false;
        }
    }
    std::cout << "two digits: " << two_digit_modulus - 1
              << " nonzero targets, " << witnesses
              << " disjoint witnesses of at most four sites per target\n";
    return true;
}

std::uint64_t choose_five(int size) {
    std::uint64_t count = 1;
    for (int factor = 1; factor <= 5; ++factor) {
        count = count * static_cast<std::uint64_t>(size - factor + 1)
                      / static_cast<std::uint64_t>(factor);
    }
    return count;
}

bool check_three_digits() {
    const auto weights = layer_weights(three_digit_modulus);
    std::array<std::uint64_t, 2> collisions{};
    std::array<int, 2> sizes{};
    auto sum = [](int left, int right) {
        const int joined = left + right;
        return joined < three_digit_modulus ? joined : joined - three_digit_modulus;
    };
    for (int parity = 0; parity < 2; ++parity) {
        std::vector<int> sites;
        for (int site = parity; site < prime; site += 2) {
            sites.push_back(weights[site]);
        }
        const int size = static_cast<int>(sites.size());
        sizes[parity] = size;
        std::vector<std::uint32_t> histogram(three_digit_modulus);
        for (int i = 0; i < size; ++i) {
            for (int j = i + 1; j < size; ++j) {
                const int two = sum(sites[i], sites[j]);
                for (int k = j + 1; k < size; ++k) {
                    const int three = sum(two, sites[k]);
                    for (int l = k + 1; l < size; ++l) {
                        const int four = sum(three, sites[l]);
                        for (int m = l + 1; m < size; ++m) {
                            ++histogram[sum(four, sites[m])];
                        }
                    }
                }
            }
        }
        std::uint64_t total = 0;
        for (auto count : histogram) {
            total += count;
            collisions[parity] += std::uint64_t(count) * count;
        }
        if (total != choose_five(size)) {
            std::cerr << "Incorrect number of five-site masks\n";
            return false;
        }
        std::cout << "three digits, pool " << parity << ": " << size
                  << " sites, " << total << " masks, " << collisions[parity]
                  << " ordered colliding pairs\n";
    }
    constexpr int deletions = 15;
    auto lower_support = [&](int parity, int deleted) {
        const auto remaining = choose_five(sizes[parity] - deleted);
        const auto pairs = collisions[parity];
        return (remaining * remaining + pairs - 1) / pairs;
    };
    std::uint64_t minimum = 2 * std::uint64_t(three_digit_modulus);
    for (int even = 0; even <= deletions; ++even) {
        minimum = std::min(minimum,
                           lower_support(0, even) + lower_support(1, deletions - even));
    }
    if (minimum <= three_digit_modulus) {
        std::cerr << "Insufficient support after deletions: " << minimum << "\n";
        return false;
    }
    std::cout << "three digits: minimum certified support sum " << minimum
              << " after " << deletions << " deletions\n";
    return true;
}

int main() {
    return check_two_digits() && check_three_digits() ? 0 : 1;
}
