#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int prime = 257;
constexpr int layer = prime * prime;
constexpr std::uint64_t modulus = std::uint64_t(layer) * layer;
constexpr int words = (layer + 63) / 64;
constexpr std::uint64_t last_word = (std::uint64_t{1} << (layer % 64)) - 1;

struct Digits {
    int low;
    int high;
};

int main() {
    // The verified first bank is indexed by its unique low label.
    // The sentinel modulus marks an absent label.
    std::array<int, layer> first_high{};
    for (int low = 0; low < layer; ++low) {
        std::uint64_t value;
        if (!(std::cin >> value) || value > modulus
            || (value < modulus && value % layer != std::uint64_t(low))) {
            return 2;
        }
        first_high[low] = value == modulus ? -1 : int(value / layer);
    }

    std::vector<Digits> second;
    second.reserve(layer);
    for (int j = 0; j < layer; ++j) {
        std::uint64_t value;
        if (!(std::cin >> value) || value >= modulus) {
            return 2;
        }
        second.push_back({int(value % layer), int(value / layer)});
    }

    std::array<int, 22> shifts{};
    for (int &shift : shifts) {
        if (!(std::cin >> shift) || shift < 0 || shift >= layer) {
            return 2;
        }
    }

    int largest = 0;
    int largest_at_zero = 0;
    int smallest_row = layer;
    std::uint64_t missing = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(max:largest,largest_at_zero) reduction(min:smallest_row) reduction(+:missing)
#endif
    {
        std::vector<int> counts(layer);
        std::array<std::uint64_t, words + 2> row{};
        std::array<std::uint64_t, words> covered{};
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int target_low = 0; target_low < layer; ++target_low) {
            std::fill(counts.begin(), counts.end(), 0);
            row.fill(0);
            covered.fill(0);
            int row_size = 0;
            for (const Digits &value : second) {
                const int difference = target_low - value.low;
                const int carry = difference < 0;
                const int complement = difference + carry * layer;
                const int high = first_high[complement];
                if (high == -1) {
                    continue;
                }
                const int sum_high = high + value.high + carry;
                const int target_high = sum_high - (sum_high >= layer) * layer;
                const int count = ++counts[target_high];
                if (count == 1) {
                    row[target_high / 64] |= std::uint64_t{1} << (target_high % 64);
                    ++row_size;
                }
                largest = std::max(largest, count);
                if (target_low == 0) {
                    largest_at_zero = std::max(largest_at_zero, count);
                }
            }
            smallest_row = std::min(smallest_row, row_size);
            // Append the first 64 bits for a two-word read across the wrap.
            for (int i = 0; i < 64; ++i) {
                if ((row[0] >> i) & 1) {
                    const int index = layer + i;
                    row[index / 64] |= std::uint64_t{1} << (index % 64);
                }
            }

            int hits = 0;
            for (int shift : shifts) {
                int start = (layer - shift) % layer;
                for (int j = 0; j < words; ++j) {
                    const std::uint64_t mask = j == words - 1 ? last_word : ~std::uint64_t{0};
                    if (covered[j] != mask) {
                        const int offset = start % 64;
                        std::uint64_t lifted = row[start / 64] >> offset;
                        if (offset > 0) {
                            lifted |= row[start / 64 + 1] << (64 - offset);
                        }
                        lifted &= mask & ~covered[j];
                        covered[j] |= lifted;
                        hits += std::popcount(lifted);
                    }
                    start = (start + 64) % layer;
                }
                if (hits == layer) {
                    break;
                }
            }
            missing += layer - hits;
        }
    }

    std::cout << "maximum pairs per p^16 class=" << largest
              << ", at low complement zero=" << largest_at_zero << '\n';
    std::cout << "smallest unshifted row=" << smallest_row
              << ", holes after 22 late shifts=" << missing << '\n';
    return !(largest == 13 && largest_at_zero == 1 && smallest_row == 41350
             && missing == 0);
}
