#include "erdos404_cyclic_subset_bits.hpp"

#include <array>
#include <cstdint>
#include <iostream>
#include <span>

int main() {
    constexpr std::uint64_t prime = 257;
    constexpr std::uint64_t modulus = prime * prime * prime * prime;
    std::array<std::uint64_t, prime> weights{1};
    for (std::size_t offset = 1; offset < prime; ++offset) {
        const auto magnitude = weights[offset - 1] * (prime - offset) % modulus;
        weights[offset] = magnitude == 0 ? 0 : modulus - magnitude;
    }
    const std::span<const std::uint64_t> all(weights);
    const auto left = erdos404::first_complete(all.first(37), modulus);
    const auto right = erdos404::first_complete(all.subspan(128, 37), modulus);
    std::cout << "p^4=" << modulus << ": complete covers on the first " << left
              << " offsets from 0 and the first " << right << " offsets from 128.\n";
}
