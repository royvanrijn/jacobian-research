#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word prime = 257;
constexpr Word coarse_mod = prime * prime;
constexpr Word full_mod = coarse_mod * prime;
constexpr Word prefix_mod = full_mod * prime;
constexpr unsigned suffix_bits = 18;
constexpr Word suffix_mask_count = Word{1} << suffix_bits;
constexpr unsigned first_layer_bits = 26;
constexpr std::array<unsigned, 9> anchors{4, 9, 43, 115, 143, 165, 199, 211, 234};

std::string decimal(Wide n) {
    std::string answer;
    do {
        answer.push_back(char('0' + n % 10));
        n /= 10;
    } while (n);
    std::reverse(answer.begin(), answer.end());
    return answer;
}

Word inverse(Word x) {
    Word power = full_mod - coarse_mod - 1;
    Word result = 1;
    while (power) {
        if (power & 1) result = result * x % full_mod;
        x = x * x % full_mod;
        power >>= 1;
    }
    return result;
}

std::vector<Word> sums(const std::vector<Word>& weights, Word modulus) {
    std::vector<Word> output{0};
    output.reserve(Word{1} << weights.size());
    for (Word w : weights) {
        const auto count = output.size();
        for (std::size_t i = 0; i < count; ++i) {
            output.push_back((output[i] + w) % modulus);
        }
    }
    return output;
}

std::vector<std::uint32_t> carry_counts(unsigned u) {
    std::array<Word, prime + 1> weights{1};
    for (Word j = 1; j <= prime; ++j) {
        const Word factor = (full_mod * u + prefix_mod - 2 * prime + j) % prefix_mod;
        weights[j] = Word(Wide(weights[j - 1]) * factor % prefix_mod);
    }
    std::vector<Word> anchor_weights;
    for (unsigned j : anchors) anchor_weights.push_back(weights[j]);
    std::array<bool, prime> covered{};
    for (Word s : sums(anchor_weights, prefix_mod)) covered[s % prime] = true;
    if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
        throw std::runtime_error("incomplete first-layer anchor coverage");
    }
    if (weights[prime] % prime || weights[prime] % coarse_mod == 0) {
        throw std::runtime_error("incorrect factorial multiplier valuation");
    }
    const Word multiplier_inverse = inverse(weights[prime] / prime);
    std::vector<Word> free_weights;
    for (unsigned j = 0; free_weights.size() < first_layer_bits; ++j) {
        if (!std::binary_search(anchors.begin(), anchors.end(), j)) {
            free_weights.push_back(weights.at(j));
        }
    }
    const auto middle = free_weights.begin() + first_layer_bits / 2;
    // Both halves enumerate physical masks. Retain the pairs in the common low class zero.
    std::array<std::vector<Word>, prime> right;
    for (Word s : sums({middle, free_weights.end()}, prefix_mod)) {
        right[s % prime].push_back(s);
    }
    std::vector<std::uint32_t> counts(full_mod);
    for (Word left : sums({free_weights.begin(), middle}, prefix_mod)) {
        for (Word r : right[(prime - left % prime) % prime]) {
            const Word corrected = (2 * prefix_mod - left - r) % prefix_mod;
            if (corrected % prime) throw std::runtime_error("incorrect low-digit correction");
            counts[corrected / prime * multiplier_inverse % full_mod]++;
        }
    }
    return counts;
}

std::vector<std::uint32_t> reflected_suffix_counts() {
    std::vector<Word> weights{1};
    for (Word j = 1; j < suffix_bits; ++j) {
        weights.push_back(weights.back() * (full_mod - prime + j) % full_mod);
    }
    std::vector<std::uint32_t> counts(full_mod);
    for (Word s : sums(weights, full_mod)) counts[(full_mod - s) % full_mod]++;
    return counts;
}

mpz_class pack(const std::vector<std::uint32_t>& counts) {
    mpz_class output;
    mpz_import(output.get_mpz_t(), counts.size(), -1, sizeof(counts.front()),
               0, 0, counts.data());
    return output;
}

void check(unsigned u, const mpz_class& suffix) {
    const auto carry = carry_counts(u);
    Word carry_count = 0;
    for (Word n : carry) carry_count += n;
    const mpz_class product = pack(carry) * suffix;
    std::vector<std::uint32_t> coefficients(2 * full_mod);
    mpz_export(coefficients.data(), nullptr, -1, sizeof(coefficients.front()),
               0, 0, product.get_mpz_t());
    std::vector<Word> coarse(coarse_mod);
    Wide fine_square = 0;
    Word total = 0;
    for (Word j = 0; j < full_mod; ++j) {
        const Word count = Word(coefficients[j]) + coefficients[j + full_mod];
        fine_square += Wide(count) * count;
        coarse[j % coarse_mod] += count;
        total += count;
    }
    if (total != carry_count * suffix_mask_count) throw std::runtime_error("incorrect product mass");
    Wide coarse_square = 0;
    for (Word n : coarse) coarse_square += Wide(n) * n;
    if (full_mod * fine_square < coarse_mod * coarse_square) {
        throw std::runtime_error("negative fine Fourier mass");
    }
    const Wide numerator = full_mod * fine_square - coarse_mod * coarse_square;
    const Wide denominator = Wide(total) * total;
    std::cout << "u=" << u << " carry masks " << carry_count
              << ", full square " << decimal(fine_square)
              << ", coarse square " << decimal(coarse_square)
              << ", weighted fine mass " << decimal(numerator) << "/" << decimal(denominator)
              << ", passes principal threshold " << (numerator * (prime - 1) < denominator)
              << '\n';
    if (numerator * (prime - 1) >= denominator) throw std::runtime_error("threshold failed");
}
}

int main(int argc, char** argv) {
    unsigned first = 0;
    unsigned end = prime;
    if (argc == 2) {
        const std::string_view input(argv[1]);
        const auto parsed = std::from_chars(input.data(), input.data() + input.size(), first);
        if (parsed.ec != std::errc{} || parsed.ptr != input.data() + input.size() || first >= prime) {
            std::cerr << "u must be an integer from 0 to 256\n";
            return 2;
        }
        end = first + 1;
    } else if (argc != 1) {
        std::cerr << "usage: " << argv[0] << " [u]\n";
        return 2;
    }
    const auto suffix_counts = reflected_suffix_counts();
    const Word max_count = *std::max_element(suffix_counts.begin(), suffix_counts.end());
    // No coefficient of the convolution can reach the base 2^32 of the packed product.
    if (max_count * (Word{1} << first_layer_bits) > std::numeric_limits<std::uint32_t>::max()) {
        throw std::runtime_error("packed digit bound exceeded");
    }
    std::vector<Word> suffix_support(coarse_mod);
    for (Word j = 0; j < full_mod; ++j) suffix_support[j % coarse_mod] += (suffix_counts[j] != 0);
    const Word max_fibre = *std::max_element(suffix_support.begin(), suffix_support.end());
    std::cout << "max suffix mask multiplicity " << max_count
              << ", largest suffix fine fibre " << max_fibre << '\n';
    if (max_fibre == prime) throw std::runtime_error("auxiliary already has a full fine fibre");
    const auto suffix = pack(suffix_counts);
    for (unsigned u = first; u < end; ++u) check(u, suffix);
}
