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
constexpr std::array<unsigned, 9> anchors{4, 9, 43, 115, 143, 165, 199, 211, 234};

struct Layout {
    Word prefix_guard;
    unsigned first_layer_bits;
    unsigned suffix_bits;
    unsigned suffix_start;
};

constexpr Layout depth3{prime, 26, 18, 0};
constexpr Layout depth4{coarse_mod, 35, 25, 37};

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
    x %= full_mod;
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

template<typename Callback>
void visit_guarded(const std::vector<Word>& weights, Word modulus, Word guard,
                   Callback callback) {
    const auto middle = weights.begin() + weights.size() / 2;
    std::vector<std::vector<Word>> right(guard);
    for (Word s : sums({middle, weights.end()}, modulus)) right[s % guard].push_back(s);
    for (Word left : sums({weights.begin(), middle}, modulus)) {
        for (Word r : right[(guard - left % guard) % guard]) {
            const Word negative_sum = (2 * modulus - left - r) % modulus;
            if (negative_sum % guard) throw std::runtime_error("incorrect low-digit guard");
            callback(negative_sum / guard);
        }
    }
}

std::vector<std::uint32_t> carry_counts(unsigned u, const Layout& layout) {
    const Word prefix_mod = full_mod * layout.prefix_guard;
    std::array<Word, prime + 1> weights{1};
    for (Word j = 1; j <= prime; ++j) {
        const Word factor = ((prefix_mod / prime) * u + prefix_mod - 2 * prime + j) % prefix_mod;
        weights[j] = Word(Wide(weights[j - 1]) * factor % prefix_mod);
    }
    if (weights[prime] % prime || weights[prime] % coarse_mod == 0) {
        throw std::runtime_error("incorrect factorial multiplier valuation");
    }
    const Word multiplier_inverse = inverse(weights[prime] / prime);
    if ((weights[prime] / prime) * multiplier_inverse % full_mod != 1) {
        throw std::runtime_error("incorrect factorial multiplier inverse");
    }
    std::vector<Word> free_weights;
    if (layout.prefix_guard == prime) {
        std::vector<Word> anchor_weights;
        for (unsigned j : anchors) anchor_weights.push_back(weights[j]);
        std::array<bool, prime> covered{};
        for (Word s : sums(anchor_weights, prefix_mod)) covered[s % prime] = true;
        if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
            throw std::runtime_error("incomplete first-layer anchor coverage");
        }
        for (unsigned j = 0; free_weights.size() < layout.first_layer_bits; ++j) {
            if (!std::binary_search(anchors.begin(), anchors.end(), j)) {
                free_weights.push_back(weights.at(j));
            }
        }
    } else {
        // The verified arbitrary 125-site alphabet covers the two guard digits.
        for (unsigned j = 125; free_weights.size() < layout.first_layer_bits; ++j) {
            free_weights.push_back(weights.at(j));
        }
    }
    std::vector<std::uint32_t> counts(full_mod);
    visit_guarded(free_weights, prefix_mod, layout.prefix_guard,
                  [&](Word x) { counts[x * multiplier_inverse % full_mod]++; });
    return counts;
}

std::vector<std::uint32_t> reflected_suffix_counts(const Layout& layout) {
    const Word suffix_guard = layout.prefix_guard / prime;
    const Word modulus = full_mod * suffix_guard;
    std::vector<Word> weights;
    Word weight = 1;
    for (Word j = 0; j < layout.suffix_start + layout.suffix_bits; ++j) {
        if (j >= layout.suffix_start) weights.push_back(weight);
        weight = Word(Wide(weight) * (modulus - prime + j + 1) % modulus);
    }
    std::vector<std::uint32_t> counts(full_mod);
    visit_guarded(weights, modulus, suffix_guard, [&](Word x) { counts[x]++; });
    return counts;
}

void check_depth4_witness_pool() {
    mpz_class mask = (mpz_class(1) << full_mod) - 1;
    mpz_class support = 1;
    Word weight = 1;
    for (Word j = 0; j < 29; ++j) {
        const mpz_class shifted = ((support << weight) & mask) | (support >> (full_mod - weight));
        support |= shifted;
        weight = weight * (full_mod - prime + j + 1) % full_mod;
    }
    if (support != mask) throw std::runtime_error("incomplete terminal witness coverage");
}

mpz_class pack(const std::vector<std::uint32_t>& counts) {
    mpz_class output;
    mpz_import(output.get_mpz_t(), counts.size(), -1, sizeof(counts.front()),
               0, 0, counts.data());
    return output;
}

void check(unsigned u, const Layout& layout, const mpz_class& suffix, Word suffix_mask_count,
           Word max_suffix_count) {
    const auto carry = carry_counts(u, layout);
    Word carry_count = 0;
    for (Word n : carry) carry_count += n;
    // The convolution coefficients must fit one base-2^32 digit.
    if (max_suffix_count * carry_count > std::numeric_limits<std::uint32_t>::max()) {
        throw std::runtime_error("packed digit bound exceeded");
    }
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
    Layout layout = depth3;
    int arg = 1;
    if (argc > arg && std::string_view(argv[arg]) == "--depth4") {
        layout = depth4;
        ++arg;
    }
    unsigned first = 0;
    unsigned end = prime;
    if (argc == arg + 1) {
        const std::string_view input(argv[arg]);
        const auto parsed = std::from_chars(input.data(), input.data() + input.size(), first);
        if (parsed.ec != std::errc{} || parsed.ptr != input.data() + input.size() || first >= prime) {
            std::cerr << "u must be an integer from 0 to 256\n";
            return 2;
        }
        end = first + 1;
    } else if (argc != arg) {
        std::cerr << "usage: " << argv[0] << " [--depth4] [u]\n";
        return 2;
    }
    if (layout.prefix_guard == coarse_mod) check_depth4_witness_pool();
    const auto suffix_counts = reflected_suffix_counts(layout);
    const Word max_count = *std::max_element(suffix_counts.begin(), suffix_counts.end());
    Word suffix_mask_count = 0;
    std::vector<Word> suffix_support(coarse_mod);
    for (Word j = 0; j < full_mod; ++j) {
        suffix_support[j % coarse_mod] += (suffix_counts[j] != 0);
        suffix_mask_count += suffix_counts[j];
    }
    const Word max_fibre = *std::max_element(suffix_support.begin(), suffix_support.end());
    std::cout << "max suffix mask multiplicity " << max_count
              << ", largest suffix fine fibre " << max_fibre << '\n';
    if (max_fibre == prime) throw std::runtime_error("auxiliary already has a full fine fibre");
    const auto suffix = pack(suffix_counts);
    for (unsigned u = first; u < end; ++u) {
        check(u, layout, suffix, suffix_mask_count, max_count);
    }
}
