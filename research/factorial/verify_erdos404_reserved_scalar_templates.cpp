#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
constexpr Word p = 257;
constexpr Word p3 = p*p*p;
constexpr Word p4 = p3*p;
constexpr Word p5 = p4*p;
constexpr Word p7 = p5*p*p;
constexpr unsigned base_sites = 37;
constexpr std::array<unsigned,12> excluded{0,1,4,9,43,115,143,165,199,211,234,256};

std::array<std::vector<Word>,3> template_weights() {
    std::array<std::vector<Word>,3> groups;
    Word weight = 1;
    unsigned rank = 0;
    for (unsigned j = 0; j < p; ++j) {
        if (j != 0) {
            const auto part = Word(__uint128_t(weight)*(p-j) % p7);
            weight = part ? p7-part : 0;
        }
        if (!std::binary_search(excluded.begin(), excluded.end(), j))
            groups[(rank++)%groups.size()].push_back(weight);
    }
    return groups;
}

std::vector<Word> sums(const std::vector<Word>& weights, unsigned begin,
                       unsigned end, Word modulus) {
    std::vector<Word> result(Word{1} << (end-begin));
    for (Word i = 1; i < result.size(); ++i) {
        const unsigned bit = std::countr_zero(i);
        result[i] = (result[i & (i-1)] + weights[begin+bit]) % modulus;
    }
    return result;
}

void add_rotation(std::vector<Word>& old, std::vector<Word>& next, Word shift) {
    if (shift == 0) return;
    const Word left_words = shift / 64;
    const unsigned left_bits = shift % 64;
    const Word right_words = (p4-shift) / 64;
    const unsigned right_bits = (p4-shift) % 64;
    for (Word i = 0; i < old.size(); ++i) {
        Word value = old[i];
        if (i >= left_words) value |= old[i-left_words] << left_bits;
        if (left_bits && i > left_words) value |= old[i-left_words-1] >> (64-left_bits);
        if (i+right_words < old.size()) value |= old[i+right_words] >> right_bits;
        if (right_bits && i+right_words+1 < old.size())
            value |= old[i+right_words+1] << (64-right_bits);
        next[i] = value;
    }
    next.back() &= (Word{1} << (p4 % 64))-1;
    old.swap(next);
}

void check_base(const std::vector<Word>& weights, unsigned group) {
    std::vector<Word> old((p4+63)/64), next(old.size());
    for (Word x : sums(weights, 0, 16, p4)) old[x/64] |= Word{1} << (x%64);
    for (unsigned j = 16; j < base_sites; ++j) add_rotation(old, next, weights[j]%p4);
    Word occupied = 0;
    for (Word word : old) occupied += std::popcount(word);
    if (occupied != p4) throw std::runtime_error("A depth-four base has a missing residue.");
    std::cout << "Base " << group << ": " << occupied << " distinct low residues\n";
}

template <Word guard>
void sort_lists(std::vector<Word>& left, std::vector<Word>& right) {
    std::sort(left.begin(), left.end(), [](Word a, Word b) { return a%guard < b%guard; });
    std::sort(right.begin(), right.end(), [](Word a, Word b) { return a%guard > b%guard; });
}

template <Word guard, class Visit>
void join(const std::vector<Word>& left, const std::vector<Word>& right,
          Word target, Visit visit) {
    const auto split = std::lower_bound(right.begin(), right.end(), target,
                                         [](Word a, Word b) { return a%guard > b; });
    auto lo = left.begin();
    auto hi = lo;
    const auto visit_range = [&](auto first, auto last, Word translate) {
        for (auto k = first; k != last; ++k) {
            const Word needed = translate-*k%guard;
            while (lo != left.end() && *lo%guard < needed) ++lo;
            if (hi < lo) hi = lo;
            while (hi != left.end() && *hi%guard == needed) ++hi;
            for (auto l = lo; l != hi; ++l) visit(*l+*k);
        }
    };
    // Both ranges give an increasing list of requested low residues.
    visit_range(split, right.end(), target);
    visit_range(right.begin(), split, target+guard);
}

void check_fifth_digit(const std::vector<Word>& weights, unsigned group) {
    const unsigned middle = (base_sites+weights.size())/2;
    auto left = sums(weights, base_sites, middle, p5);
    auto right = sums(weights, middle, weights.size(), p5);
    sort_lists<p4>(left, right);
    std::array<bool,p> high{};
    Word matches = 0;
    join<p4>(left, right, 0, [&](Word value) {
        high[value%p5/p4] = true;
        ++matches;
    });
    if (!std::all_of(high.begin(), high.end(), [](bool covered) { return covered; }))
        throw std::runtime_error("A depth-five palette has a missing digit.");
    std::cout << "Palette " << group << ": " << matches << " matches, all " << p << " digits\n";
}

std::vector<Word> restricted_half(const std::vector<Word>& weights,
                                   unsigned begin, unsigned middle,
                                   unsigned end, bool reflect) {
    auto left = sums(weights, begin, middle, p7);
    auto right = sums(weights, middle, end, p7);
    sort_lists<p3>(left, right);
    std::vector<Word> result;
    for (Word value = 0; value < 16; ++value) {
        const Word target = reflect ? (p3-value)%p3 : value;
        join<p3>(left, right, target, [&](Word sum) { result.push_back(sum%p7); });
    }
    return result;
}

void check_two_extra_digits(const std::vector<Word>& weights) {
    auto left = restricted_half(weights, 0, 20, 40, false);
    auto right = restricted_half(weights, 40, 60, weights.size(), true);
    sort_lists<p5>(left, right);
    std::array<bool,p*p> high{};
    Word matches = 0;
    join<p5>(left, right, 0, [&](Word value) {
        high[value%p7/p5] = true;
        ++matches;
    });
    if (!std::all_of(high.begin(), high.end(), [](bool covered) { return covered; }))
        throw std::runtime_error("The depth-seven palette has a missing value.");
    std::cout << "Pool 2: " << left.size() << " and " << right.size() << " half masks, "
              << matches << " matches, all " << p*p << " high values\n";
}

int main() {
    const auto groups = template_weights();
    for (unsigned group = 0; group < groups.size(); ++group) {
        check_base(groups[group], group);
        check_fifth_digit(groups[group], group);
    }
    check_two_extra_digits(groups[2]);
}
