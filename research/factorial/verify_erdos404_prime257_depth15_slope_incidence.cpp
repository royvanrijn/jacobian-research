#define main verify_depth15_palette_examples
#include "verify_erdos404_prime257_depth15_palette_targets.cpp"
#undef main

namespace {

constexpr unsigned bits_per_digit = std::bit_width(p - 1);
constexpr Word digit_mask = (Word{1} << bits_per_digit) - 1;

struct HoleSet {
    unsigned slope;
    Word count;
    std::vector<Word> cover;
};

std::array<std::vector<Word>, p> menus_by_slope(const std::vector<Record>& early,
                                              std::vector<Record> late,
                                              Word projection, Word inverse) {
    for (auto& [low, high] : late) {
        high = low / coarse;
        low %= coarse;
    }
    std::sort(late.begin(), late.end());
    late.erase(std::unique(late.begin(), late.end()), late.end());
    std::array<std::vector<Word>, p> by_slope;
    for (const auto& [value, slope] : early) {
        if (slope >= p) throw std::runtime_error("invalid early slope");
        const Word low = value % coarse;
        const Word need = (projection + coarse - low) % coarse;
        const auto first = std::lower_bound(late.begin(), late.end(), Record{need, 0});
        const auto stop = std::lower_bound(first, late.end(), Record{need + 1, 0});
        const Word carry = low + need >= coarse;
        for (auto it = first; it != stop; ++it) {
            by_slope[slope].push_back(Wide(inverse) * (value / coarse + (*it)[1] + carry) % order);
        }
    }
    for (auto& menu : by_slope) {
        std::sort(menu.begin(), menu.end());
        menu.erase(std::unique(menu.begin(), menu.end()), menu.end());
    }
    return by_slope;
}

std::vector<HoleSet> cover_sets(const std::vector<Word>& support,
                               const std::array<std::vector<Word>, p>& menus) {
    // These are the five fixed slope classes selected by the original calibration.
    std::vector<HoleSet> sets;
    for (unsigned slope : {57, 88, 227, 222, 78}) {
        std::vector<Word> covered(words);
        rotate_into(covered, support, menus[slope], 0, menus[slope].size());
        const Word count = holes(covered);
        std::cout << "Slope " << slope << ": " << menus[slope].size()
                  << " shifts, " << count << " base holes\n";
        sets.push_back({slope, count, std::move(covered)});
    }
    return sets;
}

std::vector<Word> projected_holes(const HoleSet& holeset) {
    std::vector<Word> result;
    result.reserve(holeset.count);
    for (Word i = 0; i < words; ++i) {
        Word absent = ~holeset.cover[i];
        while (absent) {
            const Word x = 64 * i + std::countr_zero(absent);
            absent &= absent - 1;
            if (x >= order) throw std::logic_error("unmasked final word");
            result.push_back(((x % coarse) << bits_per_digit) | (x / coarse));
        }
    }
    std::sort(result.begin(), result.end());
    return result;
}

Word mod_p(Word value) { return value % p; }

Word small_inverse(Word unit) {
    if (!unit) throw std::logic_error("first two slopes have equal translations");
    for (Word x = 1; x < p; ++x)
        if (mod_p(x * unit) == 1) return x;
    throw std::logic_error("slope difference has no inverse");
}

void check(const std::vector<HoleSet>& sets, Word unit) {
    const auto left = projected_holes(sets[0]);
    const auto right = projected_holes(sets[1]);
    const Word b0 = sets[0].slope, b1 = sets[1].slope;
    const Word inverse = small_inverse(mod_p((p + b0 - b1) * unit));
    std::vector<Word> prefixes(sets.size());
    prefixes[0] = p * left.size();
    Word i = 0, j = 0;
    while (i < left.size() && j < right.size()) {
        const Word l = left[i] >> bits_per_digit;
        const Word r = right[j] >> bits_per_digit;
        if (l < r) { ++i; continue; }
        if (l > r) { ++j; continue; }
        Word last = j;
        while (last < right.size() && (right[last] >> bits_per_digit) == l) ++last;
        do {
            const Word zl = left[i] & digit_mask;
            for (Word k = j; k < last; ++k) {
                ++prefixes[1];
                const Word zr = right[k] & digit_mask;
                const Word v = mod_p((p + zr - zl) * inverse);
                for (std::size_t z = 2; z < sets.size(); ++z) {
                    const Word digit = mod_p(zl + unit * (p + b0 - sets[z].slope) * v);
                    const Word base = l + coarse * digit;
                    if ((sets[z].cover[base / 64] >> (base % 64)) & 1) break;
                    ++prefixes[z];
                }
            }
            ++i;
        } while (i < left.size() && (left[i] >> bits_per_digit) == l);
        j = last;
    }
    for (std::size_t z = 0; z < sets.size(); ++z)
        std::cout << z + 1 << " slopes: " << prefixes[z] << " surviving pairs\n";
    if (prefixes != std::vector<Word>{1029849115, 1446886, 2811, 6, 0})
        throw std::runtime_error("independent incidence replay failed");
}

}

int main(int argc, char** argv) {
    static_assert(std::endian::native == std::endian::little);
    try {
        if (argc != 5) throw std::invalid_argument("expected bitmap, early and late palette, inverse unit");
        const auto support = primary(argv[1]);
        const Word inverse = std::stoull(argv[4]);
        if (inverse >= order || inverse % p == 0) throw std::invalid_argument("invalid inverse");
        check(cover_sets(support, menus_by_slope(read(argv[2]), read(argv[3]), 0, inverse)), inverse % p);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
