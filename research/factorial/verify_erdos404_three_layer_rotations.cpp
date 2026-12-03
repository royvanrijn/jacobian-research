#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

namespace {

constexpr unsigned p = 41;
constexpr std::array<unsigned, 6> anchors{0, 2, 3, 4, 5, 10};

unsigned power(unsigned n) {
    unsigned result = 1;
    while (n--) result *= p;
    return result;
}

struct Difference {
    unsigned residue;
    Word count;
};

std::vector<Difference> difference_law(const std::vector<unsigned>& weights, unsigned modulus) {
    std::vector<Difference> law{{0, 1}};
    for (unsigned w : weights) {
        const auto old_size = law.size();
        law.reserve(3 * old_size);
        for (std::size_t i = 0; i < old_size; ++i) {
            const auto [residue, count] = law[i];
            law.push_back({(residue + w) % modulus, count});
            law.push_back({(residue + modulus - w) % modulus, count});
            law[i].count *= 2;
        }
    }
    std::sort(law.begin(), law.end(), [](const auto& a, const auto& b) {
        return a.residue < b.residue;
    });
    std::vector<Difference> compressed;
    for (const auto& entry : law) {
        if (!compressed.empty() && compressed.back().residue == entry.residue)
            compressed.back().count += entry.count;
        else
            compressed.push_back(entry);
    }
    return compressed;
}

using Buckets = std::vector<std::vector<Difference>>;

Buckets by_residue(const std::vector<Difference>& law, unsigned modulus) {
    Buckets result(modulus);
    for (const auto& entry : law) result[entry.residue % modulus].push_back(entry);
    return result;
}

unsigned opposite(unsigned residue, unsigned modulus) {
    return (modulus - residue % modulus) % modulus;
}

// For the two rotations, the extra top digit is s*y+t*z, where y and z
// are the first unit digits of the two rotated signed mask differences.
constexpr unsigned index(unsigned y, unsigned z, unsigned upper) {
    return (y * p + z) * p + upper;
}

std::vector<Word> top_histogram(
    const std::array<std::vector<Difference>, 3>& layers, unsigned q) {
    const unsigned fold = q / (p * p * p);
    const auto middle = by_residue(layers[1], p);
    const auto last = by_residue(layers[2], fold);
    std::vector<Word> histogram(p * p * p);
    for (const auto& [x, nx] : layers[0]) {
        if (x % p) continue;
        for (const auto& [y, ny] : middle[opposite(x / p, p)]) {
            const unsigned quotient = (x / p + y) / p;
            for (const auto& [z, nz] : last[opposite(quotient, fold)]) {
                const unsigned upper = (quotient + z) / fold % p;
                histogram[index(y % p, z % p, upper)] += nx * ny * nz;
            }
        }
    }
    return histogram;
}

// A separate convolution at the full coarser modulus validates the
// unrotated denominator and the signed alias histogram.
Word coarse_collision(const std::array<std::vector<unsigned>, 3>& weights, unsigned q) {
    std::vector<Word> counts(q), next(q);
    counts[0] = 1;
    unsigned stride = 1;
    for (const auto& layer : weights) {
        for (unsigned w : layer) {
            w = Word(w) * stride % q;
            unsigned plus = w, minus = opposite(w, q);
            for (unsigned x = 0; x < q; ++x) {
                next[x] = 2 * counts[x] + counts[plus] + counts[minus];
                if (++plus == q) plus = 0;
                if (++minus == q) minus = 0;
            }
            counts.swap(next);
        }
        stride *= p;
    }
    return counts[0];
}

void inspect(unsigned group, unsigned u, unsigned conductor, bool balanced) {
    if (group >= 4 || u >= p * p || (conductor != 4 && conductor != 5))
        throw std::invalid_argument("group, boundary or conductor outside calibration");
    constexpr unsigned width = 3 * p;
    const unsigned q = power(conductor), low_q = q / p;
    const Word boundary = Word(u) * power(3) % q;
    std::array<std::vector<unsigned>, 3> weights;
    unsigned w = 1;
    for (unsigned j = 0, index = 0; j < width; ++j) {
        if (j % p == 0) index = 0;
        if (j) w = Word(w) * (q + boundary + j - width) % q;
        if (std::binary_search(anchors.begin(), anchors.end(), j % p)) continue;
        const unsigned layer = j / p, divisor = power(layer);
        if ((index++ + (balanced ? layer : 0)) % 4 != group) continue;
        if (w % divisor || w / divisor % p == 0)
            throw std::logic_error("wrong valuation layer");
        weights[layer].push_back(w / divisor);
    }
    unsigned sites = 0;
    std::array<std::vector<Difference>, 3> laws;
    for (unsigned i = 0; i < laws.size(); ++i) {
        sites += weights[i].size();
        laws[i] = difference_law(weights[i], q / power(i));
    }

    const auto histogram = top_histogram(laws, q);
    const Word coarse = std::accumulate(histogram.begin(), histogram.end(), Word(0));
    if (coarse != coarse_collision(weights, low_q))
        throw std::logic_error("coarse sign count differs");
    const Wide denominator = Wide(1) << (2 * sites);
    const Wide low = Wide(low_q) * coarse;
    std::vector<Wide> numerators;
    for (unsigned s = 0; s < p; ++s) {
        for (unsigned t = 0; t < p; ++t) {
            Word high = 0;
            for (unsigned y = 0; y < p; ++y)
                for (unsigned z = 0; z < p; ++z)
                    high += histogram[index(y, z, opposite(s * y + t * z, p))];
            if (Wide(q) * high < low) throw std::logic_error("negative shell mass");
            numerators.push_back(Wide(q) * high - low);
        }
    }

    const Wide exact = numerators.front();
    std::sort(numerators.begin(), numerators.end());
    const auto estimate = [denominator](Wide numerator) {
        return static_cast<long double>(numerator) / static_cast<long double>(denominator);
    };
    const Wide diagonal = Wide(q) << sites;
    const Wide lower_bound = diagonal > low ? diagonal - low : 0;
    if (!balanced && conductor == 5 && group == 3 && u == 1) {
        if (exact * 1000000 <= denominator * 6690300 ||
            exact * 1000000 >= denominator * 6690302 || lower_bound <= denominator)
            throw std::logic_error("exact reference mass or diagonal obstruction differs");
    }
    const auto rank = std::lower_bound(numerators.cbegin(), numerators.cend(), exact)
        - numerators.cbegin();
    const auto below_one = std::lower_bound(numerators.cbegin(), numerators.cend(), denominator)
        - numerators.cbegin();
    if (u <= 1 && !balanced && conductor == 4 && 3 * numerators.back() >= denominator)
        throw std::logic_error("a fourth shell rotation exceeds one third");
    if (u <= 1 && !balanced && conductor == 5 && group == 3 &&
        (5 * lower_bound <= 28 * denominator || below_one != 0))
        throw std::logic_error("the diagonal lower bound did not exclude all rotations");
    if (u <= 1 && balanced && conductor == 5 && sites == 26 &&
        (2 * numerators.front() <= 3 * denominator || numerators.back() >= 2 * denominator))
        throw std::logic_error("balanced 26-site rotation mass leaves the stated interval");
    std::cout << std::setprecision(12)
              << "ell=" << conductor << " group=" << group << " u=" << u << " sites=" << sites
              << " balanced=" << balanced << " genuine=" << estimate(exact)
              << " min=" << estimate(numerators.front())
              << " median=" << estimate(numerators[numerators.size() / 2])
              << " max=" << estimate(numerators.back())
              << " diagonal-floor=" << estimate(lower_bound)
              << " below-genuine=" << rank
              << " below-one=" << below_one << '/' << numerators.size() << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4 && (argc != 5 || std::string_view(argv[4]) != "--balanced"))
            throw std::invalid_argument("usage: checker CONDUCTOR GROUP U [--balanced]");
        inspect(std::stoul(argv[2]), std::stoul(argv[3]), std::stoul(argv[1]), argc == 5);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
