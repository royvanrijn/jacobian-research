// Read exact full residue counts from verify_erdos404_conditional_averaging
// and produce squared coarse masses and within-class difference histograms.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;

void add_histogram(const std::vector<std::pair<unsigned, unsigned>>& nonzero,
                   std::vector<Word>& hist, std::vector<Word>& direct,
                   std::vector<Word>& reverse, std::vector<Word>& product) {
    const unsigned size = hist.size();
    if (Wide(nonzero.size()) * nonzero.size() <= 8 * Word(size)) {
        for (auto [x, nx] : nonzero) {
            for (auto [y, ny] : nonzero) {
                unsigned d = size + x - y;
                if (d >= size) d -= size;
                hist[d] += Word(nx) * ny;
            }
        }
        return;
    }
    std::fill(direct.begin(), direct.end(), 0);
    std::fill(reverse.begin(), reverse.end(), 0);
    for (auto [x, n] : nonzero) {
        direct[x] = n;
        reverse[x == 0 ? 0 : size - x] = n;
    }
    mpz_class a, b;
    // Each coefficient is at most the square of the number of masks
    // in the row, checked to fit below the packing base 2^64.
    mpz_import(a.get_mpz_t(), size, -1, sizeof(Word), 0, 0, direct.data());
    mpz_import(b.get_mpz_t(), size, -1, sizeof(Word), 0, 0, reverse.data());
    a *= b;
    std::fill(product.begin(), product.end(), 0);
    mpz_export(product.data(), nullptr, -1, sizeof(Word), 0, 0, a.get_mpz_t());
    for (unsigned d = 0; d < size; ++d) hist[d] += product[d] + product[d + size];
}
}  // namespace

int main() {
    static_assert(std::endian::native == std::endian::little);
    std::string name;
    unsigned prime, coarse, high, groups;
    if (!(std::cin >> name >> prime >> coarse >> high >> groups) || std::cin.get() != '\n') {
        throw std::runtime_error("invalid count header");
    }
    std::cout << name << ' ' << prime << ' ' << coarse << ' ' << high << ' ' << groups << " 1\n";
    std::vector<std::uint32_t> counts(Word(coarse) * high);
    std::vector<Word> direct(high), reverse(high), product(2 * Word(high));
    std::vector<std::pair<unsigned, unsigned>> row;
    for (unsigned i = 0; i < groups; ++i) {
        std::cin.read(reinterpret_cast<char*>(counts.data()),
                      std::streamsize(counts.size() * sizeof(std::uint32_t)));
        if (!std::cin) throw std::runtime_error("short residue-count array");
        std::vector<Word> hist(high);
        Word total = 0;
        for (unsigned b = 0; b < coarse; ++b) {
            row.clear();
            Word masks = 0;
            for (unsigned z = 0; z < high; ++z) {
                const unsigned n = counts[Word(z) * coarse + b];
                if (!n) continue;
                row.emplace_back(z, n);
                masks += n;
            }
            const Wide square = Wide(masks) * masks;
            if (square + total > std::numeric_limits<Word>::max()) {
                throw std::runtime_error("coefficient overflow in packed histogram");
            }
            total += Word(square);
            std::cout << Word(square) << (b + 1 == coarse ? '\n' : ' ');
            add_histogram(row, hist, direct, reverse, product);
        }
        if (total == 0 || std::accumulate(hist.begin(), hist.end(), Word(0)) != total) {
            throw std::runtime_error("wrong total histogram mass");
        }
        for (unsigned d = 0; d < high; ++d) {
            std::cout << hist[d] << (d + 1 == high ? '\n' : ' ');
        }
    }
    if (std::cin.peek() != std::char_traits<char>::eof()) {
        throw std::runtime_error("extra residue counts");
    }
}
