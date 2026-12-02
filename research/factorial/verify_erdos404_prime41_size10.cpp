#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

constexpr unsigned prime = 41;
constexpr unsigned width = 8 * prime;
constexpr unsigned prefix = 5 * prime;
constexpr unsigned old_width = 2 * prime;
constexpr auto powers = [] {
    std::array<Wide, 18> result{1};
    for (unsigned j = 1; j < result.size(); ++j) {
        result[j] = prime * result[j - 1];
    }
    return result;
}();
constexpr unsigned classes = powers[2];
constexpr unsigned fibres = powers[3];
constexpr unsigned upper_order = powers[4];
constexpr Wide modulus = powers[17];
constexpr Wide low_cutoff = powers[13];
constexpr Word full = (Word{1} << prime) - 1;
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};
using Weights = std::array<Wide, width>;

Wide add(Wide x, Wide y) {
    const Wide sum = x + y;
    return sum >= modulus ? sum - modulus : sum;
}

Weights evaluate_weights(Wide boundary) {
    Weights result{1};
    for (unsigned j = 1; j < width; ++j) {
        const Wide previous = result[j - 1];
        if (boundary == 0) {
            const Wide product = previous * (width - j) % modulus;
            result[j] = product == 0 ? 0 : modulus - product;
        } else {
            const Wide factor = boundary - width + j;
            // Split the factor so both products and their modular
            // recombination fit in 128 bits at boundary 41^10.
            const Wide high = previous * (factor >> 32) % modulus;
            result[j] = ((high << 32) + previous * std::uint32_t(factor)) % modulus;
        }
    }
    return result;
}

Word rotate_digit(Word bits, unsigned digit) {
    return ((bits << digit) | (bits >> (prime - digit))) & full;
}

void verify_anchors(const Weights& weights) {
    for (unsigned layer = 0; layer < width / prime - 1; ++layer) {
        Word support = 1;
        for (unsigned offset : anchor_offsets) {
            const Wide weight = weights[layer * prime + offset];
            if (weight % powers[layer] != 0) {
                throw std::runtime_error("unexpected anchor valuation");
            }
            support |= rotate_digit(support, weight / powers[layer] % prime);
        }
        if (support != full) {
            throw std::runtime_error("incomplete ordinary anchor cover");
        }
    }
}

struct Point {
    unsigned constant;
    unsigned slope;

    unsigned at(unsigned u) const {
        return (constant + Word(u) * slope) % upper_order;
    }
};

unsigned hex_digit(char input) {
    if ('0' <= input && input <= '9') {
        return input - '0';
    }
    if ('a' <= input && input <= 'f') {
        return 10 + input - 'a';
    }
    throw std::runtime_error("invalid hexadecimal mask");
}

std::vector<Point> read_points(std::istream& input, unsigned offset, unsigned span,
                               unsigned count, const Weights& at_zero, const Weights& at_sample) {
    std::vector<Point> points;
    points.reserve(count);
    std::string previous;
    for (std::string line; std::getline(input, line);) {
        if (line.size() != (span + 3) / 4 || !(previous < line)) {
            throw std::runtime_error("incorrect mask length or order");
        }
        previous = line;
        Wide constant = 0;
        Wide sample = 0;
        for (unsigned j = 0; j < line.size(); ++j) {
            const unsigned digit = hex_digit(line[line.size() - 1 - j]);
            for (unsigned bit = 0; bit < 4; ++bit) {
                if ((digit & (1U << bit)) == 0) {
                    continue;
                }
                const unsigned k = 4 * j + bit;
                const unsigned local = (offset + k) % prime;
                if (k >= span || std::find(anchor_offsets.begin(), anchor_offsets.end(), local)
                                     != anchor_offsets.end()) {
                    throw std::runtime_error("mask uses a reserved term or extends beyond its reservoir");
                }
                constant = add(constant, at_zero[offset + k]);
                sample = add(sample, at_sample[offset + k]);
            }
        }
        const Wide delta = (modulus + sample - constant) % modulus;
        if (constant % low_cutoff != 0 || delta % (low_cutoff * classes) != 0) {
            throw std::runtime_error("mask does not preserve the low residue or stated boundary period");
        }
        points.push_back({unsigned(constant / low_cutoff), unsigned(delta / low_cutoff)});
    }
    if (!input.eof() || points.size() != count) {
        throw std::runtime_error("incomplete mask input");
    }
    return points;
}

void verify_coverage(const std::vector<Point>& old_points, const std::vector<Point>& new_points) {
    std::vector<Word> support(fibres);
    std::vector<std::array<unsigned, 2>> shifts;
    shifts.reserve(new_points.size() + 1);
    for (unsigned u = 0; u < classes; ++u) {
        std::fill(support.begin(), support.end(), 0);
        for (Point point : old_points) {
            const unsigned residue = point.at(u);
            support[residue % fibres] |= Word{1} << (residue / fibres);
        }
        shifts.assign(1, {0, 0});
        for (Point point : new_points) {
            const unsigned residue = point.at(u);
            shifts.push_back({residue % fibres, residue / fibres});
        }
        for (unsigned target = 0; target < fibres; ++target) {
            Word high_digits = 0;
            for (const auto& [low, high] : shifts) {
                const bool carry = target < low;
                const unsigned source = target + (carry ? fibres : 0) - low;
                high_digits |= rotate_digit(support[source], (high + carry) % prime);
                if (high_digits == full) {
                    break;
                }
            }
            if (high_digits != full) {
                throw std::runtime_error("missing upper digit at boundary class " + std::to_string(u)
                                         + " and upper fibre " + std::to_string(target));
            }
        }
    }
}

int main(int argc, char** argv) {
    try {
        if (argc != 2) {
            throw std::runtime_error("pass the prefix mask file and pipe the size-nine masks into stdin");
        }
        std::ifstream prefix_input(argv[1]);
        if (!prefix_input) {
            throw std::runtime_error("cannot open the size-ten prefix mask file");
        }
        const auto at_zero = evaluate_weights(0);
        const auto at_sample = evaluate_weights(powers[10]);
        verify_anchors(at_zero);
        const auto new_points = read_points(prefix_input, 0, prefix, 120, at_zero, at_sample);
        const auto old_points = read_points(std::cin, prefix, old_width, 550'455, at_zero, at_sample);
        verify_coverage(old_points, new_points);
        std::cout << "Verified " << new_points.size() << " prefix masks and " << old_points.size()
                  << " size-nine masks covering " << Word(classes) * upper_order
                  << " boundary-class/upper-residue pairs.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
