#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

constexpr unsigned prime = 41;
constexpr unsigned prefix = 2 * prime;
constexpr unsigned width = 3 * prime;
constexpr auto powers = [] {
    std::array<Word, 12> result{};
    result[0] = 1;
    for (unsigned i = 1; i < result.size(); ++i) {
        result[i] = prime * result[i - 1];
    }
    return result;
}();
constexpr Word modulus = powers[11];
constexpr unsigned classes = powers[2];
constexpr unsigned upper_size = powers[3];
constexpr std::array<unsigned, 6> anchor_offsets{0, 2, 3, 4, 5, 10};

std::array<Word, prefix> evaluate_weights(Word boundary) {
    std::array<Word, prefix> result{};
    result[0] = 1;
    for (unsigned offset = 1; offset < result.size(); ++offset) {
        Word factor = (modulus + boundary - width + offset) % modulus;
        result[offset] = static_cast<Wide>(result[offset - 1]) * factor % modulus;
    }
    return result;
}

Wide verify_anchors(const std::array<Word, prefix>& weights) {
    constexpr Word full = (Word{1} << prime) - 1;
    Wide used = 0;
    for (unsigned layer = 0; layer < 2; ++layer) {
        Word support = 1;
        for (unsigned position : anchor_offsets) {
            unsigned index = layer * prime + position;
            if (weights[index] % powers[layer] != 0) {
                throw std::runtime_error("invalid anchor valuation");
            }
            unsigned digit = weights[index] / powers[layer] % prime;
            support |= ((support << digit) | (support >> (prime - digit))) & full;
            used |= Wide{1} << index;
        }
        if (support != full) {
            throw std::runtime_error("incomplete anchor layer");
        }
    }
    return used;
}

Wide read_mask(const std::string& line) {
    if (line.size() != 21) {
        throw std::runtime_error("expected an 82-bit hexadecimal mask");
    }
    Wide mask = 0;
    for (char digit : line) {
        unsigned value;
        if (digit >= '0' && digit <= '9') {
            value = digit - '0';
        } else if (digit >= 'a' && digit <= 'f') {
            value = 10 + digit - 'a';
        } else {
            throw std::runtime_error("invalid hexadecimal digit");
        }
        mask = (mask << 4) + value;
    }
    if (mask >= Wide{1} << prefix) {
        throw std::runtime_error("mask extends beyond the two reservoir layers");
    }
    return mask;
}

int main() {
    try {
        const auto weights = evaluate_weights(0);
        const auto second = evaluate_weights(powers[9]);
        Wide anchor_mask = verify_anchors(weights);
        std::array<unsigned, prefix> slopes{};
        for (unsigned index = 0; index < prefix; ++index) {
            Word difference = (modulus + second[index] - weights[index]) % modulus;
            if (difference % powers[9] != 0) {
                throw std::runtime_error("incompatible affine samples");
            }
            slopes[index] = difference / powers[9];
        }

        constexpr unsigned target_count = classes * upper_size;
        std::vector<Word> seen((target_count + 63) / 64);
        unsigned covered = 0;
        unsigned count = 0;
        Wide previous = 0;
        for (std::string line; std::getline(std::cin, line);) {
            Wide mask = read_mask(line);
            if ((count != 0 && mask <= previous) || (mask & anchor_mask) != 0) {
                throw std::runtime_error("unsorted mask or reserved anchor used");
            }
            previous = mask;
            Word constant = 0;
            unsigned slope = 0;
            for (unsigned part = 0; part < 2; ++part) {
                Word bits = mask >> (part * 64);
                while (bits != 0) {
                    unsigned index = 64 * part + std::countr_zero(bits);
                    constant += weights[index];
                    if (constant >= modulus) {
                        constant -= modulus;
                    }
                    slope += slopes[index];
                    bits &= bits - 1;
                }
            }
            if (constant % powers[8] != 0) {
                throw std::runtime_error("mask modifies a settled digit");
            }
            unsigned step = prime * (slope % classes);
            unsigned value = constant / powers[8];
            for (unsigned start = 0; start < target_count; start += upper_size) {
                unsigned index = start + value;
                Word bit = Word{1} << (index % 64);
                auto& word = seen[index / 64];
                covered += (word & bit) == 0;
                word |= bit;
                value += step;
                if (value >= upper_size) {
                    value -= upper_size;
                }
            }
            ++count;
        }
        if (!std::cin.eof() || covered != target_count) {
            throw std::runtime_error("incomplete affine coverage");
        }
        std::cout << "Verified " << count << " masks and " << covered
                  << " boundary-class/upper-residue pairs.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
