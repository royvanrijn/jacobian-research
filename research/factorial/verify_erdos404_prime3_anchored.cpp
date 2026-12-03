#include <gmpxx.h>

#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

struct Summary {
    mpz_class product;
    mpz_class sum;
};

Summary summarize(const std::vector<std::uint8_t>& masks,
                  unsigned long first, unsigned long end) {
    if (end-first <= 32) {
        Summary result{1, 0};
        for (auto last = end; last > first; --last) {
            const auto n = last-1;
            result.product *= last;
            result.sum *= last;
            result.sum += ((masks[n/3] >> (n%3)) & 1);
        }
        return result;
    }
    const auto middle = first + (end-first)/2;
    Summary left = summarize(masks, first, middle);
    Summary right = summarize(masks, middle, end);
    left.sum += left.product * right.sum;
    left.product *= right.product;
    return left;
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 3)
        throw std::invalid_argument("Usage: verify <raw-mask-file|-> [expected endpoint]");

    std::ifstream file;
    std::istream *input = &std::cin;
    if (std::string(argv[1]) != "-") {
        file.open(argv[1], std::ios::binary);
        if (!file) throw std::runtime_error("Cannot open the mask stream.");
        input = &file;
    }

    // Byte k records the three bits for (3k)!, (3k+1)!, (3k+2)!.
    const std::vector<std::uint8_t> masks(
        (std::istreambuf_iterator<char>(*input)), std::istreambuf_iterator<char>());
    if (masks.empty() || (masks[0] & 3) != 2)
        throw std::runtime_error("The witness must include 1! and exclude 0!.");
    unsigned long selected = 0;
    for (auto mask : masks) {
        if (mask >= 8) throw std::runtime_error("An encoded mask uses more than three bits.");
        selected += std::popcount(mask);
    }

    const unsigned long endpoint = 3*masks.size();
    if (argc == 3 && endpoint != std::stoul(argv[2]))
        throw std::runtime_error("The endpoint does not match the mask count.");
    unsigned long precision = 0;
    for (unsigned long y = endpoint; (y /= 3) > 0;)
        precision += y;

    // A block summary stores the rising factorial product and the exact sum
    // normalized by the first factorial. The product scales the next block.
    const Summary whole = summarize(masks, 1, endpoint);
    mpz_class modulus;
    mpz_ui_pow_ui(modulus.get_mpz_t(), 3, precision);
    if (!mpz_divisible_p(whole.sum.get_mpz_t(), modulus.get_mpz_t()))
        throw std::runtime_error("The anchored sum fails the congruence.");
    std::cout << "Verified anchored factorial sum modulo 3^" << precision
              << ", " << selected << " distinct positive indices below "
              << endpoint << ".\n";
}
