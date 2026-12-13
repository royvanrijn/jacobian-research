// Bound every fourth-digit bucket of the raw terminal sumset, at every
// three-digit guard. Run on the two ordinary little-endian generator files.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word p = 257, buckets = p*p*p*p, modulus = buckets*p*p*p;
constexpr Word lengths[] = {0, 4141390730ULL, 668550612ULL};

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid input or failed bound");
}

Word energy(const char* path, int layer) {
    FILE* file = std::fopen(path, "rb");
    require(file != nullptr);
    std::vector<std::uint8_t> counts(buckets);
    std::vector<Word> words(1u << 19);
    std::vector<std::uint8_t> slopes(words.size());
    for (Word n = lengths[layer]; n; ) {
        const Word size = std::min(n, Word(words.size()));
        require(std::fread(words.data(), sizeof(Word), size, file) == size);
        if (layer == 2) require(std::fread(slopes.data(), 1, size, file) == size);
        for (Word i = 0; i < size; ++i) {
            Word z = words[i];
            if (layer == 2) {
                require(slopes[i] + 256*(z >> 63) < p);
                z &= (Word(1) << 63)-1;
            }
            require(z < modulus);
            auto& count = counts[z % buckets];
            require(count < 255);
            ++count;
        }
        n -= size;
    }
    require(std::fgetc(file) == EOF && !std::ferror(file));
    require(std::fclose(file) == 0);
    Word mass = 0, pairs = 0;
    for (Word x : counts) {
        mass += x;
        pairs += x*x;
    }
    require(mass == lengths[layer]);
    std::cout << "layer " << layer << " masks " << mass
              << " ordered collisions " << pairs << std::endl;
    return pairs;
}

int main(int argc, char** argv) {
    require(argc == 3);
    const Word left = energy(argv[1], 1);
    const Word right = energy(argv[2], 2);
    const Wide product = Wide(left)*right;
    require(product < Wide(buckets)*buckets);
    Word lo = 0, hi = buckets;
    while (lo+1 < hi) {
        const Word mid = (lo+hi)/2;
        if (Wide(mid)*mid <= product) lo = mid;
        else hi = mid;
    }
    std::cout << "maximum bucket at most " << lo << " < " << buckets << '\n';
}
