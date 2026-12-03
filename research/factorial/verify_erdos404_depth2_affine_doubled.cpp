#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int prime = 257;
constexpr int coarse_modulus = prime * prime;
constexpr int full_modulus = coarse_modulus * prime;
constexpr int absent = prime;
constexpr int witness_count = 56;
constexpr int certified_max_color = 6;

struct Mask {
    int constant;
    int derivative;
    std::array<int, 2> sites;
};

int positive_residue(std::int64_t value, int modulus) {
    return static_cast<int>((value % modulus + modulus) % modulus);
}

int main() {
    std::array<int, prime> constants{}, derivatives{};
    constants[0] = 1;
    for (int site = 1; site < prime; ++site) {
        const int offset = site - prime;
        constants[site] = positive_residue(
            std::int64_t(constants[site - 1]) * offset, full_modulus);
        derivatives[site] = positive_residue(
            constants[site - 1] + offset * derivatives[site - 1], prime);
    }
    // Independently evaluate the p-term products at all parameter residues.
    for (int parameter = 0; parameter < prime; ++parameter) {
        const int boundary = coarse_modulus * parameter;
        int direct = 1;
        for (int site = 0; site < prime; ++site) {
            const int affine = positive_residue(
                constants[site] + std::int64_t(boundary) * derivatives[site],
                full_modulus);
            if (direct != affine) {
                std::cerr << "Affine evaluation mismatch at " << parameter
                          << ", " << site << "\n";
                return 1;
            }
            direct = positive_residue(
                std::int64_t(direct) * (boundary - prime + site + 1),
                full_modulus);
        }
    }

    std::vector<std::vector<Mask>> by_coarse(coarse_modulus);
    auto add_mask = [&](int first, int second) {
        const int constant = ((first == absent ? 0 : constants[first])
                            + (second == absent ? 0 : constants[second])) % full_modulus;
        const int derivative = ((first == absent ? 0 : derivatives[first])
                              + (second == absent ? 0 : derivatives[second])) % prime;
        by_coarse[constant % coarse_modulus].push_back(
            {constant, derivative, {first, second}});
    };
    add_mask(absent, absent);
    for (int first = 0; first < prime; ++first) {
        add_mask(first, absent);
        for (int second = first + 1; second < prime; ++second) {
            add_mask(first, second);
        }
    }

    int maximum_multiplicity = 0;
    int minimum_distinct = prime;
    for (int direction = 1; direction <= (coarse_modulus - 1) / 2; ++direction) {
        std::array<std::array<int, 2>, witness_count> lines{};
        int count = 0;
        // The seeds only change the order in which the exact witnesses are found.
        for (int attempt = 0; count < witness_count && attempt < 8; ++attempt) {
            count = 0;
            std::array<bool, prime + 1> used{};
            int step = 1 + (direction * 13777 + 3149 + 613 * attempt)
                           % (coarse_modulus - 1);
            step += (step % prime == 0);
            int lower = (direction * 48163 + 10195 + 1237 * attempt) % coarse_modulus;
            for (int visited = 0; visited < coarse_modulus && count < witness_count;
                 ++visited) {
                const int upper = (lower + direction) % coarse_modulus;
                for (const auto& minus : by_coarse[lower]) {
                    for (const auto& plus : by_coarse[upper]) {
                        const auto [i, j] = minus.sites;
                        const auto [k, l] = plus.sites;
                        // Shared sites cancel in the signed difference.
                        const std::array<int, 4> sites{
                            i == k || i == l ? absent : i,
                            j == k || j == l ? absent : j,
                            k == i || k == j ? absent : k,
                            l == i || l == j ? absent : l
                        };
                        if (std::any_of(sites.begin(), sites.end(),
                                        [&](int site) { return used[site]; })) {
                            continue;
                        }
                        const int delta = positive_residue(
                            plus.constant - minus.constant, full_modulus);
                        if (delta % coarse_modulus != direction) {
                            std::cerr << "Coarse direction mismatch\n";
                            return 1;
                        }
                        const std::array<int, 2> line{
                            delta / coarse_modulus,
                            positive_residue(plus.derivative - minus.derivative, prime)
                        };
                        if (std::find(lines.begin(), lines.begin() + count, line)
                            != lines.begin() + count) {
                            continue;
                        }
                        lines[count++] = line;
                        for (int site : sites) {
                            if (site != absent) {
                                used[site] = true;
                            }
                        }
                        if (count == witness_count) break;
                    }
                    if (count == witness_count) break;
                }
                lower = (lower + step) % coarse_modulus;
            }
        }
        if (count != witness_count) {
            std::cerr << "Only " << count << " witnesses for " << direction << "\n";
            return 1;
        }
        for (int parameter = 0; parameter < prime; ++parameter) {
            std::array<std::uint8_t, prime> colors{};
            int distinct = 0;
            for (const auto& [intercept, slope] : lines) {
                const int color = (intercept + parameter * slope) % prime;
                const int multiplicity = ++colors[color];
                if (multiplicity > certified_max_color) {
                    std::cerr << "Too many equal lifts for " << direction
                              << ", " << parameter << "\n";
                    return 1;
                }
                distinct += (multiplicity == 1);
                maximum_multiplicity = std::max(maximum_multiplicity, multiplicity);
            }
            minimum_distinct = std::min(minimum_distinct, distinct);
        }
    }
    std::cout << "directions_up_to_sign=" << (coarse_modulus - 1) / 2
              << " parameters=" << prime
              << " witnesses_per_direction=" << witness_count
              << " max_color_multiplicity=" << maximum_multiplicity
              << " minimum_distinct_colors=" << minimum_distinct
              << " doubled_after_deletions=" << witness_count - maximum_multiplicity - 1
              << "\n";
}
