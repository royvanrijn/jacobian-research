#include "erdos404_prime41_size12_weights.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr float impossible = -std::numeric_limits<float>::infinity();
constexpr unsigned minimum_child_size = 5;

struct Candidate {
    float bits = impossible;
    int split = -1;
    short left = -1;
    short right = -1;
};

struct Options {
    unsigned terms;
    unsigned constant_cut;
    unsigned derivative_cut;
    unsigned cap_bits;
    unsigned leaf_size;
    unsigned split_step;
};

// The normalized leading derivative in layer d is the leading constant
// times the sum of reciprocals of the d factors divisible by p.
// Its sign is irrelevant to the lattice dimension.
std::vector<bool> linked_layers(unsigned terms) {
    const unsigned layers = terms / p;
    std::vector<bool> linked(layers);
    unsigned harmonic = 0;
    for (unsigned d = 1; d < layers; ++d) {
        const unsigned factor = layers - d;
        unsigned inverse = 1;
        while (factor * inverse % p != 1) {
            ++inverse;
        }
        harmonic = (harmonic + inverse) % p;
        linked[d] = harmonic != 0;
    }
    return linked;
}

// All weights from layer d onward have both entries divisible by p^d
// except for the linked derivative digit at position d-1. Thus this digit
// adds one constraint only if the leading constant digit is still free.
// The numerical forecast treats digits on this ambient lattice as uniform.
unsigned quotient_digits(int a, int b, int d, bool linked) {
    return std::max(a - d, 0) + std::max(b - d, 0) + (linked && a <= d && b >= d);
}

void plan_for(const Options& opts) {
    auto layers = affine_primary_sites(opts.terms);
    for (auto& site : layers) {
        site /= p;
    }
    const auto linked = linked_layers(opts.terms);
    const unsigned sites = layers.size();
    const unsigned stride = opts.derivative_cut + 1;
    const unsigned choices = (opts.constant_cut + 1) * stride;
    const float logp = std::log2(float(p));
    const auto index = [&](unsigned first, unsigned last) {
        return (std::size_t(first) * (sites + 1) + last) * choices;
    };

    const auto size = index(sites, sites) + choices;
    std::vector<Candidate> table(size);
    std::vector<short> suffix(size, -1);
    std::vector<float> costs(choices), score(choices);
    std::vector<short> source_left(choices), source_right(choices);

    // One state per interval and pair of required constant and derivative cuts.
    for (unsigned length = 1; length <= sites; ++length) {
        for (unsigned first = 0; first + length <= sites; ++first) {
            const unsigned last = first + length;
            auto* out = table.data() + index(first, last);
            const unsigned layer = layers[first];
            for (unsigned a = 0; a <= opts.constant_cut; ++a) {
                for (unsigned b = 0; b <= opts.derivative_cut; ++b) {
                    costs[a * stride + b] = quotient_digits(a, b, layer, linked[layer]) * logp;
                }
            }

            // This applies the list budget even to leaf forecasts. The exact
            // generator enumerates each leaf in full and can retain more there.
            if (length <= opts.leaf_size) {
                for (unsigned k = 0; k < choices; ++k) {
                    if (costs[k] <= length) {
                        out[k].bits = std::min(float(opts.cap_bits), length - costs[k]);
                    }
                }
            }

            for (unsigned split = first + minimum_child_size;
                 split + minimum_child_size <= last; ++split) {
                if (opts.split_step > 1 && length > 120 &&
                    (split - first - minimum_child_size) % opts.split_step != 0 &&
                    (last - split - minimum_child_size) % opts.split_step != 0) {
                    continue;
                }

                const auto* left = table.data() + index(first, split);
                const auto* right = table.data() + index(split, last);
                const auto* left_suffix = suffix.data() + index(first, split);
                const auto* right_suffix = suffix.data() + index(split, last);
                for (unsigned a = 0; a <= opts.constant_cut; ++a) {
                    for (unsigned b = 0; b <= opts.derivative_cut; ++b) {
                        const unsigned k = a * stride + b;
                        source_left[k] = left_suffix[k];
                        source_right[k] = right_suffix[k];
                        score[k] = impossible;
                        if (source_left[k] >= 0 && source_right[k] >= 0) {
                            score[k] = left[source_left[k]].bits + right[source_right[k]].bits + costs[k];
                        }

                        // Maximize over shared cuts no stronger than (a,b).
                        // The modeled extra cost of the join is the difference
                        // between the requested and shared quotient dimensions.
                        if (a != 0 && score[k - stride] > score[k]) {
                            score[k] = score[k - stride];
                            source_left[k] = source_left[k - stride];
                            source_right[k] = source_right[k - stride];
                        }
                        if (b != 0 && score[k - 1] > score[k]) {
                            score[k] = score[k - 1];
                            source_left[k] = source_left[k - 1];
                            source_right[k] = source_right[k - 1];
                        }

                        const float bits = std::min(score[k] - costs[k], float(opts.cap_bits));
                        if (bits >= 0 && bits > out[k].bits) {
                            out[k] = {bits, static_cast<int>(split), source_left[k], source_right[k]};
                        }
                    }
                }
            }

            // Precompute the best child choice at least as strong as each cut.
            auto* best = suffix.data() + index(first, last);
            for (int a = opts.constant_cut; a >= 0; --a) {
                for (int b = opts.derivative_cut; b >= 0; --b) {
                    const unsigned k = a * stride + b;
                    short choice = out[k].bits >= 0 ? static_cast<short>(k) : -1;
                    if (a < static_cast<int>(opts.constant_cut) && best[k + stride] >= 0 &&
                        (choice < 0 || out[best[k + stride]].bits > out[choice].bits)) {
                        choice = best[k + stride];
                    }
                    if (b < static_cast<int>(opts.derivative_cut) && best[k + 1] >= 0 &&
                        (choice < 0 || out[best[k + 1]].bits > out[choice].bits)) {
                        choice = best[k + 1];
                    }
                    best[k] = choice;
                }
            }
        }
    }

    const float root = table[index(0, sites) + choices - 1].bits;
    if (root < 0) {
        throw std::runtime_error("no plan with a nonnegative modeled root count");
    }
    std::cerr << "W" << opts.terms << ' ' << opts.constant_cut << ',' << opts.derivative_cut
              << " cap " << opts.cap_bits << ": estimated root bits " << root << '\n';

    struct Row {
        unsigned first, last, a, b;
        int left, right;
    };
    std::vector<Row> rows;
    auto emit = [&](auto&& recurse, unsigned first, unsigned last, unsigned k) -> int {
        const auto candidate = table[index(first, last) + k];
        Row row{first, last, k / stride, k % stride, -1, -1};
        if (candidate.split >= 0) {
            row.left = recurse(recurse, first, candidate.split, candidate.left);
            row.right = recurse(recurse, candidate.split, last, candidate.right);
            const auto& left = rows[row.left];
            const auto& right = rows[row.right];

            // A cut already met by both children changes no join.
            row.a = std::max(row.a, std::min(left.a, right.a));
            row.b = std::max(row.b, std::min(left.b, right.b));
        }
        rows.push_back(row);
        return static_cast<int>(rows.size()) - 1;
    };
    emit(emit, 0, sites, choices - 1);
    for (const auto& row : rows) {
        std::cout << row.first << ' ' << row.last << ' ' << row.a << ' ' << row.b << ' '
                  << row.left << ' ' << row.right << '\n';
    }
}

unsigned parse_unsigned(const char* arg) {
    std::size_t consumed = 0;
    const auto value = std::stoul(arg, &consumed);
    if (arg[consumed] != '\0' || value > std::numeric_limits<unsigned>::max()) {
        throw std::runtime_error("invalid numeric argument");
    }
    return static_cast<unsigned>(value);
}
}

int main(int argc, char** argv) {
    try {
        if (argc < 5 || argc > 7) {
            throw std::runtime_error("usage: planner width constant-cut derivative-cut cap-bits [leaf-size [split-step]]");
        }
        const Options opts{
            parse_unsigned(argv[1]), parse_unsigned(argv[2]), parse_unsigned(argv[3]), parse_unsigned(argv[4]),
            argc >= 6 ? parse_unsigned(argv[5]) : 24, argc >= 7 ? parse_unsigned(argv[6]) : 1,
        };
        if (opts.terms < 6 * p || opts.terms > 11 * p || opts.terms % p != 0) {
            throw std::runtime_error("width must be a multiple of 41 from 246 through 451");
        }
        const unsigned depth = opts.terms / p - 1;
        if (opts.constant_cut != depth + 8 || opts.derivative_cut >= depth) {
            throw std::runtime_error("expected constant cut D+8 and derivative cut less than D");
        }
        if (opts.cap_bits >= 28 || opts.leaf_size == 0 || opts.leaf_size > 24 || opts.split_step == 0) {
            throw std::runtime_error("invalid cap, leaf size or split step");
        }
        plan_for(opts);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
