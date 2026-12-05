#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

// Input is the output of the literal factorial sweep replay with --graphs.
// All inequalities in the certificate use integers. Floating arithmetic
// only proposes a triangular factor for the positive matrix test.

#ifdef NDEBUG
#error "Compile the exact replay with arithmetic assertions enabled."
#endif

namespace {

constexpr int prime = 257;
constexpr int carries = 369;
constexpr int graph_count = 1028;
constexpr std::int64_t row_scale = std::int64_t{1} << 20;
constexpr int theta_numerator = 819;
constexpr int theta_denominator = 1024;
constexpr int factor_scale = 23;

using Int = std::int64_t;
using Wide = __int128;
using Rows = std::array<std::vector<int>, carries>;
using RowWeights = std::array<std::vector<Int>, carries>;
using ColumnWeights = std::array<Int, prime>;
using Matrix = std::array<std::array<Int, prime>, prime>;
using ApproximateMatrix = std::array<std::array<double, prime>, prime>;

bool read_graph(std::istream& source, Rows& rows) {
    int degree;
    if (!(source >> degree)) {
        if (source.eof()) return false;
        throw std::runtime_error("invalid row degree");
    }
    for (int i = 0; i < carries; ++i) {
        if (i && !(source >> degree)) throw std::runtime_error("truncated degree");
        assert(2 <= degree && degree <= prime);
        auto& row = rows[i];
        row.resize(degree);
        int previous = -1;
        for (int& digit : row) {
            if (!(source >> digit)) throw std::runtime_error("truncated row");
            assert(previous < digit && digit < prime);
            previous = digit;
        }
    }
    return true;
}

void check_extreme_sizes(const Rows& rows) {
    // At most two rows can lie inside any pair of digits, and no
    // row is a singleton. Every digit has at least two neighbors and
    // every pair has at least three. These are the four extreme cuts.
    std::array<std::array<unsigned, prime>, prime> two_site_rows{};
    std::array<std::array<std::uint64_t, (carries + 63) / 64>, prime> neighbors{};
    for (int row = 0; row < carries; ++row) {
        const auto& digits = rows[row];
        for (int digit : digits) {
            neighbors[digit][row / 64] |= std::uint64_t{1} << (row % 64);
        }
        if (digits.size() == 2) {
            assert(two_site_rows[digits[0]][digits[1]] < 2);
            ++two_site_rows[digits[0]][digits[1]];
        }
    }
    for (int digit = 0; digit < prime; ++digit) {
        unsigned degree = 0;
        for (auto word : neighbors[digit]) degree += std::popcount(word);
        assert(degree >= 2);
        for (int other = 0; other < digit; ++other) {
            unsigned size = 0;
            for (std::size_t k = 0; k < neighbors[digit].size(); ++k) {
                size += std::popcount(neighbors[digit][k] | neighbors[other][k]);
            }
            assert(size >= 3);
        }
    }
}

ColumnWeights column_weights(const Rows& rows, const RowWeights& weights) {
    ColumnWeights totals{};
    for (int row = 0; row < carries; ++row) {
        for (std::size_t j = 0; j < weights[row].size(); ++j) {
            totals[rows[row][j]] += weights[row][j];
        }
    }
    for (Int total : totals) assert(total > 0);
    return totals;
}

RowWeights balance(const Rows& rows) {
    RowWeights weights;
    for (int row = 0; row < carries; ++row) {
        const Int degree = rows[row].size();
        for (Int j = 0; j < degree; ++j) {
            weights[row].push_back(row_scale / degree + (j < row_scale % degree));
        }
    }
    for (int step = 0; step < 3; ++step) {
        const auto columns = column_weights(rows, weights);
        for (int row = 0; row < carries; ++row) {
            auto& current = weights[row];
            Int subtotal = 0;
            for (std::size_t j = 0; j < current.size(); ++j) {
                current[j] = (current[j] << 32) / columns[rows[row][j]];
                subtotal += current[j];
            }
            assert(subtotal > 0);
            Int rounded = 0;
            for (auto& part : current) {
                part = row_scale * part / subtotal;
                rounded += part;
            }
            const Int remainder = row_scale - rounded;
            assert(remainder >= 0 && remainder <= Int(current.size()));
            for (Int j = 0; j < remainder; ++j) ++current[j];
        }
    }
    return weights;
}

int check_middle_sizes(ColumnWeights columns) {
    constexpr Wide total = Wide(carries) * row_scale;
    constexpr Wide denominator = Wide(theta_denominator) * total * total;
    std::sort(columns.rbegin(), columns.rend());
    Int partial = 0;
    int margin = carries * prime;
    for (int size = 1; size < prime; ++size) {
        partial += columns[size - 1];
        if (size < 3 || size > prime - 3) continue;
        // The largest possible column mass is partial/total.
        // Compare its second-moment bound with the next integer row count.
        const Wide moment = Wide(theta_denominator) * partial * partial
                          + Wide(theta_numerator) * partial * (total - partial);
        const int permitted_count = carries * size / prime;
        assert(Wide(carries) * moment < Wide(permitted_count + 1) * denominator);
        const int upper_count = Wide(carries) * moment / denominator;
        margin = std::min(margin, carries * size - prime * upper_count);
    }
    return margin;
}

Matrix covariance_certificate(const Rows& rows, const RowWeights& weights,
                              const ColumnWeights& columns) {
    Matrix raw{};
    for (int row = 0; row < carries; ++row) {
        for (std::size_t j = 0; j < weights[row].size(); ++j) {
            for (std::size_t k = 0; k <= j; ++k) {
                raw[rows[row][j]][rows[row][k]] += weights[row][j] * weights[row][k];
            }
        }
    }
    constexpr Int total = Int(carries) * row_scale;
    // Matrix K is the positive test theta*Diag(v) - W^T*W/m + v*v^T
    // multiplied by theta_denominator*(m*row_scale)^2.
    for (int j = 0; j < prime; ++j) {
        for (int k = 0; k <= j; ++k) {
            Wide entry = theta_denominator *
                         (Wide(columns[j]) * columns[k] - Wide(carries) * raw[j][k]);
            if (j == k) entry += Wide(theta_numerator) * total * columns[j];
            assert(std::numeric_limits<Int>::min() < entry
                   && entry <= std::numeric_limits<Int>::max());
            raw[j][k] = entry;
        }
    }
    return raw;
}

int matrix_exponent(const Matrix& matrix) {
    std::uint64_t maximum = 0;
    for (int j = 0; j < prime; ++j) {
        for (int k = 0; k <= j; ++k) {
            maximum = std::max(maximum, std::uint64_t(std::abs(matrix[j][k])));
        }
    }
    return std::bit_width(maximum);
}

Matrix propose_factor(const Matrix& matrix, int exponent) {
    ApproximateMatrix lower{};
    Matrix proposed{};
    const double normalization = std::ldexp(1.0, -exponent);
    constexpr double reserve = 1.0 / (1 << 17);
    constexpr Int unit = Int{1} << factor_scale;
    for (int j = 0; j < prime; ++j) {
        for (int k = 0; k <= j; ++k) {
            double entry = matrix[j][k] * normalization - (j == k ? reserve : 0);
            for (int r = 0; r < k; ++r) entry -= lower[j][r] * lower[k][r];
            if (j == k) {
                if (!(entry > 0)) throw std::runtime_error("nonpositive proposal pivot");
                lower[j][k] = std::sqrt(entry);
            } else {
                lower[j][k] = entry / lower[k][k];
            }
            const double scaled = lower[j][k] * unit;
            if (!(std::abs(scaled) < 2 * unit - 1)) {
                throw std::runtime_error("proposal out of range");
            }
            proposed[j][k] = std::llround(scaled);
        }
    }
    return proposed;
}

void prove_positive(const Matrix& matrix) {
    const int exponent = matrix_exponent(matrix);
    const auto factor = propose_factor(matrix, exponent);
    const int common = std::max(exponent, 2 * factor_scale);
    const Wide matrix_multiplier = Wide{1} << (common - exponent);
    const Wide factor_multiplier = Wide{1} << (common - 2 * factor_scale);
    std::array<Wide, prime> diagonal_margin{};
    for (int j = 0; j < prime; ++j) {
        for (int k = 0; k <= j; ++k) {
            // Each factor entry has magnitude less than 2^24, so all
            // prime terms in this dot product fit in an Int.
            Int product = 0;
            for (int r = 0; r <= k; ++r) product += factor[j][r] * factor[k][r];
            const Wide remainder = Wide(matrix[j][k]) * matrix_multiplier
                                 - Wide(product) * factor_multiplier;
            if (j == k) {
                diagonal_margin[j] += remainder;
            } else {
                const Wide absolute = remainder < 0 ? -remainder : remainder;
                diagonal_margin[j] -= absolute;
                diagonal_margin[k] -= absolute;
            }
        }
    }
    // K/2^exponent is the factor Gram matrix plus a symmetric
    // strictly diagonally dominant remainder with positive diagonal.
    for (Wide margin : diagonal_margin) assert(margin > 0);
}

int verify_graph(const Rows& rows) {
    check_extreme_sizes(rows);
    const auto weights = balance(rows);
    const auto columns = column_weights(rows, weights);
    const int margin = check_middle_sizes(columns);
    prove_positive(covariance_certificate(rows, weights, columns));
    return margin;
}

}  // namespace

int main() {
    std::vector<Rows> input;
    for (Rows rows; read_graph(std::cin, rows);) input.push_back(std::move(rows));
    assert(input.size() == graph_count);
    int margin = carries * prime;
    #pragma omp parallel for schedule(dynamic) reduction(min:margin)
    for (unsigned j = 0; j < input.size(); ++j) {
        margin = std::min(margin, verify_graph(input[j]));
    }
    std::cout << input.size() << " graphs certified with spectral gap at least 205/1024\n"
              << "Middle-cut Hall margin from the second moment at least " << margin << '\n';
}
