// Check the physical routes in the retained mixed auxiliary search.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fcntl.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <unistd.h>
#include <utility>
#include <vector>

namespace {
using u64 = std::uint64_t;
using u32 = std::uint32_t;
using wide = unsigned __int128;
using iwide = __int128;
namespace fs = std::filesystem;

constexpr unsigned p = 257;
constexpr unsigned width = 6 * p;
constexpr unsigned tiles = 64;
constexpr unsigned slope_bits = 25;
constexpr u32 slope_mask = (1U << slope_bits) - 1;
constexpr std::array<unsigned, 9> anchors{4, 9, 43, 115, 143, 165, 199, 211, 234};

constexpr wide power(unsigned exponent) {
    wide result = 1;
    for (unsigned j = 0; j < exponent; ++j) result *= p;
    return result;
}

constexpr u64 p3 = u64(power(3));
constexpr u64 p4 = u64(power(4));
constexpr wide p5 = power(5);
constexpr wide p15 = power(15);
constexpr wide p10 = power(10);
constexpr iwide r1 = p10 >> 6;
constexpr iwide r2 = p10 >> 31;
constexpr iwide r3 = 3 * (p10 >> 56) / 4;

struct Parent {
    u64 key_low, key_high, path;
    wide key() const { return (wide(key_high) << 64) | key_low; }
};

struct Top {
    u64 key, path;
    bool operator<(const Top& other) const {
        return std::pair{key, path} < std::pair{other.key, other.path};
    }
};

static_assert(sizeof(Parent) == 24 && sizeof(Top) == 16);
using Mask = std::array<u64, 5>;

fs::path file(const fs::path& directory, const std::string& prefix, unsigned index) {
    return directory / (prefix + std::to_string(index) + ".bin");
}

template<class Record> std::vector<Record> read(const fs::path& path) {
    const auto size = fs::file_size(path);
    if (!size || size % sizeof(Record)) throw std::runtime_error("invalid trace size");
    std::vector<Record> records(size / sizeof(Record));
    std::ifstream input(path, std::ios::binary);
    if (!input.read(reinterpret_cast<char*>(records.data()), size))
        throw std::runtime_error("could not read trace");
    return records;
}

struct Limbs {
    // Both limbs have radix p^10, allowing exact arithmetic modulo p^20.
    wide lower, upper;
};

Limbs negate(Limbs value) {
    return {value.lower ? p10 - value.lower : 0,
            (2 * p10 - value.upper - bool(value.lower)) % p10};
}

Limbs add(Limbs a, Limbs b) {
    const wide sum = a.lower + b.lower;
    return {sum % p10, (a.upper + b.upper + (sum >= p10)) % p10};
}

Limbs multiply_negative(Limbs value, unsigned factor) {
    const wide low = value.lower * factor;
    return negate({low % p10, (value.upper * factor + low / p10) % p10});
}

wide local_multiply(wide value, unsigned factor) {
    wide result = 0;
    for (unsigned j = factor; j; j >>= 1) {
        if (j & 1) result = (result + value) % p15;
        value = (2 * value) % p15;
    }
    return result;
}

template<class T> class Map {
public:
    explicit Map(const fs::path& path) {
        const auto size = fs::file_size(path);
        if (!size || size % sizeof(T)) throw std::runtime_error("invalid mapped trace size");
        length = size / sizeof(T);
        const int file = open(path.c_str(), O_RDONLY);
        if (file < 0) throw std::runtime_error("cannot open mapped trace");
        mapping = mmap(nullptr, size, PROT_READ, MAP_SHARED, file, 0);
        close(file);
        if (mapping == MAP_FAILED) throw std::runtime_error("cannot map trace");
    }
    ~Map() { munmap(mapping, length * sizeof(T)); }
    Map(const Map&) = delete;
    Map& operator=(const Map&) = delete;
    const T& at(std::size_t index) const {
        if (index >= length) throw std::runtime_error("trace index outside map");
        return static_cast<const T*>(mapping)[index];
    }
private:
    std::size_t length = 0;
    void* mapping = nullptr;
};

struct Lift {
    wide quotient;
    u64 slope;
};

Lift add(const Lift& a, const Lift& b, int carry = 0) {
    wide sum = a.quotient + b.quotient + (carry < 0 ? p10 - 1 : carry);
    if (sum >= p10) sum -= p10;
    if (sum >= p10) sum -= p10;
    u64 slope = a.slope + b.slope;
    if (slope >= p4) slope -= p4;
    return {sum, slope};
}

struct CenteredLift {
    iwide center;
    Lift lift;
};

struct LeafPoint {
    CenteredLift value;
    u32 mask;
    auto key() const { return std::pair{value.center, value.lift.slope % p3}; }
};

std::array<std::vector<LeafPoint>, 16> build_leaves(const std::vector<unsigned>& sites) {
    std::array<Limbs, p> constants{};
    std::array<u64, p> slopes{};
    constants[0] = {1, 0};
    for (unsigned j = 1; j < p; ++j) {
        constants[j] = multiply_negative(constants[j - 1], width - j);
        const u64 c = constants[j - 1].lower % p4;
        slopes[j] = (c + p4 * width - slopes[j - 1] * (width - j)) % p4;
    }
    std::array<std::vector<LeafPoint>, 16> leaves;
    for (unsigned j = 0; j < leaves.size(); ++j) {
        const unsigned start = 31 * (j / 2) + 15 * (j % 2);
        const unsigned count = 1U << (15 + j % 2);
        auto& leaf = leaves[j];
        leaf.reserve(count);
        leaf.push_back({{0, {0, 0}}, 0});
        Limbs constant{};
        u64 slope = 0;
        for (u32 k = 1, mask = 0; k < count; ++k) {
            const unsigned bit = std::countr_zero(k);
            const u32 flag = 1U << bit;
            const unsigned site = sites.at(start + bit);
            const bool remove = mask & flag;
            const Limbs part = constants[site];
            constant = add(constant, remove ? negate(part) : part);
            slope += remove ? p4 - slopes[site] : slopes[site];
            if (slope >= p4) slope -= p4;
            mask ^= flag;
            const bool wrap = constant.lower > p10 / 2;
            wide high = constant.upper + wrap;
            if (high == p10) high = 0;
            const iwide center = iwide(constant.lower) - (wrap ? iwide(p10) : 0);
            leaf.push_back({{center, {high, slope}}, mask});
        }
        std::sort(leaf.begin(), leaf.end(), [](const LeafPoint& a, const LeafPoint& b) {
            return a.key() < b.key();
        });
        for (unsigned i = 1; i < count; ++i) {
            if (leaf[i - 1].key() == leaf[i].key())
                throw std::runtime_error("ambiguous ordinal in reconstructed leaf");
        }
    }
    return leaves;
}

class LiftTrace {
public:
    LiftTrace(const fs::path& dir, const std::vector<unsigned>& sites_)
        : sites(sites_), leaves(build_leaves(sites)) {
        for (unsigned i = 0; i < first.size(); ++i)
            first[i] = std::make_unique<Map<u64>>(file(dir, "first_", i));
        for (unsigned i = 0; i < second.size(); ++i)
            second[i] = std::make_unique<Map<Parent>>(file(dir, "second_", i));
    }
    Lift top(unsigned side, const Top& record) const {
        const auto left = second_at(2 * side, record.path >> 32);
        const auto right = second_at(2 * side + 1, u32(record.path));
        const iwide center = left.center + right.center;
        const Lift lift = add(left.lift, right.lift);
        const u64 slope = lift.slope % p3;
        const u64 expected_slope = side && slope ? p3 - slope : slope;
        if (center < -r3 || center > r3 ||
            u64(r3 + (side ? -center : center)) != record.key >> slope_bits ||
            expected_slope != (record.key & slope_mask))
            throw std::runtime_error("top trace key disagrees with physical mask");
        return lift;
    }

    void recover(unsigned side, u64 route, Mask& mask) const {
        recover_second(2 * side, route >> 32, mask);
        recover_second(2 * side + 1, u32(route), mask);
    }
private:
    const std::vector<unsigned>& sites;
    const std::array<std::vector<LeafPoint>, 16> leaves;
    std::array<std::unique_ptr<Map<u64>>, 8> first;
    std::array<std::unique_ptr<Map<Parent>>, 4> second;

    CenteredLift first_at(unsigned node, u64 index) const {
        const u64 path = first[node]->at(index);
        const unsigned l = 2 * node, r = l + 1;
        const auto& a = leaves[l].at(path >> 32).value;
        const auto& b = leaves[r].at(u32(path)).value;
        const iwide sum = a.center + b.center;
        const int carry = (sum > iwide(p10 / 2)) - (sum < -iwide(p10 / 2));
        const iwide center = sum - carry * iwide(p10);
        if (center < -r1 || center > r1)
            throw std::runtime_error("first trace center outside retained interval");
        // Removing the centered wrap from the low limb adds it to the quotient.
        return {center, add(a.lift, b.lift, carry)};
    }
    CenteredLift second_at(unsigned node, u64 index) const {
        const Parent& record = second[node]->at(index);
        const auto a = first_at(2 * node, record.path >> 32);
        const auto b = first_at(2 * node + 1, u32(record.path));
        const iwide center = a.center + b.center;
        const Lift lift = add(a.lift, b.lift);
        if (center < -r2 || center > r2 || wide(center + r2) != record.key() >> slope_bits ||
            lift.slope % p3 != (record.key_low & slope_mask))
            throw std::runtime_error("second trace key disagrees with physical mask");
        return {center, lift};
    }
    void recover_second(unsigned node, u64 index, Mask& mask) const {
        const u64 route = second[node]->at(index).path;
        recover_first(2 * node, route >> 32, mask);
        recover_first(2 * node + 1, u32(route), mask);
    }
    void recover_first(unsigned node, u64 index, Mask& mask) const {
        const u64 route = first[node]->at(index);
        recover_leaf(2 * node, route >> 32, mask);
        recover_leaf(2 * node + 1, u32(route), mask);
    }
    void recover_leaf(unsigned node, u64 index, Mask& mask) const {
        const unsigned start = 31 * (node / 2) + 15 * (node % 2);
        for (u32 bits = leaves[node].at(index).mask; bits; bits &= bits - 1) {
            const unsigned site = sites.at(start + std::countr_zero(bits));
            mask[site / 64] |= u64(1) << (site % 64);
        }
    }
};

using TerminalMask = std::array<u64, 2>;

u64 inverse(u64 value, u64 modulus) {
    std::int64_t a = modulus, b = value, x = 0, y = 1;
    while (b) {
        const auto quotient = a / b;
        const auto remainder = a % b;
        a = b;
        b = remainder;
        const auto z = x - quotient * y;
        x = y;
        y = z;
    }
    if (a != 1) throw std::runtime_error("nonunit inverse");
    return x < 0 ? x + modulus : x;
}

wide mul_p10(wide a, wide b) {
    const wide a0 = a % p5, a1 = a / p5, b0 = b % p5, b1 = b / p5;
    const wide lo = a0 * b0;
    return lo % p5 + p5 * ((lo / p5 + a0 * b1 + a1 * b0) % p5);
}

struct TerminalMenu {
    const Map<TerminalMask> masks;
    std::vector<wide> shifts;
    u64 inverse_unit;
    explicit TerminalMenu(const fs::path& path) : masks(path), shifts(p3) {
        if (fs::file_size(path) != sizeof(TerminalMask) * p3)
            throw std::runtime_error("invalid terminal catalogue size");
        Limbs multiplier{1, 0};
        for (unsigned j = 1; j <= 5 * p; ++j)
            multiplier = multiply_negative(multiplier, width - j);
        if (multiplier.lower % p5) throw std::runtime_error("terminal embedding valuation");
        // The global terminal multiplier has valuation five. Its derivative
        // has valuation at least four, and each local mask has guard p^5.
        // Neither the multiplier nor the local polynomial contributes a
        // parameter term to the embedded terminal masks modulo p^21.
        const wide unit = multiplier.lower / p5 + p5 * (multiplier.upper % p5);
        inverse_unit = inverse(u64(unit % p3), p3);
        std::array<wide, p> local{};
        local[0] = 1;
        for (unsigned j = 1; j < p; ++j)
            local[j] = p15 - local_multiply(local[j - 1], p - j);
        constexpr unsigned bits = 11;
        constexpr unsigned block = 1 << bits;
        std::array<std::array<wide, block>, 8> table{};
        for (unsigned i = 0; i < table.size(); ++i)
            for (unsigned j = 1; j < block; ++j) {
                const unsigned k = std::countr_zero(j);
                table[i][j] = table[i][j & (j - 1)] + local[169 + bits * i + k];
            }
        for (u32 label = 0; label < p3; ++label) {
            auto [left, right] = masks.at(label);
            if (left >> 44 || right >> 44) throw std::runtime_error("terminal mask overflow");
            wide value = 0;
            for (unsigned j = 0; j < 4; ++j) {
                value += table[j][left & (block - 1)] + table[j + 4][right & (block - 1)];
                left >>= bits;
                right >>= bits;
            }
            value %= p15;
            if (value % p5 || (value / p5) % p3 != label)
                throw std::runtime_error("terminal mask evaluation failed");
            shifts[label] = mul_p10(value / p5, unit);
        }
    }
    u32 cancellation(wide value) const {
        return u64((p3 - value % p3) % p3) * inverse_unit % p3;
    }
};

struct Point {
    // After division by the global guard p^13, the affine value is
    // constant + p^3 u * slope modulo p^7.
    u64 constant, slope, packed;
};

struct TopWithLift {
    Lift lift;
    u64 route;
};

void print_mask(const Mask& mask) {
    std::cout << std::hex << mask.back();
    for (auto k = mask.rbegin() + 1; k != mask.rend(); ++k)
        std::cout << std::setfill('0') << std::setw(16) << *k;
    std::cout << std::dec;
}

struct Search {
    const fs::path trace_dir;
    const LiftTrace& lift_trace;
    const TerminalMenu& terminal;
    std::array<std::vector<TopWithLift>, 2> used;
    std::vector<Point> points;

    void add_tile(unsigned tile, u64 maximum) {
        auto a = read<Top>(file(trace_dir, "top_", tile));
        auto b = read<Top>(file(trace_dir, "top_", tiles + tile));
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        std::array<std::vector<u32>, 2> indices{
            std::vector<u32>(a.size(), ~u32(0)), std::vector<u32>(b.size(), ~u32(0))
        };
        auto load = [&](unsigned side, u32 index, const Top& top) {
            u32& old = indices[side][index];
            if (old == ~u32(0)) {
                const auto lift = lift_trace.top(side, top);
                old = used[side].size();
                used[side].push_back({lift, top.path});
            }
            return old;
        };
        for (std::size_t i = 0, j = 0; i < a.size() && j < b.size() && points.size() < maximum;) {
            const u64 ai = a[i].key >> slope_bits, bj = b[j].key >> slope_bits;
            if (ai < bj) { ++i; continue; }
            if (bj < ai) { ++j; continue; }
            const auto first_i = i, first_j = j;
            while (i < a.size() && a[i].key >> slope_bits == ai) ++i;
            while (j < b.size() && b[j].key >> slope_bits == bj) ++j;
            for (std::size_t x = first_i; x < i && points.size() < maximum; ++x)
                for (std::size_t y = first_j; y < j && points.size() < maximum; ++y) {
                    const u32 ax = load(0, x, a[x]), by = load(1, y, b[y]);
                    // Matched centered keys have opposite physical constants
                    // below p^10. Add the upper limbs, then cancel three digits.
                    const Lift lift = add(used[0][ax].lift, used[1][by].lift);
                    wide combined = lift.quotient + terminal.shifts[terminal.cancellation(lift.quotient)];
                    if (combined >= p10) combined -= p10;
                    if (combined % p3) throw std::runtime_error("combined guard failure");
                    points.push_back({u64(combined / p3), lift.slope, (u64(ax) << 32) | by});
                }
        }
        std::cerr << "tile " << tile << ", masks " << points.size() << ", top traces "
                  << used[0].size() << ' ' << used[1].size() << std::endl;
    }

    void witness(const Point& point) {
        const auto& left = used[0].at(point.packed >> 32);
        const auto& right = used[1].at(u32(point.packed));
        Mask earliest{};
        lift_trace.recover(0, left.route, earliest);
        lift_trace.recover(1, right.route, earliest);
        const u32 label = terminal.cancellation(add(left.lift, right.lift).quotient);
        const auto [low, high] = terminal.masks.at(label);
        print_mask(earliest);
        std::cout << ' ' << std::hex << low << ' ' << high << std::dec
                  << "   " << point.constant << ' ' << point.slope << ' ' << label << std::endl;
    }

    void classify(u32 target) {
        std::vector<u32> offsets(p3 + 1);
        for (const Point& point : points) ++offsets[point.constant % p3 + 1];
        for (u32 k = 1; k <= p3; ++k) offsets[k] += offsets[k - 1];
        std::vector<u32> index(points.size());
        {
            std::vector<u32> cursor = offsets;
            for (u32 i = 0; i < points.size(); ++i)
                index[cursor[points[i].constant % p3]++] = i;
        }
        std::vector<u32> inv(p3);
        for (u32 j = 1; j < p3; ++j) if (j % p) inv[j] = inverse(j, p3);
        std::vector<std::uint16_t> forbidden(p3, p);
        std::vector<std::array<u32, 2>> first(p3);
        u64 tested = 0, eligible = 0;
        for (u32 label = 0; label < p3; ++label) {
            for (u32 i = offsets[label]; i < offsets[label + 1]; ++i) {
                const auto& a = points[index[i]];
                for (u32 j = i + 1; j < offsets[label + 1]; ++j) {
                    ++tested;
                    const auto& b = points[index[j]];
                    const u64 da = (p4 + a.constant / p3 - b.constant / p3) % p4;
                    const u64 db = (p4 + a.slope - b.slope) % p4;
                    if (db % p == 0) continue;
                    ++eligible;
                    const u32 inverse_db = inv[db % p3];
                    const u32 u = ((p3 - da % p3) % p3 * inverse_db) % p3;
                    if (forbidden[u] == p + 1) continue;
                    const u64 lifted = (da + u64(u) * db) % p4;
                    if (lifted % p3) throw std::runtime_error("incorrect coarse root");
                    // For u + p^3 t, the next digit vanishes at exactly one t mod p.
                    const u32 bad = ((p - lifted / p3) % p * (inverse_db % p)) % p;
                    if (forbidden[u] == p) {
                        forbidden[u] = bad;
                        first[u] = {index[i], index[j]};
                    } else if (forbidden[u] != bad) {
                        if (u == target) {
                            std::cout << "Adaptive u=" << target << " forbidden digits "
                                      << forbidden[u] << ' ' << bad << '\n';
                            witness(points[first[u][0]]);
                            witness(points[first[u][1]]);
                            witness(a);
                            witness(b);
                        }
                        forbidden[u] = p + 1;
                    }
                }
            }
        }
        const auto zero = std::count(forbidden.begin(), forbidden.end(), p);
        const auto two = std::count(forbidden.begin(), forbidden.end(), p + 1);
        std::cout << "Pairs " << tested << ", unit slopes " << eligible
                  << ", classes none " << zero << ", one " << p3 - zero - two
                  << ", two " << two << std::endl;
        if (two != p3) throw std::runtime_error("some parameter classes have no certified switch");
    }
};
}

int main(int argc, char** argv) {
    static_assert(std::endian::native == std::endian::little);
    if (argc != 3 && argc != 4)
        throw std::invalid_argument("expected trace directory, terminal catalogue, and optional witness parameter");
    const fs::path directory = argv[1];
    constexpr u64 maximum = 118'000'000;
    const u64 target = argc == 4 ? std::stoull(argv[3]) : 0;
    if (target >= p3) throw std::invalid_argument("witness parameter outside the effective coarse period");
    std::vector<unsigned> sites;
    for (unsigned j = 0; j < p; ++j)
        if (std::find(anchors.begin(), anchors.end(), j) == anchors.end()) sites.push_back(j);
    const TerminalMenu terminal(argv[2]);
    std::cerr << "Verified terminal catalogue" << std::endl;
    const LiftTrace lift_trace(directory, sites);
    Search search{directory, lift_trace, terminal, {}, {}};
    search.points.reserve(maximum);
    for (unsigned tile = 0; tile < 2 && search.points.size() < maximum; ++tile)
        search.add_tile(tile, maximum);
    if (search.points.size() != maximum) throw std::runtime_error("insufficient retained root routes");
    search.classify(target);
}
