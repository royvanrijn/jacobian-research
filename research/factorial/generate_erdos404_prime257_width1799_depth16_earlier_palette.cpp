// Find a two-digit palette in the earliest layer of W=7p, with guard p^12.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint64_t;
using Index = std::uint32_t;
using Wide = unsigned __int128;
using Signed = __int128;
constexpr Word p = 257;
constexpr Word width = 7*p;
constexpr Word fine_order = p*p;
constexpr unsigned fine_bits = 17;
constexpr Word fine_mask = (Word{1} << fine_bits) - 1;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr unsigned strips = 8;

constexpr Wide power(unsigned exponent) {
    Wide result = 1;
    for (unsigned j = 0; j < exponent; ++j) result *= p;
    return result;
}

struct Entry {
    Word low, high, path;
    Signed center(Signed radius) const {
        return Signed(((Wide(high) << 64) | low) >> fine_bits) - radius;
    }
    Word upper() const { return low & fine_mask; }
    bool operator<(const Entry& other) const {
        return high != other.high ? high < other.high : low < other.low;
    }
};

Entry entry(Signed residue, Signed radius, Word upper, Word path) {
    const Wide key = (Wide(residue + radius) << fine_bits) | upper;
    return {Word(key), Word(key >> 64), path};
}

struct Group {
    Signed radius = 0;
    std::vector<Entry> list;
};

struct Range {
    Signed low, high;
};

struct Problem {
    static constexpr Signed guard = power(12);
    static constexpr Wide precision = power(14);
    static constexpr Signed first_radius = 3 * (guard >> 7);
    static constexpr Signed second_radius = guard >> 31;
    static constexpr Signed third_radius = 3 * (guard >> 56) / 4;
    static constexpr std::size_t first_cap = 104'000'000, second_cap = 207'000'000;
    std::vector<unsigned> sites;
    std::array<Wide,p> weights{};

    Problem() {
        for (unsigned j = 0; j < p; ++j)
            if (std::find(anchors.begin(), anchors.end(), j) == anchors.end()) sites.push_back(j);
        weights[0] = 1;
        for (unsigned j = 1; j < p; ++j) {
            const Wide magnitude = weights[j-1] * (width - j) % precision;
            weights[j] = magnitude ? precision - magnitude : 0;
        }
    }
};

Group leaf(const Problem& problem, unsigned node) {
    Group result;
    result.radius = problem.guard / 2;
    const unsigned start = 31*(node/2) + 15*(node%2);
    const Index count = Index{1} << (15 + node%2);
    result.list.reserve(count);
    Wide sum = 0;
    for (Index i = 0, mask = 0; i < count; ++i) {
        if (i) {
            const unsigned bit = std::countr_zero(i);
            const Index flag = Index{1} << bit;
            const Wide w = problem.weights[problem.sites[start + bit]];
            sum += mask & flag ? problem.precision - w : w;
            if (sum >= problem.precision) sum -= problem.precision;
            mask ^= flag;
        }
        Signed center = sum % problem.guard;
        Word high = sum / problem.guard;
        if (center > result.radius) {
            center -= problem.guard;
            if (++high == fine_order) high = 0;
        }
        result.list.push_back(entry(center, result.radius, high, mask));
    }
    std::sort(result.list.begin(), result.list.end());
    return result;
}

template<class Emit>
void range_join(const Group& left, const Group& right, Range range, Signed subtract, Emit emit) {
    std::size_t first = right.list.size(), stop = first;
    for (std::size_t i = 0; i < left.list.size(); ++i) {
        const Entry& a = left.list[i];
        const Signed x = a.center(left.radius) - subtract;
        while (first && x + right.list[first-1].center(right.radius) >= range.low) --first;
        while (stop && x + right.list[stop-1].center(right.radius) >= range.high) --stop;
        for (std::size_t j = first; j < stop; ++j) {
            const Entry& b = right.list[j];
            emit(x + b.center(right.radius), a.upper() + b.upper(), (Word(i) << 32) | j);
        }
    }
}

Group parent(const Problem& problem, const Group& left, const Group& right,
             Signed radius, std::size_t cap, bool circular) {
    Group result;
    result.radius = radius;
    result.list.reserve(cap);
    for (int wrap = circular ? -1 : 0; wrap <= (circular ? 1 : 0); ++wrap)
        range_join(left, right, {-radius, radius+1}, wrap*problem.guard,
            [&](Signed center, Word upper, Word path) {
                if (result.list.size() == cap) throw std::runtime_error("centered list exceeded cap");
                result.list.push_back(entry(center, radius, (upper + fine_order + wrap) % fine_order, path));
            });
    std::sort(result.list.begin(), result.list.end());
    return result;
}

std::vector<Index> binary_masks(const Group& parent, const Group& left, const Group& right) {
    std::vector<Index> result;
    result.reserve(parent.list.size());
    for (const Entry& item : parent.list) {
        const Word a = left.list[item.path >> 32].path;
        const Word b = right.list[Index(item.path)].path;
        result.push_back(Index(a | (b << 15)));
    }
    return result;
}

struct Trace {
    std::array<Group,4> second;
    std::array<std::vector<Index>,8> first_masks;

    explicit Trace(const Problem& problem) {
        std::array<Group,16> leaves;
        for (unsigned j = 0; j < leaves.size(); ++j) leaves[j] = leaf(problem, j);
        for (unsigned j = 0; j < 4; ++j) {
            auto task = std::async(std::launch::async, [&] {
                return parent(problem, leaves[4*j], leaves[4*j+1], problem.first_radius,
                              problem.first_cap, true);
            });
            const auto right = parent(problem, leaves[4*j+2], leaves[4*j+3], problem.first_radius,
                                      problem.first_cap, true);
            const auto left = task.get();
            first_masks[2*j] = binary_masks(left, leaves[4*j], leaves[4*j+1]);
            first_masks[2*j+1] = binary_masks(right, leaves[4*j+2], leaves[4*j+3]);
            second[j] = parent(problem, left, right, problem.second_radius, problem.second_cap, false);
            std::cerr << "Second node " << j << ' ' << left.list.size() << ' ' << right.list.size()
                      << ' ' << second[j].list.size() << std::endl;
        }
    }

    using Mask = std::array<Word,5>;
    void recover_half(const Problem& problem, unsigned side, Word route, Mask& mask) const {
        for (unsigned child = 0; child < 2; ++child) {
            const auto& group = second[2*side + child];
            const Word path = group.list.at(child ? Index(route) : route >> 32).path;
            for (unsigned subedge = 0; subedge < 2; ++subedge) {
                const unsigned leaf = 4*side + 2*child + subedge;
                const Index bits = first_masks[leaf].at(subedge ? Index(path) : path >> 32);
                for (Index rest = bits; rest; rest &= rest - 1) {
                    const unsigned site = problem.sites[31*leaf + std::countr_zero(rest)];
                    mask[site/64] |= Word{1} << (site%64);
                }
            }
        }
    }
};

struct Record { Word nonzero_key = 0, route = 0; };

struct Table {
    std::vector<Record> data;
    std::size_t used = 0;
    explicit Table(unsigned bits): data(std::size_t{1} << bits) {}

    static Word hash(Word z) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    void reset() {
        if (used) std::fill(data.begin(), data.end(), Record{});
        used = 0;
    }

    void insert(Word center, Word upper, Word route) {
        if (used >= data.size()*3/4) throw std::runtime_error("top strip table exceeded cap");
        const Word mask = data.size() - 1;
        Word i = hash(center) & mask;
        while (data[i].nonzero_key) i = (i + 1) & mask;
        data[i] = {((center << fine_bits) | upper) + 1, route};
        ++used;
    }

    template<class Emit> void matches(Word center, Emit emit) const {
        const Word mask = data.size() - 1;
        for (Word i = hash(center) & mask; data[i].nonzero_key; i = (i + 1) & mask) {
            const Word key = data[i].nonzero_key - 1;
            if (key >> fine_bits == center) emit(key & fine_mask, data[i].route);
        }
    }
};

struct Palette {
    std::vector<Trace::Mask> witnesses = std::vector<Trace::Mask>(fine_order);
    std::vector<bool> known = std::vector<bool>(fine_order);
    Word roots = 0, count = 0;

    void add(const Problem& problem, const Trace& trace, Word high, Word left, Word right) {
        ++roots;
        const Word value = high % fine_order;
        if (!known[value]) {
            trace.recover_half(problem, 0, left, witnesses[value]);
            trace.recover_half(problem, 1, right, witnesses[value]);
            known[value] = true;
            ++count;
        }
    }
    Word excluded_unit() const {
        std::vector<Word> holes;
        for (Word z = 0; z < fine_order; ++z) if (!known[z]) holes.push_back(z);
        if (holes.size() > fine_order/2) return 0;
        for (Word delta = 1; delta < fine_order; ++delta)
            if (delta % p && std::none_of(holes.begin(), holes.end(),
                                         [&](Word z) { return !known[(z+delta)%fine_order]; }))
                return delta;
        return 0;
    }
    void write(std::ostream& out) const {
        for (Word value = 0; value < fine_order; ++value) {
            if (!known[value]) continue;
            const auto& mask = witnesses[value];
            out << value << ' ' << std::hex << mask.back();
            for (auto k = mask.rbegin() + 1; k != mask.rend(); ++k)
                out << std::setfill('0') << std::setw(16) << *k;
            out << std::dec << '\n';
        }
    }
};

void generate(const std::string& path) {
    const Problem problem;
    const Trace trace(problem);
    Table table(28);
    Palette palette;
    const Signed radius = problem.third_radius, span = 2*radius + 1;
    for (unsigned i = 0; i < strips; ++i) {
        const Signed first = -radius + i*span/strips;
        const Signed last = -radius + (i+1)*span/strips;
        table.reset();
        range_join(trace.second[0], trace.second[1], {first, last}, 0,
            [&](Signed x, Word q, Word path) { table.insert(x - first, q % fine_order, path); });
        Word visited = 0;
        range_join(trace.second[2], trace.second[3], {-last+1, -first+1}, 0,
            [&](Signed x, Word q, Word path) {
                ++visited;
                table.matches(-x-first, [&](Word left, Word route) {
                    palette.add(problem, trace, left+q, route, path);
                });
            });
        std::cerr << "Strip " << i << " partial masks " << table.used << ':' << visited
                  << " roots " << palette.roots << " covered " << palette.count << std::endl;
        if (fine_order - palette.count <= p && palette.excluded_unit()) break;
    }
    const Word delta = palette.excluded_unit();
    std::cerr << "Missing " << fine_order - palette.count << " excluded unit " << delta << std::endl;
    std::ofstream out(path);
    palette.write(out);
    if (!out || !delta) throw std::runtime_error("no certified missing unit difference");
}
}

int main(int argc, char** argv) {
    if (argc != 2) throw std::invalid_argument("expected output mask file");
    generate(argv[1]);
    return 0;
}
