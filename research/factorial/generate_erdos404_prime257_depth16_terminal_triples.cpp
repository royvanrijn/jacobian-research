// Search one 88-site terminal catalogue fixing five digits and supplying three.
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using u128 = unsigned __int128;
constexpr u32 p = 257;
constexpr u32 p2 = p*p;
constexpr u32 p3 = p2*p;
constexpr u64 p5 = u64(p2)*p3;
constexpr u128 p8 = u128(p3)*p5;
constexpr u32 block_bits = 22;
constexpr u32 block_size = 1U << block_bits;
constexpr u32 digit_mask = block_size-1;

struct Leaves {
    std::vector<u32> begin;
    std::vector<u64> points;
};

Leaves build_leaves(const std::array<u128,p>& weights, u32 start) {
    std::vector<u32> keys(block_size), sizes(p3);
    std::vector<u64> points(block_size);
    u128 sum = 0;
    for (u32 k=0, mask=0; k<block_size; ++k) {
        if (k) {
            unsigned bit = std::countr_zero(k);
            u32 flag = 1U<<bit;
            u128 weight = weights[start+bit];
            sum += (mask&flag) ? p8-weight : weight;
            if (sum>=p8) sum -= p8;
            mask ^= flag;
        }
        u64 q = sum/p3;
        u32 key = sum-u128(q)*p3;
        keys[k] = key;
        points[k] = (q<<block_bits)|mask;
        ++sizes[key];
    }
    Leaves out;
    out.begin.resize(p3+1);
    out.points.resize(block_size);
    for (u32 k=0; k<p3; ++k) {
        out.begin[k+1] = out.begin[k]+sizes[k];
        sizes[k] = out.begin[k];
    }
    for (u32 k=0; k<block_size; ++k)
        out.points[sizes[keys[k]]++] = points[k];
    return out;
}

struct ParentPoint {
    u32 low, high;
    u64 mask;
};

struct Parents {
    std::array<u32,p2+1> begin{};
    std::vector<ParentPoint> points;
};

Parents build_parents(const Leaves& a, const Leaves& b, u32 target) {
    std::array<u32,p2> sizes{};
    std::vector<ParentPoint> points;
    points.reserve(1'200'000);
    for (u32 x=0; x<p3; ++x) {
        u32 y = x<=target ? target-x : target+p3-x;
        u64 carry = x>target;
        for (u32 i=a.begin[x]; i<a.begin[x+1]; ++i)
            for (u32 j=b.begin[y]; j<b.begin[y+1]; ++j) {
                u64 s = a.points[i], t = b.points[j];
                u64 q = (s>>block_bits)+(t>>block_bits)+carry;
                if (q>=p5) q -= p5;
                u32 high = q/p2;
                u32 low = q-u64(high)*p2;
                u64 mask = (s&digit_mask)|((t&digit_mask)<<block_bits);
                ++sizes[low];
                points.push_back({low,high,mask});
            }
    }
    Parents out;
    out.points.resize(points.size());
    for (u32 k=0; k<p2; ++k) {
        out.begin[k+1] = out.begin[k]+sizes[k];
        sizes[k] = out.begin[k];
    }
    for (const auto& item:points)
        out.points[sizes[item.low]++] = item;
    return out;
}

struct Mask { u64 left, right; };
constexpr u64 absent = u64(1)<<63;

u64 join(const Parents& a, const Parents& b, bool first_carry,
         std::vector<Mask>& witness) {
    u64 hits = 0;
    for (u32 x=0; x<p2; ++x) {
        u32 x_with_carry = x+first_carry;
        u32 y = x_with_carry ? p2-x_with_carry : 0;
        bool carry = x_with_carry != 0;
        for (u32 i=a.begin[x]; i<a.begin[x+1]; ++i)
            for (u32 j=b.begin[y]; j<b.begin[y+1]; ++j) {
                u32 z = a.points[i].high+b.points[j].high+carry;
                if (z>=p3) z -= p3;
                if (witness[z].left==absent) {
                    witness[z] = {a.points[i].mask,b.points[j].mask};
                    ++hits;
                }
            }
    }
    return hits;
}

void replay(const std::vector<Mask>& masks, const std::array<u128,p>& weights,
            u32 first, u64 expected_hits) {
    constexpr u32 chunk_bits = 11;
    constexpr u32 chunk_mask = (1U<<chunk_bits)-1;
    std::array<std::array<u128,1U<<chunk_bits>,8> chunk{};
    for (u32 i=0; i<chunk.size(); ++i)
        for (u32 j=1; j<=chunk_mask; ++j) {
            unsigned k = std::countr_zero(j);
            chunk[i][j] = chunk[i][j&(j-1)]+weights[first+i*chunk_bits+k];
        }
    u64 hits = 0;
    for (u32 z=0; z<p3; ++z) {
        auto [left,right] = masks[z];
        if (left==absent) continue;
        if ((left>>(2*block_bits)) || (right>>(2*block_bits)))
            throw std::runtime_error("unexpected witness bit");
        u128 value = 0;
        for (u32 j=0; j<4; ++j) {
            value += chunk[j][left&chunk_mask]+chunk[j+4][right&chunk_mask];
            left >>= chunk_bits;
            right >>= chunk_bits;
        }
        if (value%p8 != u128(z)*p5)
            throw std::runtime_error("literal mask sum mismatch");
        ++hits;
    }
    if (hits!=expected_hits) throw std::runtime_error("incorrect distinct count");
}

int main(int argc, char** argv) {
    static_assert(std::endian::native == std::endian::little);
    if (argc!=4) throw std::invalid_argument("expected start, attempt cap, output");
    u32 first = std::stoul(argv[1]);
    u32 limit = std::stoul(argv[2]);
    if (first < 81 || first+4*block_bits>p || limit>p3)
        throw std::invalid_argument("invalid terminal range or cap");
    std::array<u128,p> weights{};
    weights[0] = 1;
    for (u32 j=1; j<p; ++j)
        weights[j] = p8-(weights[j-1]*(p-j))%p8;
    std::array<Leaves,4> leaves;
    for (unsigned j=0; j<4; ++j)
        leaves[j] = build_leaves(weights,first+j*block_bits);
    std::vector<Mask> witness(p3,{absent,0});
    u64 hits = 0;
    for (u32 k=0; k<limit && hits<p3; ++k) {
        u32 anchor = u64(k)*1'234'567%p3;
        auto left = build_parents(leaves[0],leaves[1],anchor);
        auto right = build_parents(leaves[2],leaves[3],anchor ? p3-anchor : 0);
        const u64 step = join(left,right,anchor!=0,witness);
        hits += step;
        std::cerr << "partition=" << anchor << " left=" << left.points.size()
                  << " right=" << right.points.size() << " new=" << step
                  << " remaining=" << p3-hits << '\n';
    }
    replay(witness,weights,first,hits);
    std::ofstream out(argv[3],std::ios::binary);
    if (!out.write(reinterpret_cast<const char*>(witness.data()),
                   sizeof(Mask)*witness.size()))
        throw std::runtime_error("failed to write terminal masks");
    std::cerr << "Audited masks " << hits << " of " << p3 << '\n';
    return hits==p3 ? 0 : 1;
}
