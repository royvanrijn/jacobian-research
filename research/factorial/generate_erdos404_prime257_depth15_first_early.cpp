#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <type_traits>
#include <iostream>
#include <stdexcept>
#include <vector>

// Exact early three-layer enumeration. Every record is a sum of masks
// on disjoint child sites. The default specializes at N=257^15.
// ERDOS404_DEPTH15_AFFINE=1 retains the derivative modulo 257^2.
// ERDOS404_FIRST_DEPTH16_CORE=1 writes low-four-digit shards at N=257^16*u.
// ERDOS404_DEPTH16_PARAMETER selects u and defaults to 1.

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
using Signed=__int128;
constexpr Word p=257;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};

constexpr Wide power(unsigned exponent) {
    Wide value=1;
    for (unsigned j=0;j<exponent;++j) value*=p;
    return value;
}

#ifndef ERDOS404_DEPTH15_AFFINE
#define ERDOS404_DEPTH15_AFFINE 0
#endif
#ifndef ERDOS404_FIRST_DEPTH16_CORE
#define ERDOS404_FIRST_DEPTH16_CORE 0
#endif
#ifndef ERDOS404_DEPTH16_PARAMETER
#define ERDOS404_DEPTH16_PARAMETER 1
#endif
constexpr unsigned depth16_parameter=ERDOS404_DEPTH16_PARAMETER;
static_assert(depth16_parameter < 257*257);
constexpr bool affine=ERDOS404_DEPTH15_AFFINE, depth16=ERDOS404_FIRST_DEPTH16_CORE;
static_assert(!(affine && depth16));
using Upper=std::conditional_t<depth16,Wide,Word>;
constexpr Signed guard=power(10);
constexpr Upper high_order=power(depth16?8:7);
constexpr Word projection=power(depth16?4:3), tile_size=Word{1}<<28;
constexpr unsigned tiles=depth16?(projection+tile_size-1)/tile_size:1;
constexpr unsigned upper_bits=depth16?65:57;
constexpr Upper upper_mask=(Upper{1}<<upper_bits)-1;
constexpr Word slope_order=power(2);
constexpr unsigned slope_bits=affine?17:0, payload_bits=upper_bits+slope_bits;
constexpr unsigned loose_tag_bits=depth16?1:slope_bits;
constexpr Word slope_mask=(Word{1}<<slope_bits)-1;

struct Loose {
    Word top, rest, upper;
    static Loose encode(Wide key, Upper upper_, Word slope_) {
        const Word tag=depth16?Word(Wide(upper_)>>64):(slope_&slope_mask);
        return {(Word(key>>64)<<loose_tag_bits)|tag,Word(key),Word(upper_)};
    }
    Wide key() const { return (Wide(top>>loose_tag_bits)<<64)|rest; }
    Upper high() const {
        if constexpr (depth16) return (Wide(top&1)<<64)|upper;
        else return upper;
    }
    Word slope() const { return top&slope_mask; }
    bool operator<(const Loose& rhs) const {
        if ((top>>loose_tag_bits)!=(rhs.top>>loose_tag_bits))
            return (top>>loose_tag_bits)<(rhs.top>>loose_tag_bits);
        return rest<rhs.rest;
    }
};
static_assert(sizeof(Loose)==24);

struct Packed {
    Wide value;
    static Packed encode(Wide key, Upper upper, Word slope) {
        return {(key<<payload_bits)|(Wide(upper)<<slope_bits)|(slope&slope_mask)};
    }
    Wide key() const { return value >> payload_bits; }
    Upper high() const { return Upper(value>>slope_bits)&upper_mask; }
    Word slope() const { return Word(value)&slope_mask; }
    bool operator<(const Packed& rhs) const { return value<rhs.value; }
};
static_assert(sizeof(Packed)==16);

template<class T>
struct Group {
    Signed radius=0;
    std::vector<T> list;
    Signed residue(const T& item) const { return Signed(item.key())-radius; }
};

struct Weight { Signed lower; Upper upper; Word slope; };
std::array<Weight,p> weights() {
    std::array<Weight,p> result{};
    result[0]={1,0,0};
    for (unsigned j=1;j<p;++j) {
        const Word factor=3*p-j;
        const auto [low,high,slope]=result[j-1];
        const Wide product=Wide(low)*factor;
        const Signed remainder=product%guard;
        if constexpr (depth16) {
            // Multiplication by p^16*u-factor adds p^6*u*low to the quotient
            // above the p^10 guard and leaves the lower remainder unchanged.
            const Upper quotient=(Wide(high)*factor+product/guard+(remainder!=0))%high_order;
            const Upper correction=power(6)*(low%power(2))*depth16_parameter;
            result[j]={remainder?guard-remainder:0,(high_order-quotient+correction)%high_order,0};
        } else {
            const Word quotient=(Wide(high)*factor+product/guard)%high_order;
            const Word derivative=(Word(low%power(2))+Word(power(2))*(factor+1)-factor*slope)%power(2);
            result[j]={remainder?guard-remainder:0,(high_order-quotient-(remainder!=0))%high_order,derivative};
        }
    }
    if constexpr (!affine && !depth16) {
        for (auto& item:result) item.upper=(item.upper+power(5)*item.slope)%high_order;
    }
    return result;
}

Group<Loose> leaf(const std::vector<unsigned>& sites,const std::array<Weight,p>& values,
    unsigned first,unsigned count) {
    Group<Loose> out;
    out.radius=guard/2;
    out.list.reserve(Word{1}<<count);
    Signed value=0;
    Upper upper=0;
    Word mask=0,slope=0;
    for (Word k=0;k<(Word{1}<<count);++k) {
        if (k) {
            const unsigned bit=std::countr_zero(k);
            const Word flag=Word{1}<<bit;
            const auto part=values[sites[first+bit]];
            if (mask&flag) {
                value+=guard-part.lower;
                upper+=high_order-part.upper-1;
                slope+=slope_order-part.slope;
            } else {
                value+=part.lower;
                upper+=part.upper;
                slope+=part.slope;
            }
            if (value>=guard) {
                value-=guard;
                ++upper;
            }
            if (upper>=high_order) upper-=high_order;
            if (slope>=slope_order) slope-=slope_order;
            mask^=flag;
        }
        Signed centered=value;
        Upper quotient=upper;
        if (centered>out.radius) {
            centered-=guard;
            if (++quotient==high_order) quotient=0;
        }
        out.list.push_back(Loose::encode(Wide(centered+out.radius),quotient,slope));
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

template<class T,class U>
Group<T> merge(const Group<U>& left,const Group<U>& right,Signed radius,bool circular,
    std::size_t reserve) {
    Group<T> out;
    out.radius=radius;
    if constexpr(sizeof(T)==16) {
        if (((Wide(radius*2)<<payload_bits)>>payload_bits)!=Wide(radius*2))
            throw std::runtime_error("packed residue overflow");
    }
    out.list.reserve(reserve);
    for (int wrap=circular?-1:0;wrap<=(circular?1:0);++wrap) {
        std::size_t j=right.list.size(),end=j;
        for (const auto& a:left.list) {
            const Signed x=left.residue(a)-wrap*guard;
            while (j && x+right.residue(right.list[j-1])>=-radius) --j;
            while (end && x+right.residue(right.list[end-1])>radius) --end;
            for (std::size_t k=j;k<end;++k) {
                const auto& b=right.list[k];
                const Upper q=(a.high()+b.high()+high_order+wrap)%high_order;
                out.list.push_back(T::encode(Wide(x+right.residue(b)+radius),q,(a.slope()+b.slope())%slope_order));
            }
        }
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

template<bool Affine,bool Depth16>
auto stream_point(Word label, Word upper, Word slope) {
    if constexpr (Depth16) {
        return std::array<std::uint32_t,3>{std::uint32_t(label),std::uint32_t(upper),
            std::uint32_t((label>>32)|((upper>>32)<<1))};
    } else if constexpr (Affine) {
        return std::array<std::uint32_t,3>{std::uint32_t(label),std::uint32_t(upper),
            std::uint32_t((slope<<1)|(upper>>32))};
    } else {
        return (label<<33)|upper;
    }
}

void catalogue(const Group<Packed>& left,const Group<Packed>& right,const std::filesystem::path& directory) {
    const auto& a=left.list;
    const auto& b=right.list;
    Word count=0;
    std::size_t i=0,j=b.size();
    using Point=decltype(stream_point<affine,depth16>(0,0,0));
    std::array<std::vector<Point>,tiles> buffers;
    std::array<std::ofstream,tiles> outputs;
    std::array<Word,tiles> sizes{};
    for (unsigned tile=0;tile<tiles;++tile) {
        if constexpr (depth16) {
            outputs[tile].open(directory/("tile_"+std::to_string(tile)+".bin"),std::ios::binary);
            if (!outputs[tile]) throw std::runtime_error("could not write early shard");
        }
        buffers[tile].reserve(depth16?(1U<<18):(1U<<20));
    }
    const auto write=[&](unsigned tile) {
        auto& chunk=buffers[tile];
        std::ostream& out=depth16?static_cast<std::ostream&>(outputs[tile]):std::cout;
        out.write(reinterpret_cast<const char*>(chunk.data()),chunk.size()*sizeof(Point));
        if (!out) throw std::runtime_error("early stream write failed");
        chunk.clear();
    };
    while (i<a.size() && j) {
        const Signed key=left.residue(a[i]);
        const Signed sum=key+right.residue(b[j-1]);
        if (sum<0) {++i;continue;}
        if (sum>0) {--j;continue;}
        const std::size_t start=i,end=j;
        while (j && right.residue(b[j-1])==-key) --j;
        while (i<a.size() && left.residue(a[i])==key) ++i;
        for (std::size_t s=start;s<i;++s) for (std::size_t t=j;t<end;++t) {
            Upper q=a[s].high()+b[t].high();
            if (q>=high_order) q-=high_order;
            const Word label=q%projection;
            // The depth-fifteen complementary-label join stores its carry here.
            // At depth sixteen the tiled three-way join computes its own carry.
            const Word upper=depth16?Word(q/projection):Word((q/projection+(label!=0))%power(4));
            const Word slope=(a[s].slope()+b[t].slope())%slope_order;
            const unsigned tile=depth16?label/tile_size:0;
            auto& chunk=buffers[tile];
            chunk.push_back(stream_point<affine,depth16>(label,upper,slope));
            if (chunk.size()==chunk.capacity()) write(tile);
            ++count;
            ++sizes[tile];
        }
    }
    for (unsigned tile=0;tile<tiles;++tile) {
        if (!buffers[tile].empty()) write(tile);
        if constexpr (depth16) std::cerr << "Early tile " << tile << ' ' << sizes[tile] << " records\n";
    }
    std::cerr << "Early exact root masks " << count << '\n';
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        std::ios::sync_with_stdio(false);
        if (argc!=(depth16?2:1))
            throw std::invalid_argument(depth16?"expected early shard directory":"expected no arguments");
        std::vector<unsigned> sites;
        for (unsigned i=0;i<p;++i)
            if (std::find(anchors.begin(),anchors.end(),i)==anchors.end()) sites.push_back(i);
        const auto input=weights();
        std::array<Group<Loose>,16> leaves;
        std::array<Group<Loose>,8> first;
        std::array<Group<Packed>,4> second;
        std::array<Group<Packed>,2> third;
        constexpr Signed r1=(guard>>7)*2, r2=guard>>31, r3=(guard>>56)/2;
        if (sites.size()!=248) throw std::runtime_error("unexpected free site count");
        // Eight adjacent pairs of leaves cover 31 sites each.
        for (unsigned j=0;j<16;++j)
            leaves[j]=leaf(sites,input,31*(j/2)+15*(j%2),15+(j%2));
#pragma omp parallel for num_threads(8)
        for (unsigned j=0;j<8;++j) {
            first[j]=merge<Loose>(leaves[j*2],leaves[j*2+1],r1,true,depth16?68'000'000:(Word{1}<<26));
#pragma omp critical
            std::cerr << "First " << j << ' ' << first[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(4)
        for (unsigned j=0;j<4;++j) {
            second[j]=merge<Packed>(first[j*2],first[j*2+1],r2,false,depth16?135'000'000:(Word{1}<<27));
            first[j*2].list.clear();
            first[j*2].list.shrink_to_fit();
            first[j*2+1].list.clear();
            first[j*2+1].list.shrink_to_fit();
#pragma omp critical
            std::cerr << "Second " << j << ' ' << second[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(2)
        for (unsigned j=0;j<2;++j) {
            third[j]=merge<Packed>(second[j*2],second[j*2+1],r3,false,depth16?270'000'000:(Word{1}<<28));
            second[j*2].list.clear();
            second[j*2].list.shrink_to_fit();
            second[j*2+1].list.clear();
            second[j*2+1].list.shrink_to_fit();
#pragma omp critical
            std::cerr << "Third " << j << ' ' << third[j].list.size() << '\n';
        }
        catalogue(third[0],third[1],depth16?argv[1]:"");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
