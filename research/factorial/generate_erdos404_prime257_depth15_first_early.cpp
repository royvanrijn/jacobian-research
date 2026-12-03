#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

// Exact early three-layer enumeration. Every record is a sum of masks
// on disjoint child sites. The default specializes at N=257^15.
// ERDOS404_DEPTH15_AFFINE=1 retains the derivative modulo 257^2.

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

constexpr Signed guard=power(10);
constexpr Word high_order=power(7), projection=power(3);
constexpr unsigned upper_bits=57;
constexpr Word upper_mask=(Word{1}<<upper_bits)-1;
constexpr Word slope_order=power(2);
#ifndef ERDOS404_DEPTH15_AFFINE
#define ERDOS404_DEPTH15_AFFINE 0
#endif
constexpr bool affine=ERDOS404_DEPTH15_AFFINE;
constexpr unsigned slope_bits=affine?17:0, payload_bits=upper_bits+slope_bits;
constexpr Word slope_mask=(Word{1}<<slope_bits)-1;

struct Loose {
    Word top, rest, upper;
    static Loose encode(Wide key, Word upper_, Word slope_) {
        return {(Word(key>>64)<<slope_bits)|(slope_&slope_mask),Word(key),upper_};
    }
    Wide key() const { return (Wide(top>>slope_bits)<<64)|rest; }
    Word high() const { return upper; }
    Word slope() const { return top&slope_mask; }
    bool operator<(const Loose& rhs) const {
        if ((top>>slope_bits)!=(rhs.top>>slope_bits))
            return (top>>slope_bits)<(rhs.top>>slope_bits);
        return rest<rhs.rest;
    }
};
static_assert(sizeof(Loose)==24);

struct Packed {
    Wide value;
    static Packed encode(Wide key, Word upper, Word slope) {
        return {(key<<payload_bits)|(Wide(upper)<<slope_bits)|(slope&slope_mask)};
    }
    Wide key() const { return value >> payload_bits; }
    Word high() const { return Word(value>>slope_bits)&upper_mask; }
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

struct Weight { Signed lower; Word upper, slope; };
std::array<Weight,p> weights() {
    std::array<Weight,p> result{};
    result[0]={1,0,0};
    for (unsigned j=1;j<p;++j) {
        const Word factor=3*p-j;
        const auto [low,high,slope]=result[j-1];
        const Wide product=Wide(low)*factor;
        const Signed remainder=product%guard;
        const Word quotient=(Wide(high)*factor+product/guard)%high_order;
        const Word derivative=(Word(low%power(2))+Word(power(2))*(factor+1)-factor*slope)%power(2);
        result[j]={remainder?guard-remainder:0,(high_order-quotient-(remainder!=0))%high_order,derivative};
    }
    if constexpr (!affine) {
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
    Word upper=0,mask=0,slope=0;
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
        Word quotient=upper;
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
                const Word q=(a.high()+b.high()+high_order+wrap)%high_order;
                out.list.push_back(T::encode(Wide(x+right.residue(b)+radius),q,(a.slope()+b.slope())%slope_order));
            }
        }
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

template<bool Affine>
auto stream_point(Word label, Word upper, Word slope) {
    if constexpr (Affine) {
        return std::array<std::uint32_t,3>{std::uint32_t(label),std::uint32_t(upper),
            std::uint32_t((slope<<1)|(upper>>32))};
    } else {
        return (label<<33)|upper;
    }
}

void catalogue(const Group<Packed>& left,const Group<Packed>& right) {
    const auto& a=left.list;
    const auto& b=right.list;
    Word count=0;
    std::size_t i=0,j=b.size();
    std::vector<decltype(stream_point<affine>(0,0,0))> chunk;
    chunk.reserve(1U<<20);
    const auto write=[&] {
        std::cout.write(reinterpret_cast<const char*>(chunk.data()),chunk.size()*sizeof(chunk[0]));
        if (!std::cout) throw std::runtime_error("early stream write failed");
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
            Word q=a[s].high()+b[t].high();
            if (q>=high_order) q-=high_order;
            const Word label=q%projection;
            // A nonzero label and its complement carry one projected unit.
            const Word upper=(q/projection+(label!=0))%power(4);
            const Word slope=(a[s].slope()+b[t].slope())%slope_order;
            chunk.push_back(stream_point<affine>(label,upper,slope));
            if (chunk.size()==chunk.capacity()) write();
            ++count;
        }
    }
    if (!chunk.empty()) write();
    std::cerr << "Early exact root masks " << count << '\n';
}
}

int main(int argc,char**) {
    static_assert(std::endian::native==std::endian::little);
    try {
        std::ios::sync_with_stdio(false);
        if (argc!=1) throw std::invalid_argument("expected no arguments");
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
            first[j]=merge<Loose>(leaves[j*2],leaves[j*2+1],r1,true,Word{1}<<26);
#pragma omp critical
            std::cerr << "First " << j << ' ' << first[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(4)
        for (unsigned j=0;j<4;++j) {
            second[j]=merge<Packed>(first[j*2],first[j*2+1],r2,false,Word{1}<<27);
            first[j*2].list.clear();
            first[j*2].list.shrink_to_fit();
            first[j*2+1].list.clear();
            first[j*2+1].list.shrink_to_fit();
#pragma omp critical
            std::cerr << "Second " << j << ' ' << second[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(2)
        for (unsigned j=0;j<2;++j) {
            third[j]=merge<Packed>(second[j*2],second[j*2+1],r3,false,Word{1}<<28);
            second[j*2].list.clear();
            second[j*2].list.shrink_to_fit();
            second[j*2+1].list.clear();
            second[j*2+1].list.shrink_to_fit();
#pragma omp critical
            std::cerr << "Third " << j << ' ' << third[j].list.size() << '\n';
        }
        catalogue(third[0],third[1]);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
