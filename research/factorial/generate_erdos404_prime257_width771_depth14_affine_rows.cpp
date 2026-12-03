#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

// Track centered lower residues, upper quotients, and slopes separately.
// The default writes affine rows at depth 14. With
// ERDOS404_PROJECTED_EXTRA_DIGIT=1 it writes a depth-15 bitmap for a parameter.

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Signed = __int128;
constexpr Word prime = 257;
#ifndef ERDOS404_PROJECTED_EXTRA_DIGIT
#define ERDOS404_PROJECTED_EXTRA_DIGIT 0
#endif
constexpr unsigned extra=ERDOS404_PROJECTED_EXTRA_DIGIT;
static_assert(extra<=1);
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}
constexpr Signed guard = power(10);
constexpr Word high_order = power(6+extra);
constexpr Word projection = power(3);
constexpr Word high_square = power(2);
constexpr Word top_order=power(3+extra);
constexpr unsigned data_bits = 17;
constexpr Word digit_mask = (Word{1} << data_bits)-1;

struct Entry {
    Word key_high, key_low, upper, path;
    bool operator<(const Entry& other) const {
        return key_high < other.key_high ||
               (key_high == other.key_high && (key_low < other.key_low ||
                (key_low == other.key_low && (upper < other.upper ||
                 (upper == other.upper && path < other.path)))));
    }
};

struct Group {
    std::vector<Entry> list;
    Signed radius = 0;
    const Group *left = nullptr, *right = nullptr;
    unsigned first = 0, count = 0;
};

Entry entry(Signed residue, Word upper, Word slope, Signed radius, Word path) {
    const Wide key = (Wide(residue+radius) << data_bits) | slope;
    return {Word(key>>64), Word(key), upper, path};
}

Signed residue(const Group& group, const Entry& item) {
    return Signed(((Wide(item.key_high) << 64) | item.key_low) >> data_bits) - group.radius;
}

struct Weight {
    Wide lower;
    Word upper, slope;
};

std::array<Weight,prime> weights() {
    std::array<Weight,prime> result{};
    result[0] = {1,0,0};
    for (unsigned j = 1; j < prime; ++j) {
        const auto factor = 3*prime-j;
        const auto [low,high,slope]=result[j-1];
        const Wide product=low*factor;
        const Wide remainder=product%guard;
        const Word quotient=(Wide(high)*factor+product/guard)%high_order;
        const Word derivative=(Word(low%high_square)+high_square*(factor+1)-factor*slope)%high_square;
        result[j]={remainder?guard-remainder:0,(high_order-quotient-(remainder!=0))%high_order,derivative};
    }
    return result;
}

Group leaf(const std::vector<unsigned>& sites, const std::array<Weight,prime>& input,
           unsigned first, unsigned count) {
    Group out;
    out.first = first;
    out.count = count;
    out.radius = guard/2;
    out.list.reserve(Word{1} << count);
    Wide value = 0;
    Word upper=0,slope=0,mask=0;
    for (Word k = 0; k < (Word{1} << count); ++k) {
        if (k) {
            const auto bit = std::countr_zero(k);
            const auto flag = Word{1} << bit;
            const auto [part,high,rate]=input[sites[first+bit]];
            if (mask&flag) {
                value+=guard-part;
                upper+=high_order-high-1;
                slope+=high_square-rate;
            } else {
                value+=part;
                upper+=high;
                slope+=rate;
            }
            if (value>=guard) {value-=guard;++upper;}
            upper%=high_order;
            slope%=high_square;
            mask ^= flag;
        }
        Signed a = value % guard;
        Word q = upper;
        if (a > out.radius) {
            a -= guard;
            if (++q == high_order) q = 0;
        }
        out.list.push_back(entry(a,q,slope,out.radius,mask));
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

Group merge(const Group& left, const Group& right, Signed radius, bool circular,
            std::size_t reserve, std::size_t cap) {
    Group out;
    out.radius = radius;
    out.left = &left;
    out.right = &right;
    out.list.reserve(reserve);
    for (int wrap = circular?-1:0; wrap <= (circular?1:0); ++wrap) {
        std::size_t j = right.list.size(), end = j;
        for (std::size_t i = 0; i < left.list.size(); ++i) {
            const auto& a = left.list[i];
            const Signed x = residue(left,a)-wrap*guard;
            while (j && residue(right,right.list[j-1])+x >= -radius) --j;
            while (end && residue(right,right.list[end-1])+x > radius) --end;
            for (std::size_t k = j; k < end; ++k) {
                if (out.list.size() == cap) throw std::runtime_error("Menu cap exceeded");
                const auto& b = right.list[k];
                const Word q = (a.upper+b.upper+high_order+wrap)%high_order;
                const Word slope=((a.key_low&digit_mask)+(b.key_low&digit_mask))%high_square;
                out.list.push_back(entry(x+residue(right,b),q,slope,radius,(Word(i)<<32)|k));
            }
        }
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

using Mask = std::array<Word,5>;
void recover(const Group& group, Word at, const std::vector<unsigned>& sites, Mask& mask) {
    const auto path = group.list[at].path;
    if (group.left) {
        recover(*group.left,path>>32,sites,mask);
        recover(*group.right,std::uint32_t(path),sites,mask);
        return;
    }
    for (unsigned i = 0; i < group.count; ++i) {
        if ((path>>i)&1) {
            const auto j = sites[group.first+i];
            mask[j/64] |= Word{1} << (j%64);
        }
    }
}

void print_mask(std::ostream& out,const Mask& mask) {
    out << std::hex << mask.back();
    for (auto k = mask.rbegin()+1; k != mask.rend(); ++k)
        out << std::setfill('0') << std::setw(16) << *k;
    out << std::dec << '\n';
}

struct Middle {
    std::vector<std::uint32_t> offsets;
    std::vector<Word> values;
};

Middle middle_matches(const char* path) {
    const Word unit=[] {
        Word value=high_order-2;
        for (unsigned j=1;j<prime;++j) value=Wide(value)*(high_order-3*prime+j)%high_order;
        return value;
    }();
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing middle input");
    std::vector<std::array<Word,2>> records;
    std::vector<std::uint32_t> offsets(projection+1);
    std::array<Word,2> pair;
    while (input.read(reinterpret_cast<char*>(pair.data()),sizeof(pair))) {
        if (pair[0]>=high_order || pair[1]>=prime) throw std::runtime_error("Middle point outside its group");
        const Word t=Wide(unit)*pair[0]%high_order;
        const Word lower=t%projection;
        const Word label=lower?projection-lower:0;
        const Word slope=prime*((unit%prime)*pair[1]%prime);
        records.push_back({label,(t/projection)*high_square+slope});
        ++offsets[label+1];
    }
    if (input.gcount() || records.empty()) throw std::runtime_error("Incomplete middle input");
    const auto distinct=std::count_if(offsets.begin(),offsets.end(),[](auto n){return n!=0;});
    std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
    auto next=offsets;
    std::vector<Word> values(records.size());
    for (const auto& [label,rank]:records) values[next[label]++]=rank;
    std::cerr << records.size() << " middle points enable " << distinct << " projected labels\n";
    return {std::move(offsets),std::move(values)};
}

Word catalogue(const Group& left,const Group& right,const std::vector<unsigned>& sites,
               const Middle& middle,const std::string& path,Word parameter) {
    Word found=0, selected=0, joined=0;
    std::vector<Word> bitmap;
    std::array<std::vector<Word>,prime> rows;
    if constexpr(extra) bitmap.resize((top_order+63)/64);
    else for (auto& row:rows) row.reserve(2'000'000);
    const Word multiplier=high_square*parameter;
    const auto& a = left.list;
    const auto& b = right.list;
    std::size_t i=0, j=b.size();
    while (i<a.size() && j) {
        const Signed sum = residue(left,a[i])+residue(right,b[j-1]);
        if (sum < 0) { ++i; continue; }
        if (sum > 0) { --j; continue; }
        const auto start = i;
        const auto end = j;
        const Signed key = residue(left,a[i]);
        while (j && residue(right,b[j-1]) == -key) --j;
        while (i<a.size() && residue(left,a[i]) == key) ++i;
        for (std::size_t s=start; s<i; ++s) {
            for (std::size_t t=j; t<end; ++t) {
                ++found;
                const Word q=(a[s].upper+b[t].upper)%high_order;
                const Word label=q%projection;
                const auto first=middle.offsets[label], stop=middle.offsets[label+1];
                if (first==stop) continue;
                const Word slope=((a[s].key_low&digit_mask)+(b[t].key_low&digit_mask))%high_square;
                const Word early_value=q/projection+(label!=0);
                for (auto k=first;k<stop;++k) {
                    const Word rank=middle.values[k];
                    if constexpr(extra) {
                        const Word value=(early_value+rank/high_square+multiplier*(slope+rank%high_square))%top_order;
                        bitmap[value/64]|=Word{1}<<(value%64);
                    } else {
                        const Word value=(early_value+rank/high_square)%projection;
                        const Word speed=(slope+rank%high_square)%high_square;
                        rows[value%prime].push_back((value/prime)*high_square+speed);
                    }
                    ++joined;
                }
                ++selected;
                if (selected<=5 || selected%1000003==0) {
                    Mask mask{};
                    recover(left,s,sites,mask);
                    recover(right,t,sites,mask);
                    std::cerr << "Early sample " << selected << ' ' << q << ' ' << slope << ' ';
                    print_mask(std::cerr,mask);
                }
            }
        }
    }
    std::cerr << "Total root matches " << found << ", selected early points " << selected
              << ", joined affine pairs " << joined << '\n';
    if constexpr(extra) {
        Word support=0;
        for (Word bits:bitmap) support+=std::popcount(bits);
        std::cerr << "Parameter " << parameter << ": " << support << '/' << top_order << " high residues\n";
        std::ofstream out(path,std::ios::binary);
        out.write(reinterpret_cast<const char*>(bitmap.data()),bitmap.size()*sizeof(Word));
        if (!out) throw std::runtime_error("Could not write the support bitmap");
    } else {
        for (unsigned j=0;j<rows.size();++j) {
            std::ofstream out(path+std::to_string(j)+".bin",std::ios::binary);
            out.write(reinterpret_cast<const char*>(rows[j].data()),rows[j].size()*sizeof(Word));
            if (!out) throw std::runtime_error("Could not write an affine row");
        }
    }
    return joined;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    std::ios::sync_with_stdio(false);
    if (argc!=3+extra) throw std::runtime_error(extra?"Expected binary middle points, bitmap path, and parameter":
                                                    "Expected binary middle points and output prefix");
    const Word parameter=extra?std::stoull(argv[3]):0;
    if (parameter>=high_square) throw std::runtime_error("Boundary parameter outside p^2");
    const auto wanted=middle_matches(argv[1]);
    std::vector<unsigned> sites;
    for (unsigned i=0; i<prime; ++i)
        if (std::find(anchors.begin(), anchors.end(), i) == anchors.end()) sites.push_back(i);
    const auto input=weights();
    std::array<Group,16> leaves;
    std::array<Group,8> first;
    std::array<Group,4> second;
    std::array<Group,2> third;
    const Signed r1=guard>>7, r2=r1>>24, r3=r2>>25;
    for (unsigned j=0; j<leaves.size(); ++j)
        leaves[j]=leaf(sites,input,31*(j/2)+15*(j%2),15+(j%2));
#pragma omp parallel for num_threads(4)
    for (unsigned j=0; j<first.size(); ++j) {
        first[j]=merge(leaves[j*2],leaves[j*2+1],r1,true,Word{1}<<26,Word{1}<<26);
#pragma omp critical
        std::cerr << "First " << j << ' ' << first[j].list.size() << '\n';
    }
#pragma omp parallel for num_threads(2)
    for (unsigned j=0; j<second.size(); ++j) {
        second[j]=merge(first[j*2],first[j*2+1],r2,false,Word{1}<<27,Word{1}<<27);
#pragma omp critical
        std::cerr << "Second " << j << ' ' << second[j].list.size() << '\n';
    }
#pragma omp parallel for num_threads(2)
    for (unsigned j=0; j<third.size(); ++j) {
        third[j]=merge(second[j*2],second[j*2+1],r3,false,Word{1}<<28,Word{1}<<28);
#pragma omp critical
        std::cerr << "Third " << j << ' ' << third[j].list.size() << '\n';
    }
    const auto joined=catalogue(third[0],third[1],sites,wanted,argv[2],parameter);
    std::cerr << (extra?"Checked ":"Wrote ") << joined << " affine pairs\n";
}
