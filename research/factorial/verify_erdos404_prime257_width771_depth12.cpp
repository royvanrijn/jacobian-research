#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

// Replay W771 depth-twelve using the depth-eleven early masks and the W514
// depth-ten middle masks. All sums use exact modular integer arithmetic.

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
constexpr unsigned p=257, high_order=p*p, width=3*p, chunks=(p+7)/8;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value=1;
    for (unsigned j=0;j<exponent;++j) value*=p;
    return value;
}
constexpr Wide coarse=power(10), cutoff=power(11), full=power(14);
constexpr unsigned M=p*p*p;
constexpr unsigned blocks=(M+63)/64;

struct Weight {
    Wide value;
    unsigned slope;
    bool reserved;
};

Wide multiply_at(Wide left,Wide right) {
    Wide product=0;
    while (right) {
        if (right&1) product=(product+left)%full;
        left=(left+left)%full;
        right>>=1;
    }
    return product;
}

std::array<Weight,p> weights_at(unsigned first) {
    std::array<Weight,p> out;
    Wide zero=1,sample=1;
    for (unsigned j=1;j<=first;++j) {
        zero=((full-zero)*(width-j))%full;
        sample=multiply_at(sample,power(12)-width+j);
    }
    for (unsigned j=0;j<p;++j) {
        if (j) {
            zero=((full-zero)*(width-first-j))%full;
            sample=multiply_at(sample,power(12)-width+first+j);
        }
        const Wide delta=(sample+full-zero)%full;
        if (delta%power(12)) throw std::runtime_error("Non-affine evaluation");
        out[j]={zero,unsigned(delta/power(12)),
                std::find(anchors.begin(),anchors.end(),j)!=anchors.end()};
    }
    return out;
}

using Table=std::array<std::array<Weight,256>,chunks>;
Table table(const std::array<Weight,p>& values) {
    Table out{};
    for (unsigned k=0;k<chunks;++k) {
        for (unsigned mask=1;mask<256;++mask) {
            const unsigned j=8*k+std::countr_zero(mask);
            const auto part=j<p?values[j]:Weight{0,0,true};
            const auto rest=out[k][mask&(mask-1)];
            out[k][mask]={part.value+rest.value,part.slope+rest.slope,part.reserved||rest.reserved};
        }
    }
    return out;
}

unsigned read_digit(char c) {
    if ('0'<=c && c<='9') return c-'0';
    if ('a'<=c && c<='f') return 10+c-'a';
    throw std::runtime_error("Malformed mask");
}

void verify_anchors() {
    std::array<bool,high_order> support{};
    support[0]=true;
    for (unsigned first : {0U,p}) {
        const auto weights=weights_at(first);
        for (unsigned j : anchors) {
            const auto old=support;
            const unsigned shift=weights[j].value%high_order;
            for (unsigned x=0;x<high_order;++x)
                if (old[x]) support[(x+shift)%high_order]=true;
        }
    }
    if (std::count(support.begin(),support.end(),true)!=high_order)
        throw std::runtime_error("The two ordinary anchor sets leave a residue missing");
    const auto multiplier=weights_at(2*p)[0].value;
    if (multiplier%high_order!=0 || multiplier%M==0)
        throw std::runtime_error("Incorrect suffix multiplier valuation");
}

struct CalibratedPoint {
    Word a;
    unsigned b;
    bool operator<(const CalibratedPoint& other) const { return std::tie(a,b)<std::tie(other.a,other.b); }
    bool operator==(const CalibratedPoint& other) const=default;
};

std::vector<CalibratedPoint> read(std::istream& source,unsigned first) {
    const auto decode=table(weights_at(first));
    std::vector<CalibratedPoint> out;
    std::string line;
    while (source>>line) {
        if (line.size()!=2*chunks-1) throw std::runtime_error("Wrong mask width");
        Wide a=0;
        unsigned b=0;
        for (unsigned k=0;k<chunks;++k) {
            const unsigned i=line.size()-1-2*k;
            const unsigned digit=read_digit(line[i])+(i?16*read_digit(line[i-1]):0);
            const auto part=decode[k][digit];
            if (part.reserved) throw std::runtime_error("Uses an anchor");
            a+=part.value;
            b+=part.slope;
        }
        a%=full;
        b%=high_order;
        if (first ? (a%coarse!=0 || b!=0) : a%cutoff!=0)
            throw std::runtime_error("Wrong common class");
        out.push_back({Word(a/(first?coarse:cutoff)),b});
    }
    std::sort(out.begin(),out.end());
    out.erase(std::unique(out.begin(),out.end()),out.end());
    return out;
}

void rotate_into(std::vector<Word>& support,const std::vector<Word>& row,unsigned shift) {
    const unsigned start=shift?M-shift:0;
    const unsigned word=start/64, offset=start%64;
    if (!offset) {
        for (unsigned i=0;i<blocks;++i) support[i]|=row[word+i];
    } else {
        for (unsigned i=0;i<blocks;++i)
            support[i]|=(row[word+i]>>offset)|(row[word+i+1]<<(64-offset));
    }
}

Word holes_for(const std::vector<Word>& row,const std::vector<unsigned>& menu) {
    std::vector<Word> support(blocks);
    // Test a union of initial shifts by bitset, then probe only remaining holes.
    constexpr unsigned front=48;
    const unsigned union_size=std::min<unsigned>(front,menu.size());
    for (unsigned i=0;i<union_size;++i) rotate_into(support,row,menu[i]);
    support.back()|=~((Word{1}<<(M%64))-1);
    Word holes=0;
    for (unsigned i=0;i<blocks;++i) {
        Word missing=~support[i];
        while (missing) {
            const unsigned target=64*i+std::countr_zero(missing);
            missing&=missing-1;
            bool hit=false;
            for (unsigned j=union_size;j<menu.size();++j) {
                const unsigned shift=menu[j];
                const unsigned x=target>=shift?target-shift:target+M-shift;
                if ((row[x/64]>>(x%64))&1) {hit=true;break;}
            }
            if (!hit) ++holes;
        }
    }
    return holes;
}
}

int main(int argc,char** argv) {
    if (argc<4) throw std::runtime_error("Expected early masks, middle masks and a parameter range");
    std::ifstream early_file(argv[1]),middle_file(argv[2]);
    if (!early_file || !middle_file) throw std::runtime_error("Mask file unavailable");
    verify_anchors();
    const auto early=read(early_file,0);
    const auto middle=read(middle_file,p);
    std::array<std::vector<unsigned>,p> menus;
    for (const auto& [a,b]:middle) menus[a%p].push_back(a/p);
    std::cerr << "Distinct early/middle points " << early.size() << "/" << middle.size() << '\n';
    if (argc==4 && std::string(argv[3])=="--dump") {
        const auto write=[](std::uint32_t n) {
            for (unsigned i=0;i<32;i+=8) std::cout.put(char((n>>i)&255));
        };
        write(early.size());
        for (const auto& [a,b]:early) {write(a);write(b);}
        for (const auto& menu:menus) {
            write(menu.size());
            for (auto shift:menu) write(shift);
        }
        return 0;
    }
    if (argc!=5) throw std::runtime_error("Expected an inclusive start and an exclusive end");
    const auto first=std::stoul(argv[3]);
    const auto stop=std::stoul(argv[4]);
    if (first>=stop || stop>high_order) throw std::runtime_error("Parameter range outside p^2");
    Word total_holes=0;
    for (unsigned u=first;u<stop;++u) {
        std::vector<Word> row(2*blocks+1);
        for (const auto& [a,b]:early) {
            const unsigned value=(a+Word(p)*u*b)%M;
            row[value/64]|=Word{1}<<(value%64);
            row[(value+M)/64]|=Word{1}<<((value+M)%64);
        }
        Word holes=0;
#pragma omp parallel for reduction(+:holes) schedule(dynamic,1) num_threads(8)
        for (unsigned j=0;j<p;++j) holes+=holes_for(row,menus[j]);
        total_holes+=holes;
        if (holes) std::cout << "Parameter " << u << " leaves " << holes << " holes\n";
    }
    const Word total=Word(stop-first)*p*M;
    std::cout << total-total_holes << '/' << total << " parameter-target pairs covered\n";
    return total_holes!=0;
}
