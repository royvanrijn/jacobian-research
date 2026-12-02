#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

// Read the first-layer masks for the 771-term depth-eleven certificate.
// Recompute the weights at 0 and 257^11 and replay every affine parameter.

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
constexpr unsigned p=257, high_order=p*p, width=3*p, chunks=(p+7)/8;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value=1;
    for (unsigned j=0; j<exponent; ++j) value*=p;
    return value;
}
constexpr Wide cutoff=power(11), modulus=power(13);

struct Weight {
    Wide value;
    unsigned slope;
    bool reserved;
};

Wide multiply(Wide left,Wide right) {
    Wide product=0;
    while (right) {
        if (right&1) product=(product+left)%modulus;
        left=(left+left)%modulus;
        right>>=1;
    }
    return product;
}

std::array<Weight,p> weights() {
    std::array<Weight,p> out;
    for (unsigned j=0; j<p; ++j) {
        Wide zero=1,sample=1;
        for (unsigned i=1;i<=j;++i) {
            zero=((modulus-zero)*(width-i))%modulus;
            sample=multiply(sample,cutoff-width+i);
        }
        const Wide delta=(sample+modulus-zero)%modulus;
        if (delta%cutoff) throw std::runtime_error("Incorrect affine extraction");
        out[j]={zero,unsigned(delta/cutoff),
                std::find(anchors.begin(),anchors.end(),j)!=anchors.end()};
    }
    return out;
}

using Table=std::array<std::array<Weight,256>,chunks>;
Table table(const std::array<Weight,p>& values) {
    Table out{};
    for (unsigned k=0; k<chunks; ++k) {
        for (unsigned mask=1; mask<256; ++mask) {
            const unsigned b=std::countr_zero(mask);
            const unsigned j=8*k+b;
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

struct Point {
    unsigned a,b;
    bool operator<(const Point& other) const { return std::tie(a,b)<std::tie(other.a,other.b); }
    bool operator==(const Point& other) const=default;
};

std::vector<Point> read_points() {
    const auto values=weights();
    const auto decode=table(values);
    std::array<bool,p> lows{};
    lows[0]=true;
    for (unsigned j : anchors) {
        const auto old=lows;
        for (unsigned x=0; x<p; ++x)
            if (old[x]) lows[(x+values[j].value)%p]=true;
    }
    if (std::count(lows.begin(),lows.end(),true)!=p)
        throw std::runtime_error("Ordinary anchors leave a residue missing");
    unsigned first_block=1;
    for (unsigned j=2*p;j<width;++j) first_block=first_block*j%high_order;
    if (first_block%p!=0 || first_block==0)
        throw std::runtime_error("Wrong suffix multiplier valuation");

    std::vector<Point> out;
    std::string line;
    while (std::cin>>line) {
        if (line.size()!=2*chunks-1) throw std::runtime_error("Wrong mask width");
        Wide a=0;
        unsigned b=0;
        for (unsigned k=0; k<chunks; ++k) {
            const unsigned i=line.size()-1-2*k;
            const unsigned digit=read_digit(line[i])+(i?16*read_digit(line[i-1]):0);
            const auto weight=decode[k][digit];
            if (weight.reserved) throw std::runtime_error("Mask uses a reserved site");
            a+=weight.value;
            b+=weight.slope;
        }
        a%=modulus;
        if (a%cutoff) throw std::runtime_error("Mask changes the lower digits");
        out.push_back({unsigned(a/cutoff),b%high_order});
    }
    std::sort(out.begin(),out.end());
    const auto total=out.size();
    out.erase(std::unique(out.begin(),out.end()),out.end());
    std::cerr << "Read " << total << " masks with " << out.size() << " distinct affine points\n";
    return out;
}

// Two copies of the 257-bit row allow a rotation to be read as a word slice.
using Row=std::array<Word,9>;
using Support=std::array<Word,5>;
constexpr Word all=~Word{0};
bool complete(const Support& s) {
    return (s[0]&s[1]&s[2]&s[3])==all && (s[4]&1);
}
void rotate_into(Support& support,const Row& row,unsigned shift) {
    const unsigned start=shift?p-shift:0;
    const unsigned word=start/64, offset=start%64;
    if (!offset) {
        for (unsigned i=0;i<5;++i) support[i]|=row[word+i];
    } else {
        for (unsigned i=0;i<5;++i)
            support[i]|=(row[word+i]>>offset)|(row[word+i+1]<<(64-offset));
    }
}

Word check_low_parameter(const std::vector<Point>& points,unsigned u0) {
    // For parameter u0+pu1, the low digit is fixed by a+u0*b. In its
    // row, u1 rotates the high digits by u1*(b mod p).
    std::vector<Row> rows(high_order);
    for (const auto& [a,b]:points) {
        const unsigned s=(a+u0*b)%high_order;
        auto& row=rows[p*(s%p)+b%p];
        const unsigned shift=s/p;
        row[shift/64]|=Word{1}<<(shift%64);
        row[(shift+p)/64]|=Word{1}<<((shift+p)%64);
    }
    Word holes=0;
    for (unsigned x0=0;x0<p;++x0) {
        const Row* row=rows.data()+p*x0;
        for (unsigned u1=0;u1<p;++u1) {
            Support support{};
            for (unsigned b0=0,shift=0;b0<p;b0++) {
                rotate_into(support,row[b0],shift);
                if (complete(support)) break;
                shift+=u1;
                if (shift>=p) shift-=p;
            }
            if (!complete(support)) {
                const unsigned size=std::popcount(support[0])+std::popcount(support[1])+
                    std::popcount(support[2])+std::popcount(support[3])+(support[4]&1);
                holes+=p-size;
#pragma omp critical
                {
                    if (holes<=10) {
                        for (unsigned x1=0;x1<p;++x1)
                            if (!((support[x1/64]>>(x1%64))&1))
                                std::cerr << "Hole u=" << u0+p*u1 << " target " << x0+p*x1 << '\n';
                    }
                }
            }
        }
    }
    return holes;
}
}

int main() {
    std::ios::sync_with_stdio(false);
    const auto points=read_points();
    Word holes=0;
#pragma omp parallel for reduction(+:holes) schedule(dynamic,1) num_threads(8)
    for (unsigned u0=0;u0<p;++u0) holes+=check_low_parameter(points,u0);
    std::cout << Word(high_order)*high_order-holes << '/' << Word(high_order)*high_order
              << " parameter-target pairs covered\n";
    return holes!=0;
}
