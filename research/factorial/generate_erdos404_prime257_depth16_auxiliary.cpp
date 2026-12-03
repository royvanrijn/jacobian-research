// Generate the disjoint first-layer p^13-guard auxiliary catalogue.
// The stored masks are checked independently by the literal product replay.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
using Signed=__int128;
constexpr Word p=257;
constexpr unsigned width=6*p;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};

constexpr Wide power(unsigned exponent) {
    Wide value=1;
    for (unsigned j=0;j<exponent;++j) value*=p;
    return value;
}

constexpr Signed guard=power(13);
constexpr Wide high_order=power(8);

struct Entry {
    Wide key;
    Word upper_low,path;
    Wide high() const { return (Wide(key&1)<<64)|upper_low; }
    Signed residue(Signed radius) const { return Signed(key>>1)-radius; }
    bool operator<(const Entry& rhs) const { return key<rhs.key; }
};

Entry encode(Signed residue, Signed radius, Wide high, Word path) {
    return {(Wide(residue+radius)<<1)|(high>>64),Word(high),path};
}
static_assert(sizeof(Entry)==32);

struct Weight { Signed low;Wide high; };

std::array<Weight,p> weights() {
    std::array<Weight,p> answer{};
    answer[0]={1,0};
    for (unsigned j=1;j<p;++j) {
        const auto [low,high]=answer[j-1];
        const Wide factor=width-j;
        const Wide product=Wide(low)*factor;
        const Signed rem=product%guard;
        const Wide quotient=(factor*high+product/guard+(rem!=0))%high_order;
        const Wide boundary_term=power(3)*(low%power(5));
        answer[j]={rem?guard-rem:0,(high_order-quotient+boundary_term)%high_order};
    }
    return answer;
}
struct Group {
    Signed radius=0;
    std::vector<Entry> list;
    unsigned first=0,count=0;
};

Group leaf(const std::vector<unsigned>& sites,const std::array<Weight,p>& values,unsigned first,unsigned count) {
    Group out;
    out.radius=guard/2;
    out.first=first;
    out.count=count;
    out.list.reserve(Word{1}<<count);
    Signed value=0;
    Wide upper=0;
    Word mask=0;
    for (Word k=0;k<(Word{1}<<count);++k) {
        if (k) {
            const unsigned bit=std::countr_zero(k);
            const Word flag=Word{1}<<bit;
            const auto part=values[sites[first+bit]];
            if (mask&flag) {
                value+=guard-part.low;
                upper+=high_order-part.high-1;
            } else {
                value+=part.low;
                upper+=part.high;
            }
            if (value>=guard) {
                value-=guard;
                ++upper;
            }
            if (upper>=high_order) upper-=high_order;
            mask^=flag;
        }
        Signed centered=value;
        Wide quotient=upper;
        if (centered>out.radius) {
            centered-=guard;
            if (++quotient==high_order) quotient=0;
        }
        out.list.push_back(encode(centered,out.radius,quotient,mask));
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

Group merge(const Group& left,const Group& right,Signed radius,bool circular,std::size_t reserve) {
    Group out;
    out.radius=radius;
    out.list.reserve(reserve);
    for (int wrap=circular?-1:0;wrap<=(circular?1:0);++wrap) {
        std::size_t j=right.list.size(),end=j;
        for (std::size_t i=0;i<left.list.size();++i) {
            const Entry& a=left.list[i];
            const Signed x=a.residue(left.radius)-wrap*guard;
            while (j && x+right.list[j-1].residue(right.radius)>=-radius) --j;
            while (end && x+right.list[end-1].residue(right.radius)>radius) --end;
            for (std::size_t k=j;k<end;++k) {
                const Entry& b=right.list[k];
                Wide q=(a.high()+b.high()+high_order+wrap)%high_order;
                out.list.push_back(encode(x+b.residue(right.radius),radius,q,(Word(i)<<32)|k));
            }
        }
    }
    if (out.list.size()>=Word{1}<<32) throw std::runtime_error("parent index overflow");
    std::sort(out.list.begin(),out.list.end());
    return out;
}

std::filesystem::path group_path(const std::filesystem::path& directory,unsigned stage,unsigned node) {
    return directory/("parents_"+std::to_string(stage)+"_"+std::to_string(node)+".bin");
}

void spill(Group& group,const std::filesystem::path& directory,unsigned stage,unsigned node) {
    // Keep only child pointers. Numerical values have already entered the parent.
    std::ofstream out(group_path(directory,stage,node),std::ios::binary);
    if (!out) throw std::runtime_error("could not write trace pointers");
    std::vector<Word> batch;
    batch.reserve(1U<<18);
    for (const Entry& item:group.list) {
        batch.push_back(item.path);
        if (batch.size()==batch.capacity()) {
            out.write(reinterpret_cast<const char*>(batch.data()),batch.size()*sizeof(Word));
            batch.clear();
        }
    }
    out.write(reinterpret_cast<const char*>(batch.data()),batch.size()*sizeof(Word));
    if (!out) throw std::runtime_error("trace pointer write failed");
    group.list.clear();
    group.list.shrink_to_fit();
}

using Mask=std::array<Word,5>;

class Trace {
public:
    Trace(const std::array<Group,16>& leaves,const std::vector<unsigned>& sites_,const std::filesystem::path& directory)
        : original(leaves), sites(sites_) {
        for (unsigned j=0;j<8;++j) first[j].open(group_path(directory,1,j),std::ios::binary);
        for (unsigned j=0;j<4;++j) second[j].open(group_path(directory,2,j),std::ios::binary);
    }

    void recover(unsigned child,const Entry& entry,Mask& mask) {
        from_second(2*child,entry.path>>32,mask);
        from_second(2*child+1,std::uint32_t(entry.path),mask);
    }

private:
    const std::array<Group,16>& original;
    const std::vector<unsigned>& sites;
    std::array<std::ifstream,8> first;
    std::array<std::ifstream,4> second;

    Word path(std::ifstream& input,Word index) {
        Word answer;
        input.seekg(index*sizeof(Word));
        input.read(reinterpret_cast<char*>(&answer),sizeof(answer));
        if (!input) throw std::runtime_error("trace pointer read failed");
        return answer;
    }

    void from_second(unsigned node,Word index,Mask& mask) {
        const Word code=path(second.at(node),index);
        from_first(2*node,code>>32,mask);
        from_first(2*node+1,std::uint32_t(code),mask);
    }

    void from_first(unsigned node,Word index,Mask& mask) {
        const Word code=path(first.at(node),index);
        from_leaf(2*node,code>>32,mask);
        from_leaf(2*node+1,std::uint32_t(code),mask);
    }

    void from_leaf(unsigned node,Word index,Mask& mask) {
        const auto& group=original.at(node);
        const Word bits=group.list.at(index).path;
        for (unsigned j=0;j<group.count;++j) if ((bits>>j)&1) {
            const unsigned site=sites.at(group.first+j);
            const Word flag=Word{1}<<(site%64);
            if (mask[site/64]&flag) throw std::logic_error("overlapping leaves");
            mask[site/64]|=flag;
        }
    }
};

Word catalogue(const Group& left,const Group& right,Trace& trace) {
    const auto& a=left.list;
    const auto& b=right.list;
    std::size_t i=0,j=b.size();
    Word count=0;
    while (i<a.size()&&j) {
        const Signed x=a[i].residue(left.radius);
        const Signed sum=x+b[j-1].residue(right.radius);
        if (sum<0) {++i;continue;}
        if (sum>0) {--j;continue;}
        const std::size_t i0=i,j1=j;
        while (i<a.size()&&a[i].residue(left.radius)==x) ++i;
        while (j&&b[j-1].residue(right.radius)==-x) --j;
        for (std::size_t s=i0;s<i;++s) for (std::size_t t=j;t<j1;++t) {
            const Wide high=(a[s].high()+b[t].high())%high_order;
            Mask mask{};
            trace.recover(0,a[s],mask);
            trace.recover(1,b[t],mask);
            std::cout << Word(high>>64) << ' ' << Word(high) << ' ' << std::hex << mask.back();
            for (auto k=mask.rbegin()+1;k!=mask.rend();++k) std::cout << std::setfill('0') << std::setw(16) << *k;
            std::cout << std::dec << '\n';
            ++count;
        }
    }
    return count;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        if (argc!=2) throw std::invalid_argument("expected scratch trace directory");
        const std::filesystem::path directory=argv[1];
        std::vector<unsigned> sites;
        for (unsigned j=0;j<p;++j)
            if (std::find(anchors.begin(),anchors.end(),j)==anchors.end()) sites.push_back(j);
        if (sites.size()!=248) throw std::runtime_error("wrong auxiliary site count");
        const auto values=weights();
        std::array<Group,16> leaves;
        std::array<Group,8> first;
        std::array<Group,4> second;
        std::array<Group,2> third;
        constexpr Signed r1=guard>>6,r2=guard>>31,r3=3*(guard>>56)/4;
        for (unsigned j=0;j<16;++j)
            leaves[j]=leaf(sites,values,31*(j/2)+15*(j%2),15+(j%2));
#pragma omp parallel for num_threads(8)
        for (unsigned j=0;j<8;++j) {
            first[j]=merge(leaves[j*2],leaves[j*2+1],r1,true,68'000'000);
#pragma omp critical
            std::cerr << "First " << j << ' ' << first[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(4)
        for (unsigned j=0;j<4;++j) {
            second[j]=merge(first[j*2],first[j*2+1],r2,false,135'000'000);
            spill(first[j*2],directory,1,j*2);
            spill(first[j*2+1],directory,1,j*2+1);
#pragma omp critical
            std::cerr << "Second " << j << ' ' << second[j].list.size() << '\n';
        }
#pragma omp parallel for num_threads(2)
        for (unsigned j=0;j<2;++j) {
            third[j]=merge(second[j*2],second[j*2+1],r3,false,406'000'000);
            spill(second[j*2],directory,2,j*2);
            spill(second[j*2+1],directory,2,j*2+1);
#pragma omp critical
            std::cerr << "Third " << j << ' ' << third[j].list.size() << '\n';
        }
        Trace trace(leaves,sites,directory);
        std::cerr << "Auxiliary traced masks " << catalogue(third[0],third[1],trace) << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
