#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

// Pack the decreasing lower residue and its child indices into one word.

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
using Signed=__int128;
constexpr unsigned p=257;
constexpr unsigned width=5*p;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Signed guard= [] {
    Signed value=1;
    for (unsigned j=0;j<12;++j) value*=p;
    return value;
}();

struct Group {
    std::vector<Wide> list;
    Signed radius=0;
    const Group *left=nullptr, *right=nullptr;
    unsigned first=0, count=0, path_bits=0, right_bits=0;
};

Signed residue(const Group& group,Wide item) {
    return Signed(item>>group.path_bits)-group.radius;
}

Wide entry(const Group& group,Signed value,Word path) {
    return (Wide(value+group.radius)<<group.path_bits)|path;
}

std::array<Wide,p> weights() {
    std::array<Wide,p> out{};
    out[0]=1;
    for (unsigned j=1;j<p;++j) out[j]=(guard-out[j-1])*(width-j)%guard;
    return out;
}

Group leaf(const std::vector<unsigned>& sites,const std::array<Wide,p>& weights,
           unsigned first,unsigned count) {
    Group out;
    out.radius=guard/2;
    out.first=first;
    out.count=count;
    out.path_bits=count;
    out.list.reserve(Word{1}<<count);
    Wide value=0;
    Word mask=0;
    for (Word k=0;k<(Word{1}<<count);++k) {
        if (k) {
            const auto bit=std::countr_zero(k);
            const auto flag=Word{1}<<bit;
            const auto part=weights[sites[first+bit]];
            value+=mask&flag?guard-part:part;
            if (value>=guard) value-=guard;
            mask^=flag;
        }
        const Signed signed_value=value;
        out.list.push_back(entry(out,signed_value>out.radius?signed_value-guard:signed_value,mask));
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

Group merge(const Group& left,const Group& right,Signed radius,bool circular,std::size_t capacity) {
    Group out;
    out.radius=radius;
    out.left=&left;
    out.right=&right;
    out.right_bits=std::bit_width(right.list.size()-1);
    out.path_bits=std::bit_width(left.list.size()-1)+out.right_bits;
    if (((Wide(radius*2)<<out.path_bits)>>out.path_bits)!=Wide(radius*2))
        throw std::runtime_error("Packed entry overflow");
    out.list.reserve(capacity);
    for (int wrap=circular?-1:0;wrap<=(circular?1:0);++wrap) {
        std::size_t j=right.list.size(),end=j;
        for (std::size_t i=0;i<left.list.size();++i) {
            const Signed x=residue(left,left.list[i])-wrap*guard;
            while (j && residue(right,right.list[j-1])+x>=-radius) --j;
            while (end && residue(right,right.list[end-1])+x>radius) --end;
            for (std::size_t k=j;k<end;++k) {
                if (out.list.size()==capacity) throw std::runtime_error("List capacity exceeded");
                out.list.push_back(entry(out,x+residue(right,right.list[k]),(Word(i)<<out.right_bits)|k));
            }
        }
    }
    std::sort(out.list.begin(),out.list.end());
    return out;
}

using Mask=std::array<Word,5>;
void recover(const Group& group,Word at,const std::vector<unsigned>& sites,Mask& mask) {
    const Word path=group.list[at]&((Word{1}<<group.path_bits)-1);
    if (group.left) {
        recover(*group.left,path>>group.right_bits,sites,mask);
        recover(*group.right,path&((Word{1}<<group.right_bits)-1),sites,mask);
        return;
    }
    for (unsigned i=0;i<group.count;++i) {
        if ((path>>i)&1) {
            const unsigned j=sites[group.first+i];
            mask[j/64]|=Word{1}<<(j%64);
        }
    }
}

Word catalogue(const Group& left,const Group& right,const std::vector<unsigned>& sites) {
    Word count=0;
    std::size_t i=0,j=right.list.size();
    while (i<left.list.size() && j) {
        const Signed key=residue(left,left.list[i]);
        const Signed sum=key+residue(right,right.list[j-1]);
        if (sum<0) {++i;continue;}
        if (sum>0) {--j;continue;}
        const auto start=i,end=j;
        while (j && residue(right,right.list[j-1])==-key) --j;
        while (i<left.list.size() && residue(left,left.list[i])==key) ++i;
        for (std::size_t a=start;a<i;++a) {
            for (std::size_t b=j;b<end;++b) {
                Mask mask{};
                recover(left,a,sites,mask);
                recover(right,b,sites,mask);
                std::cout << std::hex << mask.back();
                for (auto k=mask.rbegin()+1;k!=mask.rend();++k) std::cout << std::setfill('0') << std::setw(16) << *k;
                std::cout << '\n';
                ++count;
            }
        }
    }
    return count;
}
}

int main() {
    std::ios::sync_with_stdio(false);
    std::vector<unsigned> sites;
    for (unsigned j=0;j<p;++j)
        if (std::find(anchors.begin(),anchors.end(),j)==anchors.end()) sites.push_back(j);
    const auto values=weights();
    std::array<Group,16> leaves;
    std::array<Group,8> first;
    std::array<Group,4> second;
    std::array<Group,2> third;
    const Signed r1=guard>>6,r2=guard>>31,r3=(guard>>57)*3/2;
    for (unsigned j=0;j<leaves.size();++j)
        leaves[j]=leaf(sites,values,31*(j/2)+15*(j%2),15+(j%2));
#pragma omp parallel for num_threads(4)
    for (unsigned j=0;j<first.size();++j) {
        first[j]=merge(leaves[2*j],leaves[2*j+1],r1,true,Word{1}<<27);
#pragma omp critical
        std::cerr << "First " << j << ' ' << first[j].list.size() << '\n';
    }
#pragma omp parallel for num_threads(2)
    for (unsigned j=0;j<second.size();++j) {
        second[j]=merge(first[2*j],first[2*j+1],r2,false,Word{1}<<28);
#pragma omp critical
        std::cerr << "Second " << j << ' ' << second[j].list.size() << '\n';
    }
#pragma omp parallel for num_threads(2)
    for (unsigned j=0;j<third.size();++j) {
        third[j]=merge(second[2*j],second[2*j+1],r3,false,Word{1}<<29);
#pragma omp critical
        std::cerr << "Third " << j << ' ' << third[j].list.size() << '\n';
    }
    const Word count=catalogue(third[0],third[1],sites);
    std::cerr << "Root witnesses " << count << '\n';
}
