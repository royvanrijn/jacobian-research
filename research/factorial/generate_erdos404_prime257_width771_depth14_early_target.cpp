#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

// Reconstruct only masks whose first four upper digits have a middle partner.
// The interval lists need constants only modulo p^14 for this selection.

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
using Signed = __int128;
constexpr Word prime = 257;
constexpr std::array<unsigned,9> anchors{4,9,43,115,143,165,199,211,234};
constexpr Wide power(unsigned exponent) {
    Wide value = 1;
    for (unsigned j = 0; j < exponent; ++j) value *= prime;
    return value;
}
constexpr Signed guard = power(10);
constexpr Wide modulus = power(14);
constexpr Word high_order = power(4);
constexpr unsigned data_bits = 33;
constexpr Word digit_mask = (Word{1} << data_bits)-1;

struct Entry {
    Word key_high, key_low, path;
    bool operator<(const Entry& other) const {
        return key_high < other.key_high ||
               (key_high == other.key_high && (key_low < other.key_low ||
                (key_low == other.key_low && path < other.path)));
    }
};

struct Group {
    std::vector<Entry> list;
    Signed radius = 0;
    const Group *left = nullptr, *right = nullptr;
    unsigned first = 0, count = 0;
};

Entry entry(Signed residue, Word upper, Signed radius, Word path) {
    const Wide key = (Wide(residue+radius) << data_bits) | upper;
    return {Word(key>>64), Word(key), path};
}

Signed residue(const Group& group, const Entry& item) {
    return Signed(((Wide(item.key_high) << 64) | item.key_low) >> data_bits) - group.radius;
}

std::array<Wide,prime> weights() {
    std::array<Wide,prime> result{};
    result[0] = 1;
    for (unsigned j = 1; j < prime; ++j) {
        const auto factor = 3*prime-j;
        const auto absolute = result[j-1]*factor%modulus;
        result[j] = absolute ? modulus-absolute : 0;
    }
    return result;
}

Group leaf(const std::vector<unsigned>& sites, const std::array<Wide,prime>& input,
           unsigned first, unsigned count) {
    Group out;
    out.first = first;
    out.count = count;
    out.radius = guard/2;
    out.list.reserve(Word{1} << count);
    Wide value = 0;
    Word mask = 0;
    for (Word k = 0; k < (Word{1} << count); ++k) {
        if (k) {
            const auto bit = std::countr_zero(k);
            const auto flag = Word{1} << bit;
            const auto part = input[sites[first+bit]];
            value += mask&flag ? modulus-part : part;
            if (value >= modulus) value -= modulus;
            mask ^= flag;
        }
        Signed a = value % guard;
        Word q = value / guard;
        if (a > out.radius) {
            a -= guard;
            if (++q == high_order) q = 0;
        }
        out.list.push_back(entry(a,q,out.radius,mask));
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
                const Word q = ((a.key_low & digit_mask) + (b.key_low & digit_mask) + high_order+wrap) % high_order;
                out.list.push_back(entry(x+residue(right,b), q, radius, (Word(i)<<32)|k));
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

void print_mask(const Mask& mask) {
    std::cout << std::hex << mask.back();
    for (auto k = mask.rbegin()+1; k != mask.rend(); ++k)
        std::cout << std::setfill('0') << std::setw(16) << *k;
    std::cout << '\n';
}

std::vector<Word> middle_matches(const char* path) {
    const Word unit=[] {
        Word value=high_order-2;
        for (unsigned j=1;j<prime;++j) value=Wide(value)*(high_order-3*prime+j)%high_order;
        return value;
    }();
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing middle input");
    std::vector<Word> flags((high_order+63)/64);
    std::array<Word,2> pair;
    Word total=0,distinct=0;
    while (input.read(reinterpret_cast<char*>(pair.data()),sizeof(pair))) {
        const Word t=Wide(unit)*pair[0]%high_order;
        const Word a=t?high_order-t:0;
        auto& word=flags[a/64];
        const Word bit=Word{1}<<(a%64);
        distinct+=(word&bit)==0;
        word|=bit;
        ++total;
    }
    if (input.gcount()) throw std::runtime_error("Incomplete middle input");
    std::cerr << total << " middle points enable " << distinct << " projected labels\n";
    return flags;
}

Word catalogue(const Group& left,const Group& right,const std::vector<unsigned>& sites,
               const std::vector<Word>& wanted) {
    Word found = 0, selected = 0;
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
                const Word q=((a[s].key_low&digit_mask)+(b[t].key_low&digit_mask))%high_order;
                if (!((wanted[q/64]>>(q%64))&1)) continue;
                Mask mask{};
                recover(left,s,sites,mask);
                recover(right,t,sites,mask);
                print_mask(mask);
                ++selected;
            }
        }
    }
    std::cerr << "Total root matches " << found << '\n';
    return selected;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    std::ios::sync_with_stdio(false);
    if (argc!=2) throw std::runtime_error("Expected binary middle points");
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
    const auto selected=catalogue(third[0],third[1],sites,wanted);
    std::cerr << "Retained " << selected << " masks\n";
}
