#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <vector>

// Test selected projected classes at N=p^15 using the depth-fifteen core
// bitmap and the same two physical palettes as the depth-fourteen cover.

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
constexpr Word p=257;
constexpr Word coarse=p*p*p;
constexpr Word order=coarse*p;
constexpr Word words=(order+63)/64;
constexpr Word all=~Word{0};
constexpr Word tail=(Word{1}<<(order%64))-1;

using Record=std::array<Word,2>;
std::vector<Record> read(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing palette input");
    std::vector<Record> records;
    Record item;
    while (input.read(reinterpret_cast<char*>(item.data()),sizeof(item))) {
        if (item[0]>=coarse*order || item[1]>=p) throw std::runtime_error("Palette point outside the projected group");
        records.push_back(item);
    }
    if (input.gcount() || records.empty()) throw std::runtime_error("Incomplete palette input");
    return records;
}

std::vector<Word> primary(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing primary support");
    std::vector<Word> bitmap(2*words+1);
    input.read(reinterpret_cast<char*>(bitmap.data()),words*sizeof(Word));
    if (!input || input.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("Wrong primary support size");
    if (bitmap[words-1]&~tail) throw std::runtime_error("Malformed final word");
    std::vector<std::uint16_t> fibres(coarse);
    Word total=0;
    for (Word i=0;i<words;++i) {
        Word bits=bitmap[i];
        while (bits) {
            const Word x=64*i+std::countr_zero(bits);
            ++fibres[x%coarse];
            ++total;
            bits&=bits-1;
        }
    }
    const auto [low,high]=std::minmax_element(fibres.begin(),fibres.end());
    const auto empty=std::count(fibres.begin(),fibres.end(),0);
    std::cout << "Primary support " << total << '/' << order << ", coarse fibre sizes " << *low << " through "
              << *high << ", empty " << empty << std::endl;
    constexpr unsigned bit=order%64;
    const Word last=bitmap[words-1];
    for (Word i=0;i+1<words;++i) {
        const Word value=bitmap[i];
        bitmap[order/64+i]|=value<<bit;
        bitmap[order/64+i+1]|=value>>(64-bit);
    }
    bitmap[order/64+words-1]|=last<<bit;
    bitmap[order/64+words]|=last>>(64-bit);
    return bitmap;
}

std::vector<Word> shifts(const std::vector<Record>& early,const std::vector<Record>& late,
                         Word x,Word inverse,Word& preferred) {
    std::unordered_set<Word> stored;
    std::vector<Word> answer;
    for (const auto& [a,slope]:early) {
        const Word r=a%coarse;
        const Word target=(x+coarse-r)%coarse;
        const auto start=std::lower_bound(late.begin(),late.end(),Record{target,0});
        const auto stop=std::lower_bound(start,late.end(),Record{target+1,0});
        const Word carry=r+target>=coarse;
        for (auto k=start;k!=stop;++k) {
            const Word shift=Wide(inverse)*(a/coarse+(*k)[1]+carry)%order;
            if (stored.insert(shift).second) {
                answer.push_back(shift);
                preferred+=(slope==219);
            }
        }
    }
    return answer;
}

Word maximum_fibre(const std::vector<Word>& shifts,Word count) {
    std::vector<Word> labels;
    for (Word j=0;j<count;++j) labels.push_back(shifts[j]%coarse);
    std::sort(labels.begin(),labels.end());
    Word biggest=0;
    for (auto k=labels.begin();k!=labels.end();) {
        const auto next=std::upper_bound(k,labels.end(),*k);
        biggest=std::max(biggest,Word(next-k));
        k=next;
    }
    return biggest;
}

void rotate_into(std::vector<Word>& hit,const std::vector<Word>& source,const std::vector<Word>& shifts,
                 Word first,Word stop) {
    constexpr Word size=4096;
    const Word chunks=(words+size-1)/size;
#pragma omp parallel for schedule(static) num_threads(8)
    for (Word chunk=0;chunk<chunks;++chunk) {
        const Word start=size*chunk, end=std::min(start+size,words);
        for (Word j=first;j<stop;++j) {
            const Word bit=shifts[j]?order-shifts[j]:0;
            const Word at=bit/64;
            const unsigned delta=bit%64;
            if (!delta) {
                for (Word k=start;k<end;++k) hit[k]|=source[at+k];
            } else {
                for (Word k=start;k<end;++k) hit[k]|=(source[at+k]>>delta)|(source[at+k+1]<<(64-delta));
            }
        }
    }
    hit.back()|=~tail;
}

Word holes(const std::vector<Word>& hit) {
    Word missing=0;
#pragma omp parallel for reduction(+:missing) schedule(static) num_threads(8)
    for (Word j=0;j<words;++j) missing+=64-std::popcount(hit[j]);
    return missing;
}

Word replay(const std::vector<Word>& source,const std::vector<Word>& shifts,Word preferred) {
    if (shifts.empty()) throw std::runtime_error("Projected class has no shift");
    std::vector<Word> hit(words);
    Word previous=0;
    for (Word count:{Word{1},Word{4},Word{16},preferred,std::max(Word{96},preferred)}) {
        count=std::min<Word>(count,shifts.size());
        if (count<=previous) continue;
        rotate_into(hit,source,shifts,previous,count);
        previous=count;
        std::cout << count << " shifts, " << holes(hit) << " holes remain" << std::endl;
    }
    Word missing=0,last=0;
#pragma omp parallel for reduction(+:missing) reduction(max:last) schedule(static) num_threads(8)
    for (Word j=0;j<words;++j) {
        Word absent=~hit[j];
        while (absent) {
            const Word target=64*j+std::countr_zero(absent);
            absent&=absent-1;
            Word k=previous;
            for (;k<shifts.size();++k) {
                const Word shift=shifts[k];
                const Word x=target>=shift?target-shift:target+order-shift;
                // The second copy sets padding above the last bit only.
                if ((source[x/64]>>(x%64))&1) break;
            }
            if (k==shifts.size()) ++missing;
            else last=std::max(last,k+1);
        }
    }
    std::cout << "All tested shifts: " << missing << " holes; prefix of " << std::max(last,previous)
              << " shifts suffices for all repairable targets" << std::endl;
    return missing;
}
}

int main(int argc,char** argv) {
    if (argc<6) throw std::runtime_error("Expected core bitmap, early palette, late palette, inverse unit, and projected labels");
    const auto source=primary(argv[1]);
    auto early=read(argv[2]);
    auto late=read(argv[3]);
    const Word inverse=std::stoull(argv[4]);
    if (!inverse || inverse>=order || inverse%p==0) throw std::runtime_error("Invalid inverse embedding unit");
    std::sort(early.begin(),early.end(),[](const Record& a,const Record& b){
        return std::pair(a[1]!=219,a[0])<std::pair(b[1]!=219,b[0]);
    });
    for (auto& pair:late) pair={pair[0]%coarse,pair[0]/coarse};
    std::sort(late.begin(),late.end());
    late.erase(std::unique(late.begin(),late.end()),late.end());
    Word total_missing=0;
    for (int j=5;j<argc;++j) {
        const Word x=std::stoull(argv[j]);
        if (x>=coarse) throw std::runtime_error("Projected class outside p^3");
        Word preferred=0;
        const auto menu=shifts(early,late,x,inverse,preferred);
        std::cout << "Projection " << x << ": " << menu.size() << " distinct shifts, " << preferred
                  << " from slope 219, maximum high-fibre sizes " << maximum_fibre(menu,menu.size())
                  << " (all slopes) and " << maximum_fibre(menu,preferred) << " (slope 219)" << std::endl;
        total_missing+=replay(source,menu,preferred);
    }
    return total_missing!=0;
}
