// Locate independently replayed physical samples in the exact early shards.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Record=std::array<std::uint32_t,3>;
using Word=std::uint64_t;
constexpr Word order=Word(257)*257*257*257,tile_size=Word{1}<<28,tiles=(order+tile_size-1)/tile_size;
static_assert(sizeof(Record)==12);

Word low(const Record& item) { return item[0]|(Word(item[2]&1)<<32); }
Word high(const Record& item) { return item[1]|(Word(item[2]>>1)<<32); }

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        if (argc!=3) throw std::invalid_argument("expected early shard directory and independently computed examples");
        const std::filesystem::path dir=argv[1];
        std::ifstream examples(argv[2],std::ios::binary);
        if (!examples) throw std::runtime_error("missing audit samples");
        std::array<std::unordered_map<Word,Record>,tiles> wanted;
        Record item;
        Word samples=0;
        while (examples.read(reinterpret_cast<char*>(&item),sizeof(item))) {
            const Word x=low(item);
            if (x>=order || high(item)>=order) throw std::invalid_argument("wrong sample");
            const auto inserted=wanted[x/tile_size].emplace(x,item);
            if (!inserted.second) throw std::invalid_argument("duplicate sample projection");
            ++samples;
        }
        if (examples.gcount() || samples!=170) throw std::runtime_error("wrong example count");
        std::vector<Record> buffer(1U<<21);
        constexpr Word filter_size=Word{1}<<24;
        std::vector<std::uint8_t> filter(filter_size/8);
        Word total=0;
        for (unsigned tile=0;tile<tiles;++tile) {
            auto& target=wanted[tile];
            if (target.empty()) continue;
            const auto path=dir/("tile_"+std::to_string(tile)+".bin");
            std::ifstream input(path,std::ios::binary);
            if (!input) throw std::runtime_error("missing early shard");
            std::fill(filter.begin(),filter.end(),0);
            for (const auto& entry:target) {
                const Word rem=entry.first&(filter_size-1);
                filter[rem/8]|=std::uint8_t(1)<<(rem%8);
            }
            while (!target.empty()) {
                input.read(reinterpret_cast<char*>(buffer.data()),buffer.size()*sizeof(Record));
                if (input.gcount()%sizeof(Record)) throw std::runtime_error("partial final record");
                const auto num=input.gcount()/sizeof(Record);
                if (!num) break;
                total+=num;
                for (std::size_t j=0;j<num;++j) {
                    const auto& r=buffer[j];
                    const Word x=low(r);
                    if (x/tile_size!=tile || x>=order || high(r)>=order)
                        throw std::invalid_argument("invalid early shard entry");
                    const Word rem=x&(filter_size-1);
                    if (((filter[rem/8]>>(rem%8))&1)==0) continue;
                    const auto it=target.find(x);
                    if (it!=target.end() && it->second==r) target.erase(it);
                }
            }
            if (!target.empty()) throw std::runtime_error("missing physical early sample in exact shard");
        }
        std::cout << "Scanned " << total << " records. Found all 170 physical early examples.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
