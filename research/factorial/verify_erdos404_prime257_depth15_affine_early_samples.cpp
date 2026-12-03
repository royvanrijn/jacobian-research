// Check that independently evaluated physical examples occur in the full affine stream.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Record = std::array<std::uint32_t,3>;
constexpr std::uint32_t labels=257*257*257;
static_assert(sizeof(Record)==12);

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    try {
        if (argc!=3) throw std::invalid_argument("expected all affine records and independently computed examples");
        std::ifstream input(argv[1],std::ios::binary), examples(argv[2],std::ios::binary);
        if (!input || !examples) throw std::runtime_error("missing input");
        std::vector<std::uint8_t> filter(labels);
        std::unordered_map<std::uint32_t,std::vector<Record>> wanted;
        std::size_t missing=0;
        Record item;
        while (examples.read(reinterpret_cast<char*>(&item),sizeof(item))) {
            if (item[0]>=labels) throw std::invalid_argument("invalid sample");
            wanted[item[0]].push_back(item);
            filter[item[0]]=1;
            ++missing;
        }
        if (examples.gcount() || missing!=170) throw std::runtime_error("wrong example count");
        std::vector<Record> buffer(1U<<21);
        std::uint64_t total=0;
        while (missing) {
            input.read(reinterpret_cast<char*>(buffer.data()),buffer.size()*sizeof(Record));
            if (input.gcount()%sizeof(Record)) throw std::runtime_error("partial final record");
            const auto num=input.gcount()/sizeof(Record);
            if (!num) break;
            total+=num;
            for (std::size_t j=0;j<num;++j) {
                const auto& r=buffer[j];
                if (r[0]>=labels) throw std::invalid_argument("invalid early label");
                if (!filter[r[0]]) continue;
                auto& choices=wanted.at(r[0]);
                const auto it=std::find(choices.begin(),choices.end(),r);
                if (it==choices.end()) continue;
                choices.erase(it);
                if (choices.empty()) filter[r[0]]=0;
                --missing;
            }
        }
        std::cout << "Checked " << total << " records. Missing physical early examples: " << missing << '\n';
        return missing!=0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
