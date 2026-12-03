#include <algorithm>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr unsigned p = 257;
constexpr unsigned q = p*p*p;
constexpr unsigned unseen = p, two = p+1;

struct Shift { unsigned low, high; };

std::vector<Shift> read(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("cannot open shifts");
    std::vector<std::uint64_t> seen;
    std::uint64_t value;
    while (input.read(reinterpret_cast<char*>(&value),sizeof(value))) {
        if (value >= std::uint64_t(q)*p) throw std::runtime_error("shift outside full group");
        seen.push_back(value);
    }
    if (input.gcount() || seen.empty()) throw std::runtime_error("empty or incomplete shifts");
    std::sort(seen.begin(),seen.end());
    seen.erase(std::unique(seen.begin(),seen.end()),seen.end());
    std::vector<Shift> out;
    for (auto number : seen) out.push_back({unsigned(number%q),unsigned(number/q)});
    return out;
}

int main(int argc, char** argv) {
    static_assert(std::endian::native == std::endian::little);
    if (argc != 3) throw std::invalid_argument("expected the early and late shifts");
    const auto early=read(argv[1]), late=read(argv[2]);
    std::vector<unsigned> first(q,unseen);
    unsigned todo=q, used=0;
    for (const auto& a : early) {
        ++used;
        for (const auto& b : late) {
            unsigned x=a.low+b.low;
            const bool carry=x>=q;
            if (carry) x-=q;
            auto& current=first[x];
            if (current==two) continue;
            unsigned h=a.high+b.high+carry;
            if (h>=p) h-=p;
            if (current==unseen) current=h;
            else if (current!=h) {
                current=two;
                --todo;
            }
        }
        if (!todo) break;
    }
    std::cout << q-todo << '/' << q << " projected classes have two different lifts, "
              << "after " << used << " early choices from " << early.size()
              << " and " << late.size() << " late choices\n";
    for (unsigned x=0, shown=0; x<q && shown<20; ++x) {
        if (first[x]!=two) {
            std::cout << "unresolved " << x << " first=" << first[x] << '\n';
            ++shown;
        }
    }
    return todo!=0;
}
