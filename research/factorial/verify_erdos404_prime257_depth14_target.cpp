#define main verify_depth_eleven_catalogue
#include "verify_erdos404_prime257_width771_catalogue.cpp"
#undef main

#include <fstream>

namespace {
constexpr Word projection=power(4);
constexpr Word upper_order=power(6);

struct Lift {
    Word label;
    unsigned value,slope;
    bool operator<(const Lift& rhs) const {
        return std::tie(label,value,slope)<std::tie(rhs.label,rhs.value,rhs.slope);
    }
};

std::vector<Lift> lifts(const char* path,bool negative) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing audited affine input");
    std::vector<Lift> out;
    std::array<Word,2> item;
    while (input.read(reinterpret_cast<char*>(item.data()),sizeof(item))) {
        const auto [a,b]=item;
        if (a>=upper_order || b>=high_order) throw std::runtime_error("Point outside affine group");
        Word label=a%projection;
        if (negative && label) label=projection-label;
        out.push_back({label,unsigned(a/projection),unsigned(b)});
    }
    if (input.gcount() || out.empty()) throw std::runtime_error("Incomplete affine input");
    std::sort(out.begin(),out.end());
    return out;
}

std::vector<Point> join(const std::vector<Lift>& early,const std::vector<Lift>& middle,const char* rank_path) {
    std::vector<Point> out;
    std::size_t i=0,j=0;
    while (i<early.size() && j<middle.size()) {
        if (early[i].label<middle[j].label) {++i;continue;}
        if (early[i].label>middle[j].label) {++j;continue;}
        const Word label=early[i].label;
        const auto first=j;
        do {++j;} while (j<middle.size() && middle[j].label==label);
        const unsigned carry=label!=0;
        do {
            for (std::size_t k=first;k<j;++k) {
                out.push_back({(early[i].value+middle[k].value+carry)%high_order,
                               (early[i].slope+middle[k].slope)%high_order});
            }
            ++i;
        } while (i<early.size() && early[i].label==label);
    }
    const auto n=out.size();
    std::sort(out.begin(),out.end());
    if (rank_path) {
        std::ofstream ranks(rank_path,std::ios::binary);
        for (const auto& [a,b]:out) {
            const Word rank=Word(a)*high_order+b;
            ranks.write(reinterpret_cast<const char*>(&rank),sizeof(rank));
        }
        if (!ranks) throw std::runtime_error("Failed to write ground truth ranks");
    }
    out.erase(std::unique(out.begin(),out.end()),out.end());
    std::cout << n << " matching pairs, " << out.size() << " distinct affine points\n";
    return out;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    if (argc!=3 && argc!=4) throw std::runtime_error("Expected early and middle audited affine inputs, optional rank output");
    const auto early=lifts(argv[1],false);
    const auto middle=lifts(argv[2],true);
    std::cout << "Read " << early.size() << " early and " << middle.size() << " middle points\n";
    const auto points=join(early,middle,argc==4?argv[3]:nullptr);
    Word holes=0;
#pragma omp parallel for reduction(+:holes) schedule(dynamic,1) num_threads(8)
    for (unsigned u0=0;u0<p;++u0) holes+=check_low_parameter(points,u0);
    constexpr Word total=Word(high_order)*high_order;
    std::cout << total-holes << '/' << total << " parameter-target pairs covered\n";
    return holes!=0;
}
