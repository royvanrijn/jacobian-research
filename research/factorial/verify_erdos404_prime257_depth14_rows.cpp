#define main verify_depth_eleven_catalogue
#include "verify_erdos404_prime257_width771_catalogue.cpp"
#undef main

#include <chrono>
#include <fstream>

namespace {
constexpr Word row_order=Word(high_order)*high_order;

std::vector<Point> read_row(const std::string& path,unsigned j,const std::vector<Word>& additions) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing affine row");
    std::vector<Word> ranks;
    Word rank;
    while (input.read(reinterpret_cast<char*>(&rank),sizeof(rank))) {
        if (rank>=row_order) throw std::runtime_error("Affine point outside the two-digit group");
        ranks.push_back(rank);
    }
    if (input.gcount() || ranks.empty()) throw std::runtime_error("Incomplete affine row");
    ranks.insert(ranks.end(),additions.begin(),additions.end());
    const auto count=ranks.size();
    std::sort(ranks.begin(),ranks.end());
    ranks.erase(std::unique(ranks.begin(),ranks.end()),ranks.end());
    std::cout << "Row " << j << ": " << count << " pairs, " << ranks.size() << " affine points" << std::endl;
    std::vector<Point> points;
    points.reserve(ranks.size());
    for (Word r:ranks) points.push_back({unsigned(r/high_order),unsigned(r%high_order)});
    return points;
}

std::array<std::vector<Word>,p> repairs(const char* path) {
    std::array<std::vector<Word>,p> result;
    if (!path) return result;
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Missing audited repair ranks");
    unsigned row;
    Word rank;
    while (input>>row>>rank) {
        if (row>=p || rank>=row_order) throw std::runtime_error("Repair rank outside the group");
        result[row].push_back(rank);
    }
    if (!input.eof()) throw std::runtime_error("Incomplete repair rank");
    return result;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    if (argc<2 || argc>5) throw std::runtime_error("Expected row prefix, optional half-open range, and optional repair ranks");
    const std::string prefix=argv[1];
    const unsigned first=argc>=4?std::stoul(argv[2]):0;
    const unsigned stop=argc>=4?std::stoul(argv[3]):p;
    const auto additions=repairs(argc==3?argv[2]:argc==5?argv[4]:nullptr);
    if (first>=stop || stop>p) throw std::runtime_error("Row range outside p");
    Word total=0;
    for (unsigned j=first;j<stop;++j) {
        const auto start=std::chrono::steady_clock::now();
        const auto points=read_row(prefix+std::to_string(j)+".bin",j,additions[j]);
        Word holes=0;
#pragma omp parallel for reduction(+:holes) schedule(dynamic,1) num_threads(8)
        for (unsigned u0=0;u0<p;++u0) holes+=check_low_parameter(points,u0);
        total+=holes;
        const std::chrono::duration<double> elapsed=std::chrono::steady_clock::now()-start;
        std::cout << "Row " << j << ": " << holes << " holes in " << row_order
                  << " pairs in " << elapsed.count() << "s" << std::endl;
    }
    const Word target_count=Word(stop-first)*row_order;
    std::cout << target_count-total << '/' << target_count << " parameter-target pairs covered\n";
    return total!=0;
}
