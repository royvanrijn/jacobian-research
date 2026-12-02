// Reuse the two-digit affine support checker from the depth-eleven replay.
#define main verify_depth_eleven_catalogue
#include "verify_erdos404_prime257_width771_catalogue.cpp"
#undef main

#include <chrono>
#include <fstream>

namespace {
constexpr Word modulus_middle=power(5);
constexpr Word modulus_early=power(4);
using BinaryPoint=std::array<Word,2>;

std::vector<std::vector<Point>> get_early(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing early input");
    std::vector<std::vector<Point>> early(high_order);
    BinaryPoint record;
    unsigned n=0;
    while (input.read(reinterpret_cast<char*>(record.data()),sizeof(record))) {
        const auto [a,b]=record;
        if (a>=modulus_early || b>=high_order) throw std::runtime_error("Early residue out of range");
        early[a%high_order].push_back({unsigned(a/high_order),unsigned(b)});
        ++n;
    }
    if (input.gcount() || n!=2008871) throw std::runtime_error("Incomplete early input");
    return early;
}

struct Embedded {
    unsigned low, high, slope;
};

std::vector<Embedded> get_middle(const char* path) {
    std::ifstream input(path,std::ios::binary);
    if (!input) throw std::runtime_error("Missing middle input");
    std::vector<Embedded> out;
    BinaryPoint record;
    while (input.read(reinterpret_cast<char*>(record.data()),sizeof(record))) {
        const auto [a,b]=record;
        if (a>=modulus_middle || a%p || b>=p) throw std::runtime_error("Middle residue outside the zero projection");
        const Word quotient=a/p;
        out.push_back({unsigned(quotient%high_order),unsigned(quotient/high_order),unsigned(p*b)});
    }
    if (input.gcount() || out.empty()) throw std::runtime_error("Incomplete middle input");
    std::cout << "Read " << out.size() << " middle points in the zero projection" << std::endl;
    return out;
}

std::vector<Point> row(const std::vector<std::vector<Point>>& early,const std::vector<Embedded>& middle,unsigned x) {
    std::vector<Point> out;
    for (const auto& [low,high,slope]:middle) {
        // The middle point fixes the early label needed in this row.
        // The carry into the two highest digits is part of the intercept.
        const unsigned needed=(x+high_order-low)%high_order;
        const unsigned carry=needed+low>=high_order;
        for (const auto& [a,b]:early[needed])
            out.push_back({(a+high+carry)%high_order,(b+slope)%high_order});
    }
    const auto count=out.size();
    std::sort(out.begin(),out.end());
    out.erase(std::unique(out.begin(),out.end()),out.end());
    std::cout << "Row " << x << ": " << count << " pairs, " << out.size() << " affine points" << std::endl;
    return out;
}
}

int main(int argc,char** argv) {
    static_assert(std::endian::native==std::endian::little);
    if (argc!=3 && argc!=5) throw std::runtime_error("Expected early and middle inputs with an optional row range");
    const unsigned first=argc==5?std::stoul(argv[3]):0;
    const unsigned stop=argc==5?std::stoul(argv[4]):p;
    if (first>=stop || stop>p) throw std::runtime_error("Row range outside p");
    const auto early=get_early(argv[1]);
    const auto middle=get_middle(argv[2]);
    Word total=0;
    for (unsigned j=first;j<stop;++j) {
        const unsigned x=p*j;
        const auto start=std::chrono::steady_clock::now();
        const auto points=row(early,middle,x);
        Word holes=0;
#pragma omp parallel for reduction(+:holes) schedule(dynamic,1) num_threads(8)
        for (unsigned u0=0;u0<p;++u0) holes+=check_low_parameter(points,u0);
        total+=holes;
        const std::chrono::duration<double> elapsed=std::chrono::steady_clock::now()-start;
        std::cout << "Row " << x << ": " << holes << " holes in " << Word(high_order)*high_order
                  << " pairs in " << elapsed.count() << "s" << std::endl;
    }
    const Word target_count=Word(stop-first)*high_order*high_order;
    std::cout << target_count-total << '/' << target_count << " parameter-target pairs covered\n";
    return total!=0;
}
