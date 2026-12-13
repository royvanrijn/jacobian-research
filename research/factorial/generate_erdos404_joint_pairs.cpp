// Build the two-layer input lists for the depth-18 joint payment certificate.
// A path is either a leaf bitmask or the indices of its two disjoint children.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using U = std::uint32_t;
using W = std::uint64_t;
using I = __int128;
constexpr int p = 257;
constexpr int anchors[] = {4,9,43,115,143,165,199,211,234};
using Mask = std::array<W,9>;
struct Item {
    W lo;
    std::int64_t hi;
    W path;
    Item(I x, W y) : lo(x), hi(x >> 64), path(y) {}
    I key() const { return I(hi) * (I(1) << 64) + lo; }
    bool operator<(const Item& b) const {
        return hi < b.hi || (hi == b.hi && lo < b.lo);
    }
};
using List = std::vector<Item>;
std::array<List,64> tree;
std::array<std::vector<W>,64> paths;
std::vector<int> sites;
std::array<I,2*p> weights;
I modulus = 1;

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid list parameter, size or output");
}

int first(int j) { return j/2*31 + j%2*15; }
void leaf(int n) {
    const int j = n-32;
    auto& out = tree[n];
    out.emplace_back(0,0);
    for (int i=0; i<15+j%2; ++i) {
        for (int z=0; z<(1<<i); ++z) {
            I x = out[z].key() + weights[sites[first(j)+i]];
            if (x > modulus/2) x -= modulus;
            out.emplace_back(x,z+(1<<i));
        }
    }
    std::sort(out.begin(),out.end());
}

void combine(int n, int level) {
    auto& a = tree[2*n];
    auto& b = tree[2*n+1];
    auto& out = tree[n];
    const I radius = (modulus >> (7+25*(level-1))) * 123 / 100;
    constexpr U limits[] = {0,42000000,53000000,79000000,185000000};
    out.reserve(limits[level]);
    const int wrap = level == 1;
    for (int k=-wrap; k<=wrap; ++k) {
        U lower = b.size(), upper = lower;
        for (U i=0; i<a.size(); ++i) {
            const I x = a[i].key() + k*modulus;
            while (lower && b[lower-1].key()+x >= -radius) --lower;
            while (upper && b[upper-1].key()+x > radius) --upper;
            for (U z=lower; z<upper; ++z) {
                require(out.size() < limits[level]);
                out.emplace_back(x+b[z].key(),(W(i)<<32)|z);
            }
        }
    }
    for (int c : {2*n, 2*n+1}) {
        paths[c].reserve(tree[c].size());
        for (const auto& item : tree[c]) paths[c].push_back(item.path);
        List().swap(tree[c]);
    }
    std::sort(out.begin(),out.end());
}

void recover(int n, U i, Mask& mask) {
    const W path = n<=3 ? tree[n][i].path : paths[n][i];
    if (n<32) {
        recover(2*n,U(path>>32),mask);
        recover(2*n+1,U(path),mask);
        return;
    }
    const int j = n-32;
    for (int k=0; k<15+j%2; ++k) {
        if ((path>>k)&1) {
            int s = sites[first(j)+k];
            mask[s/64] |= W(1)<<(s%64);
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    require(argc==3);
    const int layer = std::stoi(argv[1]), guard = std::stoi(argv[2]);
    require((guard==15 && (layer==6 || layer==10)) || (guard==14 && layer==10));
    for (int i=0; i<guard; ++i) modulus *= p;
    weights[0] = 1;
    // Double and add to keep even the intermediate values inside signed 128 bits.
    for (int i=1; i<2*p; ++i) {
        I x = modulus-weights[i-1], sum = 0;
        for (int u=layer*p-i; u; u>>=1) {
            if (u&1) sum = (sum+x)%modulus;
            x = 2*x%modulus;
        }
        weights[i] = sum;
    }
    for (int i=0; i<p; ++i) {
        if (std::find(std::begin(anchors),std::end(anchors),i)==std::end(anchors)) {
            sites.push_back(i);
            sites.push_back(i+p);
        }
    }
    require(sites.size()==496);
    #pragma omp parallel for
    for (int n=32; n<64; ++n) leaf(n);
    for (int level=1; level<=4; ++level) {
        const int count = 32>>level;
        #pragma omp parallel for
        for (int n=count; n<2*count; ++n) combine(n,level);
    }
    std::ios::sync_with_stdio(false);
    const auto& a = tree[2];
    const auto& b = tree[3];
    U j = b.size(), count = 0;
    for (U i=0; i<a.size(); ++i) {
        const I x = a[i].key();
        if (guard==14 && x > -1235759751) break;
        while (j && b[j-1].key()+x >= 0) --j;
        for (U z=j; z<b.size() && b[z].key()+x==0; ++z) {
            Mask mask{};
            recover(2,i,mask);
            recover(3,z,mask);
            for (auto it=mask.rbegin(); it!=mask.rend(); ++it)
                std::cout << std::hex << std::setw(16) << std::setfill('0') << *it;
            std::cout << '\n';
            ++count;
        }
    }
    std::cout.flush();
    require(std::cout.good() && count==(guard==14 ? 630000u : layer==6 ? 42846u : 42952u));
}
