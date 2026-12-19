// Positive theta coefficients modulo two for the 345991 certificate.
// Each input weight packs the four image masks. Count one of x and -x
// in each triangular lattice, scattering its weight to the norm index.
// Compile with -O3 and optionally -fopenmp. All arithmetic is integral.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int p = 31, q = 11161, t = 4045, bound = (p+1)*(q+1)/6;
static_assert((t*t+1)%q == 0);

int residue(int x, int mod) {
    int r = x % mod;
    return r < 0 ? r + mod : r;
}

int main() {
    // All coordinates have absolute value <= sqrt(16*5*bound) < 2200.
    // In particular g has absolute value < 570 million.
    std::vector<int> inv(q), root(16*5*bound+1);
    inv[1] = 1;
    for (int i=2; i<q; ++i) inv[i] = q - (q/i)*inv[q%i]%q;
    for (int i=1; i<int(root.size()); ++i)
        root[i] = root[i-1] + ((root[i-1]+1)*(root[i-1]+1) == i);

    std::vector<uint8_t> result(bound+1);
    for (int lattice=0; lattice<3; ++lattice) {
        int h, u, v;
        if (!(std::cin >> h >> u >> v) || h<1 || h>5 ||
            u < -10 || u>10 || v < -10 || v>10) return 1;
        std::vector<uint8_t> weight(q+1);
        int common = 0;
        for (auto& x : weight) {
            int w;
            if (!(std::cin >> w) || w<0 || w>15) return 1;
            x = w;
            common ^= w;
        }
        const int limit = 16*h*bound, step = 4*h;
        #pragma omp parallel
        {
            std::vector<uint8_t> bits(bound+1);
            #pragma omp for schedule(dynamic)
            for (int z=0; z<=root[limit/p]/2; ++z) {
                int d=2*z, r=root[limit/p-d*d]/2;
                for (int y=(z ? -r : 0); y<=r; ++y) {
                    int c=2*y, cd=p*(c*c+d*d), s=root[limit-cd];
                    int low=(z || y ? -s : 0);
                    for (int b=low+residue(v*y+u*z-low,step); b<=s; b+=step) {
                        int rest=cd+b*b, w=root[limit-rest];
                        int left=(z || y || b ? -w : 1);
                        for (int a=left+residue(u*y-v*z-left,step); a<=w; a+=step) {
                            int norm=(rest+a*a)/(16*h);
                            int f=residue(c-t*d-4*(a+t*b),q);
                            int g=residue(a-t*b+4*p*(c+t*d),q);
                            // The line with slope X satisfies f+gX=0.
                            if (g) bits[norm] ^= weight[(q-f)*inv[g]%q];
                            else bits[norm] ^= f ? weight[q] : common;
                        }
                    }
                }
            }
            #pragma omp critical
            for (int k=1; k<=bound; ++k) result[k] ^= bits[k];
        }
    }
    for (int k=1; k<=bound; ++k) std::cout << "0123456789abcdef"[result[k]];
    std::cout << '\n';
}
