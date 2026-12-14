// Integer part of the shared Gram certificate. See GPW1 in the accompanying note.
// Called by check_three_cell_gram_prices.py after its input range checks.
#include <algorithm>
#include <cstdint>
#include <vector>

using I = std::int64_t;
using Wide = __int128;
using Small = std::int32_t;
#ifndef PRICE_NODES
#define PRICE_NODES 136
#define PRICE_WIDTHS 298
#endif
constexpr int L = PRICE_NODES, M = 145, K = PRICE_WIDTHS;
constexpr I unit = I(1) << 24;

// Columns of labels are signed deviations in increasing order. X contains
// nearest integers at scale 2^62 for u = A_i x. Param lists s_i lambda
// followed by the three coordinates s_i g. S, Param, F, Kernel use 2^24.
extern "C" int corrections(const I *X, const Small *Param, const Small *S,
                           const Small *F, const Small *Kernel,
                           const Small *H, Small *extra) {
    // All products of two width features, truncated toward zero.
    std::vector<Small> products(M*K*K);
    for (int m=0; m<M; ++m)
        for (int a=0; a<K; ++a)
            for (int b=0; b<K; ++b)
                products[(m*K+a)*K+b] = I(F[m*K+a])*F[m*K+b]/unit;
    int bad=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(|:bad)
    for (int i=0; i<L; ++i) {
        for (int j=i; j<L; ++j) {
            const int n=i*L-i*(i+1)/2+j;
            const auto *p=Param+4*i*K, *q=Param+4*j*K;
            const auto *left=H+2*n*K, *right=left+K;
            auto *dl=extra+2*n*K, *dr=dl+K;
            // Small tiles keep the exact 64-bit dot products in cache.
            for (int begin=0; begin<K; begin+=8) {
                I sums[8*K]={};
                const int len=std::min(8,K-begin)*K;
                for (int m=0; m<M; ++m) {
                    const auto *row=products.data()+(m*K+begin)*K;
                    const I c=Kernel[n*M+m];
                    #pragma omp simd
                    for (int k=0; k<len; ++k) sums[k]+=c*row[k];
                }
                for (int k=0; k<len; ++k) {
                    const int a=begin+k/K, b=k%K;
                    I cross=2*sums[k]-I(p[a])*S[j]-I(q[b])*S[i];
                    for (int t=1; t<=3; ++t)
                        cross+=2*I(p[t*K+a])*q[t*K+b];
                    // Scale the larger magnitude below 2^37. Division
                    // truncates toward zero for both signs.
                    I u=X[i*K+a], v=X[j*K+b];
                    const I big=std::max(std::abs(u),std::abs(v));
                    const int shift=std::max(0,27-__builtin_clzll(big));
                    u/=I(1)<<shift;
                    v/=I(1)<<shift;
                    const Wide uu=Wide(u)*u, vv=Wide(v)*v;
                    const Wide deficit=Wide(cross/unit)*u*v
                            -1024*(left[a]*uu+right[b]*vv);
                    if (deficit>0) {
                        const Wide denom=1024*(uu+vv);
                        const Wide cost=(deficit+denom-1)/denom;
                        if (cost>(I(1)<<22)) {bad=1; continue;}
                        dl[a]=std::max(dl[a],Small(cost));
                        dr[b]=std::max(dr[b],Small(cost));
                    }
                }
            }
        }
    }
    return bad;
}
