// FIVE_FLOW_CYCLE.md. Run from this directory. All acceptance tests are integer tests.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Z = int64_t;
using Wide = __int128_t;
using Word = vector<int>;
constexpr int G = 5697, K = 147, N = G-K;
constexpr Z den = 6*15625;
constexpr Z unit = Z(1) << 28;

void require(bool ok) {
    if (!ok) throw runtime_error("cycle certificate rejected");
}

Z number(istream &in, Z low, Z high) {
    Z t;
    require(bool(in >> t) && low <= t && t <= high);
    return t;
}

void section(istream &in, string name) {
    string s;
    require(bool(in >> s) && s == name);
}

// The least significant base-4 digit stores the first step, less one.
struct Words {
    vector<Word> good, bad;
    explicit Words(int len) {
        const int n = 1 << (2*len);
        vector<char> seen(n);
        for (int w = 0; w < n; ++w) {
            if (seen[w]) continue;
            int mask = 1, total = 0;
            for (int j = 0; j < len; ++j) {
                total = (total + 1 + ((w >> (2*j)) & 3)) % 5;
                mask |= 1 << total;
            }
            if (total) continue;
            Word orbit;
            for (int h = 1; h <= 4; ++h) for (int sign : {1,-1}) {
                int x = 0;
                for (int j = 0; j < len; ++j) {
                    int d = 1 + ((w >> (2*((len+sign*j)%len))) & 3);
                    x |= ((d*h)%5-1) << (2*j);
                }
                for (int j = 0; j < len; ++j) {
                    if (!seen[x]) {
                        seen[x] = true;
                        orbit.push_back(x);
                    }
                    x = (x >> 2) | ((x & 3) << (2*len-2));
                }
            }
            (mask == 31 ? bad : good).push_back(orbit);
        }
    }
};

// The two coefficient matrices of 2 sqrt(5) times the Fourier reflection.
constexpr int U[4][4] = {{-1,-2,2,1},{-2,1,-1,2},{2,-1,1,-2},{1,2,-2,-1}};
constexpr int V[4][4] = {{1,0,0,1},{0,1,1,0},{0,1,1,0},{1,0,0,1}};

struct Pair { Wide a, b; };  // a + b sqrt(5)
void transform(vector<Pair> &x) {
    const int n = int(x.size());
    for (int step = 1; step < n; step *= 4) {
        const int chunk = min(step,2048);
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < n/(4*chunk); ++k) {
            const int start = 4*((k*chunk)/step)*step + (k*chunk)%step;
            for (int j = start; j < start+chunk; ++j) {
                Pair out[4]{};
                for (int i = 0; i < 4; ++i) for (int t = 0; t < 4; ++t) {
                    Pair p = x[j+t*step];
                    out[i].a += U[i][t]*p.a + 5*V[i][t]*p.b;
                    out[i].b += U[i][t]*p.b + V[i][t]*p.a;
                }
                for (int i = 0; i < 4; ++i) x[j+i*step] = out[i];
            }
        }
    }
}

void vector_test(istream &in, const Words &w, int length) {
    const bool dual = length == 11;
    const Z scale = dual ? 2048*3125 : 4096*15625;
    section(in, dual ? "dual11" : "primal12");
    const auto &support = dual ? w.good : w.bad;
    vector<Z> input(1 << (2*length));
    vector<Pair> x(input.size());
    for (auto &orbit : support) {
        Z value = dual ? number(in,-10000000,9000000) : number(in,300000000,24000000000LL);
        for (int j : orbit) x[j].a = input[j] = value;
    }
    transform(x);
    Wide norm = 0;
    for (auto rows : {&w.good,&w.bad}) for (auto &orbit : *rows) for (int j : orbit) {
        require((dual ? x[j].a : x[j].b) == 0);
        const Wide y = Wide(scale)*input[j] + 5*(dual ? x[j].b : x[j].a);
        if (dual) require(y >= 900*6*scale);
        else {
            const Wide d = 6*Wide(scale)*input[j]-y;
            require(-50000*6*scale <= d && d <= 50000*6*scale);
            norm += d*d;
        }
    }
    require(norm <= Wide(50000*6*scale)*(50000*6*scale));
    cout << length << " steps, " << w.good.size() << " good and " << w.bad.size()
         << " bad orbits, projection test passed" << endl;
}

// Form the integer Gram matrix den * D * P_gg. D counts orbit sizes.
// Tabulate four factors at once, then use three table lookups per word.
struct Small { int a, b; };
Small table4[256][256];
using Mat = vector<vector<Z>>;
Mat gram(const vector<Word> &good) {
    for (int i = 0; i < 256; ++i) for (int j = 0; j < 256; ++j) {
        Small s{1,0};
        for (int h = 0; h < 8; h += 2) {
            int x = (i >> h)&3, y = (j >> h)&3;
            int u = U[x][y], v = V[x][y];
            s = {s.a*u+5*s.b*v,s.b*u+s.a*v};
        }
        table4[i][j] = s;
    }
    Mat A(G,vector<Z>(G));
    #pragma omp parallel for schedule(dynamic,8)
    for (int i = 0; i < G; ++i) {
        int x = good[i][0];
        auto p = table4[x&255], q = table4[(x>>8)&255], r = table4[x>>16];
        for (int j = 0; j < G; ++j) {
            Z a = 0, b = 0;
            for (int y : good[j]) {
                Small u = p[y&255], v = q[(y>>8)&255], w = r[y>>16];
                Z h = Z(u.a)*v.a + 5*Z(u.b)*v.b, t = Z(u.a)*v.b + Z(u.b)*v.a;
                a += h*w.a + 5*t*w.b;
                b += t*w.a + h*w.b;
            }
            require(b == 0 && a%4096 == 0);
            Z z = (i == j ? 15625 : 0) + 5*(a/4096);
            A[i][j] = Z(good[i].size())*z;
            require(abs(A[i][j]) <= 96*den);
        }
    }
    for (int i = 0; i < G; ++i) for (int j = 0; j <= i; ++j)
        require(A[i][j] == A[j][i]);
    return A;
}

// Numerical proposals only. The integer checks below verify every use.
using RealMat = vector<vector<double>>;
RealMat cholesky(const Mat &A, const Word &keep, double shift) {
    RealMat L(N,vector<double>(N));
    #pragma omp parallel
    for (int j = 0; j < N; ++j) {
        #pragma omp for schedule(static)
        for (int i = j; i < N; ++i) {
            double dot = 0;
            #pragma omp simd reduction(+:dot)
            for (int k = 0; k < j; ++k) dot += L[i][k]*L[j][k];
            L[i][j] = double(A[keep[i]][keep[j]])/den - dot;
        }
        #pragma omp single
        L[j][j] = sqrt(L[j][j]-shift);
        #pragma omp for schedule(static)
        for (int i = j+1; i < N; ++i) L[i][j] /= L[j][j];
    }
    return L;
}

void lower_bound(const Mat &A, const Word &keep) {
    auto L = cholesky(A,keep,0.00008);
    Mat F(N);
    for (int i = 0; i < N; ++i) {
        Wide norm = 0;
        for (int j = 0; j <= i; ++j) {
            require(abs(L[i][j]) <= 10);
            Z v = llround(L[i][j]*unit);
            F[i].push_back(v);
            norm += Wide(v)*v;
        }
        require(norm <= Wide(96)*unit*unit);
    }
    // A/den - F F^t/unit^2 strictly dominates 1/100000 by row sums.
    // Dot products are computed modulo 2^64. Their absolute values are
    // <= 96 unit^2 by Cauchy-Schwarz, so the signed conversion is exact.
    #pragma omp parallel for schedule(dynamic,4)
    for (int i = 0; i < N; ++i) {
        Wide margin = 0;
        for (int j = 0; j < N; ++j) {
            uint64_t dot = 0;
            int end = min(i,j);
            #pragma omp simd reduction(+:dot)
            for (int k = 0; k <= end; ++k) dot += uint64_t(F[i][k])*uint64_t(F[j][k]);
            Wide r = Wide(A[keep[i]][keep[j]])*unit*unit - Wide(Z(dot))*den;
            margin += i == j ? r : -max(r,-r);
        }
        require(100000*margin > Wide(den)*unit*unit);
    }
    cout << "5550 principal rows, certified lower bound 1/100000" << endl;
}

void dependencies(const Mat &A, const Word &keep, const Word &omit, Mat &B) {
    auto L = cholesky(A,keep,0);
    // Complete the missing entries of each proposed null vector by solving
    // on the principal rows. Rounded answers are tested on ALL rows below.
    #pragma omp parallel for schedule(static)
    for (int h = 0; h < K; ++h) {
        vector<double> x(N);
        for (int i = 0; i < N; ++i) {
            Z t = 0;
            for (int k : omit) t -= A[keep[i]][k]*B[k][h];
            double d = 0;
            #pragma omp simd reduction(+:d)
            for (int j = 0; j < i; ++j) d += L[i][j]*x[j];
            x[i] = (double(t)/den-d)/L[i][i];
        }
        for (int i = N-1; i >= 0; --i) {
            x[i] /= L[i][i];
            require(abs(x[i]) < 500);
            B[keep[i]][h] = llround(x[i]);
            for (int j = 0; j < i; ++j) x[j] -= x[i]*L[i][j];
        }
    }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < G; ++i) {
        Z sums[K]{};
        for (int j = 0; j < G; ++j) {
            #pragma omp simd
            for (int h = 0; h < K; ++h) sums[h] += A[i][j]*B[j][h];
        }
        for (Z s : sums) require(s == 0);
    }
    // Prove the omitted block invertible modulo 1009.
    for (int i = 0; i < K; ++i) {
        int p = i;
        while (p < K && B[omit[p]][i] == 0) ++p;
        require(p < K);
        swap(B[omit[p]],B[omit[i]]);
        for (int j = i+1; j < K; ++j) {
            auto &u = B[omit[i]], &v = B[omit[j]];
            Z b = v[i];
            for (int k = i; k < K; ++k) v[k] = (u[i]*v[k]-b*u[k])%1009;
        }
    }
    cout << "147 independent exact null vectors on 5697 rows" << endl;
}

int main(int argc, char **argv) {
    ifstream in(argc > 1 ? argv[1] : "five_flow_cycle.txt");
    Words eleven(11), twelve(12);
    require(eleven.good.size() == 1972 && eleven.bad.size() == 7663);
    require(twelve.good.size() == G && twelve.bad.size() == 29825);
    vector_test(in,eleven,11);
    vector_test(in,twelve,12);
    section(in,"omit12");
    Word omit, keep;
    for (int j = 0; j < K; ++j) omit.push_back(number(in,0,G-1));
    for (int j = 0; j < G; ++j)
        if (find(omit.begin(),omit.end(),j) == omit.end()) keep.push_back(j);
    require(keep.size() == N);
    section(in,"kernel12");
    Mat B(G,vector<Z>(K));
    for (int i : omit) for (Z &entry : B[i]) entry = number(in,-500,500);
    string extra;
    require(!(in >> extra));
    Mat A = gram(twelve.good);
    dependencies(A,keep,omit,B);
    lower_bound(A,keep);
}
