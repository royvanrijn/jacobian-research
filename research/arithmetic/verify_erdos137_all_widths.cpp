// Exact finite component of the all-width simple-prime test.
// Build and coverage argument in EFFECTIVE_ABC_POWERFUL_NUMBERS.md.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
using U = uint64_t;
using Wide = __uint128_t;
constexpr U top = 10000000000000000000ULL, small = 1ULL << 26;
constexpr int B = 13, C = 16, K = 2000000;

void require(bool ok) {
    if (!ok) {
        cerr << "failed bound or arithmetic check\n";
        exit(1);
    }
}

// For a short block beginning at m, jump over every width at which
// an already seen simple prime is too large to occur a second time.
void low_starts() {
    constexpr int limit = small + 511;
    vector<int> simple(limit + 1);
    for (int p = 2; p <= limit; ++p) {
        if (simple[p] != 0) continue;
        // A composite prime power can also have no simple divisor.
        // Use the negative sentinel on composites with no simple divisor.
        for (int i = p; i <= limit; i += p) {
            if ((i / p) % p) simple[i] = p;
            else if (!simple[i]) simple[i] = -1;
        }
    }
    U residual = 0;
    for (int m = 1; m < int(small); ++m) {
        int seen = 0, p = 0;
        for (int k = 3; k <= 511; k = max(k+1, p+1)) {
            while (seen < k) p = max(p, simple[m + seen++]);
            if (p >= k) continue;
            ++residual;
            bool found = false;
            for (int q = 2; q < k; ++q) {
                if (simple[q] != q) continue;
                int a = (m+q-1)/q;
                if (a*q < m+k && (a+1)*q >= m+k && a%q) {
                    found = true;
                    break;
                }
            }
            require(found);
        }
    }
    cout << "low_starts " << small-1 << " residual_blocks " << residual << endl;
}

void widths() {
    vector<int> pi(2*K+1), delta(K+1);
    for (int p = 2; p <= 2*K; ++p) {
        if (pi[p]) continue;
        for (int i = p; i <= 2*K; i += p) pi[i] = 1;
        pi[p] = -1;
        if (p <= B || p >= K) continue;
        // At k=p+1 the ceiling starts at 2. At k=jp+1 it rises to j+1.
        delta[p+1] += 4;
        for (int i = 2*p+1; i <= K; i += p) delta[i] += 1 + (i <= C*p);
    }
    int budget = 2*C, margin = 2*K;
    for (int k = 2; k <= 2*K; ++k) {
        pi[k] = pi[k-1] + (pi[k] == -1);
        if (k > K) continue;
        budget += delta[k];
        if (k >= 21) margin = min(margin, 2*k - budget);
    }
    require(margin > 0);
    for (int k = 512; k < K; ++k) {
        require(2*(pi[2*k]+64) < k);
        if (k < 4096) {
            Wide base = 1;
            for (int j = 0; j < 8; ++j) base *= 2*k;
            int bits = 0;
            while ((Wide(1) << bits) < base) ++bits;
            require(8*int(bit_width(unsigned(2*k+1))) + bits*pi[k] < 16*k);
        }
    }
    cout << "widths 21.." << K << " minimum_slack " << margin << endl;
}

U root(U n) {
    U x = sqrt((double)n);
    while (x*x > n) --x;
    while ((x+1)*(x+1) <= n) ++x;
    return x;
}

vector<U> coefficients() {
    constexpr U limit = 2154434;
    require(limit*limit*limit <= top && (limit+1)*(limit+1)*(limit+1) > top);
    vector<bool> ok(limit+1, true);
    for (U i = 2; i <= B; ++i)
        for (U j = i; j <= limit; j += i) ok[j] = false;
    for (U i = 2; i*i <= limit; ++i)
        for (U j = i*i; j <= limit; j += i*i) ok[j] = false;
    vector<U> coeff;
    for (U d = 1; d <= 30030; ++d) if (30030%d == 0)
        for (U b = 1; b*b*b <= top/d; ++b)
            if (ok[b]) coeff.push_back(d*b*b*b);
    sort(coeff.begin(), coeff.end());
    return coeff;
}

struct Job { U a, b, w; };

void clusters() {
    const auto coeff = coefficients();
    vector<Job> jobs;
    for (U u = 8; u*u <= top;) {
        U v = u + min(bit_floor(u), U(1) << 19);
        jobs.push_back({u*u, min(v*v, top+1), bit_floor(u)/8});
        u = v;
    }
    U total = 0, expected = 0, triples = 0;
    for (U h : coeff) expected += root(top/h) - root(63/h);
    int mx = 0;
    #pragma omp parallel for schedule(dynamic) reduction(+:total,triples) reduction(max:mx)
    for (size_t j = 0; j < jobs.size(); ++j) {
        auto [a,b,w] = jobs[j];
        // Include one extra bin. A window starting in this job with span <=w fits two bins.
        U end = min(top,b+w-1);
        int shift = countr_zero(w);
        size_t bins = ((b-a-1)>>shift)+1;
        vector<uint32_t> offsets(bins+3);
        vector<pair<U,U>> start;
        U count = 0;
        for (U h : coeff) {
            if (h > end) break;
            U r = root((a-1)/h)+1;
            if (Wide(h)*r*r > end) continue;
            start.emplace_back(h,r);
            for (Wide x = Wide(h)*r*r; x <= end; ++r, x = Wide(h)*r*r) {
                ++offsets[((U(x)-a)>>shift)+1];
                ++count;
                if (x < b) ++total;
            }
        }
        require(count <= UINT32_MAX);
        for (size_t i = 1; i < offsets.size(); ++i) offsets[i] += offsets[i-1];
        vector<U> points(count);
        for (auto [h,r] : start)
            for (Wide x = Wide(h)*r*r; x <= end; ++r, x = Wide(h)*r*r)
                points[--offsets[((U(x)-a)>>shift)+1]] = U(x);
        for (size_t i = 1; i <= bins; ++i) {
            unsigned l = offsets[i], z = offsets[i+2];
            require(z-l <= C);
            mx = max(mx,int(z-l));
            if (z-l < 3 || b <= small) continue;
            for (unsigned p = l; p < offsets[i+1]; ++p) {
                U t = points[p];
                if (t >= b || t < small) continue;
                bool one = false, two = false;
                for (unsigned q = l; q < z; ++q) {
                    one |= points[q] == t+1;
                    two |= points[q] == t+2;
                }
                if (one && two) ++triples;
            }
        }
    }
    cout << "top " << top << " coefficients " << coeff.size() << " jobs " << jobs.size()
         << " total " << total << " expected " << expected
         << " maximum_pair_of_bins " << mx << " consecutive_triples " << triples << endl;
    require(triples == 0 && total == expected);
}
int main() {
    widths();
    low_starts();
    clusters();
    cout << "PASS" << endl;
}
