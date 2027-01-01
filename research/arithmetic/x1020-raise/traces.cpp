// Short-vector candidates only. geometry.py certifies each selected trace and cover.
#include <array>
#include <cmath>
#include <iostream>

constexpr int n = 17;
using Word = std::array<int, n>;

struct Candidate {
    int norm = 100;
    int weight = 1000;
    Word word{};
};
Candidate best[1 << n];
double upper[n][n];
Word v;

void enumerate(int i, double residual) {
    if (i < 0) {
        int mask = 0, weight = 0;
        for (int j = 0; j < n; ++j) {
            mask |= (v[j] & 1) << j;
            weight += std::abs(v[j]);
        }
        auto &old = best[mask];
        int norm = std::lround(10 - residual);
        if (norm < old.norm || (norm == old.norm && weight < old.weight))
            old = {norm, weight, v};
        return;
    }
    double offset = 0;
    for (int j = i + 1; j < n; ++j) offset += upper[i][j] * v[j];
    double r = std::sqrt(residual + 1e-6);
    int end = std::floor((r - offset) / upper[i][i]);
    for (int k = std::ceil((-r - offset) / upper[i][i]); k <= end; ++k) {
        v[i] = k;
        double x = offset + upper[i][i] * k;
        enumerate(i - 1, residual - x * x);
    }
}

int main() {
    int gram[n][n];
    for (auto &row : gram)
        for (int &a : row)
            if (!(std::cin >> a)) return 1;
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double x = gram[i][j];
            for (int k = 0; k < i; ++k) x -= upper[k][i] * upper[k][j];
            upper[i][j] = i == j ? std::sqrt(x) : x / upper[i][i];
        }
    }
    enumerate(n - 1, 10);
    for (const auto &row : best) {
        if (row.norm != 10) continue;
        for (int c : row.word) std::cout << c << ' ';
        std::cout << '\n';
    }
}
