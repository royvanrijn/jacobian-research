// Evaluate the integral plus symbol on the continued fraction path to a/D.
// The companion Python driver supplies the 432 Manin values and checks p,q.
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int level = 431;
int path[level][level];

std::vector<int> legendre(int p) {
    std::vector<int> table(p, -1);
    table[0] = 0;
    for (int64_t x = 1; x < p; ++x) table[x*x % p] = 1;
    return table;
}

int symbol(int64_t a, int64_t b) {
    int64_t prev = 0, den = 1;
    int total = path[0][1];  // infinity to 0
    bool negative = true;
    while (a) {
        const int64_t next = prev + (b/a)*den;
        int col = next % level;
        // Negate the second column if the convergent matrix has determinant -1.
        if (negative && col) col = level - col;
        total += path[den % level][col];
        prev = den;
        den = next;
        const int64_t rem = b % a;
        b = a;
        a = rem;
        negative = !negative;
    }
    return total;
}

int main() {
    // Row (1,r) followed by the extra projective point (0,1).
    for (int r = 0; r <= level; ++r) {
        int value;
        if (!(std::cin >> value) || value < -100 || value > 100) return 1;
        for (int u = 1; u < level; ++u) {
            if (r == level) path[0][u] = value;
            else path[u][u*r % level] = value;
        }
    }
    int p, q;
    while (std::cin >> p >> q) {
        if (p <= 2 || p >= q || q > 1200000 || int64_t(p)*q > 4100000000LL) return 2;
        const auto cp = legendre(p), cq = legendre(q);
        const int64_t D = int64_t(p)*q;
        int64_t sum = 0;
        #pragma omp parallel for reduction(+:sum)
        for (int64_t a = 1; a <= D/2; ++a) {
            const int chi = cp[a % p]*cq[a % q];
            if (chi) sum += chi*symbol(a, D);
        }
        if (sum % 4) return 3;
        std::cout << sum/4 << '\n';
    }
}
