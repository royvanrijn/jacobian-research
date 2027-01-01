// Fast half sum for the four-prime orientation test. The Sage driver supplies
// the edge table and the four complete weight tables in the indicated order.
#include <cstdint>
#include <iostream>

using u64 = std::uint64_t;
constexpr u64 n = 97ULL * 103 * 643 * 709;
int edge[11][11];

template <std::size_t N>
bool read_table(int (&row)[N]) {
    for (int &v : row)
        if (!(std::cin >> v) || v < 0 || v > 2) return false;
    return true;
}

int manin(u64 a) {
    u64 b = n;
    int x = 0, y = 1, value = edge[0][1];
    while (a) {
        const int q = (b / a) % 11;
        const u64 r = b % a;
        b = a;
        a = r;
        const int z = (x + q * y) % 11;
        x = y;
        y = z;
        value += edge[x][y];
    }
    return value % 3;
}

int main() {
    int w[97], x[103], y[643], z[709];
    for (auto &row : edge) if (!read_table(row)) return 1;
    if (!read_table(w) || !read_table(x) || !read_table(y) || !read_table(z))
        return 1;
    u64 terms = 0, sum = 0;
    #pragma omp parallel for reduction(+:terms,sum)
    for (u64 a = 1; a <= n / 2; ++a) {
        int weight = w[a % 97] * x[a % 103] * y[a % 643] * z[a % 709];
        if (weight) {
            sum += weight * manin(a);
            ++terms;
        }
    }
    std::cout << n << ' ' << terms << ' ' << sum << '\n';
}
