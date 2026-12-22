#include <cstdint>
using u = uint32_t;
extern "C" void mul(int n, int m, int r, const u *__restrict__ a,
                    const u *__restrict__ b, u *__restrict__ c) {
#pragma omp parallel for num_threads(6) if ((long long)n * m * r > 40000000)
  for (int i = 0; i < n; ++i) {
    auto w = c + i * r;
    for (int j = 0; j < m; j++)
      if (u q = a[i * m + j]) {
        auto v = b + j * r;
#pragma omp simd
        for (int k = 0; k < r; k++)
          w[k] += v[k] * q;
      }
  }
}
