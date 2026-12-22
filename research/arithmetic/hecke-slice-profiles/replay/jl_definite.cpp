#include <bits/stdc++.h>
using namespace std;
using Z = long long;
using v = array<Z, 4>;
using M = array<v, 4>;
const Z D = 1077931;
#define FOR(i) for (int i = 0; i < 4; i++)
M one = {{{1}, {0, 1}, {0, 0, 1}, {0, 0, 0, 1}}};
Z divi(Z x, Z y) {
  assert(y > 0 && x % y == 0);
  return x / y;
}
M operator*(M a, M b) {
  M c{};
  FOR(i) FOR(j) FOR(k) c[i][k] += a[i][j] * b[j][k];
  return c;
}
v operator*(v a, M b) {
  v c{};
  FOR(i) FOR(j) c[i] += a[j] * b[j][i];
  return c;
}
M T(M a) {
  FOR(i) for (int j = 0; j < i; j++) swap(a[i][j], a[j][i]);
  return a;
}
M divi(M a, int y) {
  FOR(i) FOR(j) a[i][j] = divi(a[i][j], y);
  return a;
}
struct Ideal {
  M g, r, j;
};
Ideal base = {
    {{{2, 1, 0, 1}, {1, 6, 0, 3}, {0, 0, 2 * D, D}, {1, 3, D, 587964}}},
    {{{0, 1, 0, 0}, {-3, 1, 0, 0}, {3, 5, 6, -11}, {0, 3, 3, -5}}},
    {{{0, 0, 1, 0},
      {-3, -5, -5, 11},
      {-D, 0, 0, 0},
      {-489970, -97996, -2, 5}}}};
// The floating point steps only select unimodular basis operations.
void reduce(Ideal &B) {
  auto &g = B.g;
  M a = one, b = one;
  int k = 1;
  while (k < 4) {
    double mu[4][4] = {}, d[4] = {};
    for (int i = 0; i <= k; i++)
      for (int j = 0; j <= i; j++) {
        double x = g[i][j];
        for (int l = 0; l < j; l++)
          x -= mu[i][l] * mu[j][l] * d[l];
        if (i == j) {
          assert(x > 0);
          d[i] = x;
        } else
          mu[i][j] = x / d[j];
      }
    for (int j = k - 1; j >= 0; j--) {
      Z q = llround(mu[k][j]);
      if (!q)
        continue;
      for (int i = 0; i < j; i++)
        mu[k][i] -= q * mu[j][i];
      mu[k][j] -= q;
      FOR(i) g[k][i] -= q * g[j][i];
      FOR(i) {
        g[i][k] -= q * g[i][j];
        a[k][i] -= q * a[j][i];
        b[i][j] += q * b[i][k];
      }
    }
    if (d[k] >= (0.925 - mu[k][k - 1] * mu[k][k - 1]) * d[k - 1])
      ++k;
    else {
      swap(g[k], g[k - 1]);
      swap(a[k], a[k - 1]);
      FOR(i) {
        swap(g[i][k], g[i][k - 1]);
        swap(b[i][k], b[i][k - 1]);
      }
      k = max(1, k - 1);
    }
  }
  assert(a * b == one);
  B.r = a * B.r * b;
  B.j = a * B.j * b;
}
Z minor3(const M &g, int k) {
  int p = (k + 1) % 4, q = (k + 2) % 4, r = (k + 3) % 4;
  return g[p][p] * (g[q][q] * g[r][r] - g[q][r] * g[r][q]) -
         g[p][q] * (g[q][p] * g[r][r] - g[q][r] * g[r][p]) +
         g[p][r] * (g[q][p] * g[r][q] - g[q][q] * g[r][p]);
}
M hnf(M A, int m) {
  array<array<__int128, 4>, 4> a;
  FOR(i) FOR(j) a[i][j] = A[i][j];
  Z det = 1;
  FOR(i) {
    for (int j = i + 1; j < 4; j++)
      while (a[j][i]) {
        __int128 x = a[i][i] / a[j][i];
        FOR(t) a[i][t] -= x * a[j][t];
        swap(a[i], a[j]);
      }
    if (a[i][i] < 0)
      FOR(t) a[i][t] *= -1;
    assert(a[i][i] > 0 && a[i][i] <= LLONG_MAX);
    Z k = a[i][i];
    det *= k;
    for (int j = 0; j < i; j++) {
      __int128 x = a[j][i] >= 0 ? a[j][i] / k : (a[j][i] - k + 1) / k;
      FOR(t) a[j][t] -= x * a[i][t];
    }
  }
  assert(det == 1LL * m * m);
  FOR(i) FOR(j) A[i][j] = a[i][j];
  return A;
}
// Canonical integral ideal from a shortest vector (minimum over ties).
M key(const Ideal &B) {
  auto &g = B.g;
  Z bound = g[0][0];
  v b;
  FOR(i) {
    b[i] = 0;
    while ((1 + b[i]) * (1 + b[i]) * D * D <= bound * minor3(g, i))
      ++b[i];
  }
  M best{};
  best[0][0] = LLONG_MAX;
  for (Z l = -b[0]; l <= b[0]; l++)
    for (Z m = -b[1]; m <= b[1]; m++)
      for (Z n = -b[2]; n <= b[2]; n++)
        for (Z u = -b[3]; u <= b[3]; u++) {
          v x{l, m, n, u};
          if (x <= v{})
            continue;
          v w = x * g;
          Z N = inner_product(w.begin(), w.end(), x.begin(), 0LL);
          if (N > bound)
            continue;
          if (N < bound)
            best[0][0] = LLONG_MAX, bound = N;
          auto xi = x * B.r;
          FOR(i) xi[i] = 2 * xi[i] - x[i];
          v y = xi * g, z = x * B.j * g, t = xi * B.j * g;
          M A{};
          FOR(i) {
            Z e = divi(t[i], D), b = divi(y[i] - 5 * e, 11),
              c = divi(z[i] - e * D, 2 * D), a = divi(w[i] - b - e, 2);
            A[i] = v{a, b, c, e};
          }
          assert(N > 0 && N % 2 == 0 && N < 90000);
          M h = hnf(A, N / 2);
          if (h < best)
            best = h;
        }
  return best;
}
int rem(Z a, int p) {
  a %= p;
  return a < 0 ? a + p : a;
}
int rr(M &x, int p) {
  int h = 0;
  FOR(i) {
    int j = h;
    while (j < 4 && !rem(x[j][i], p))
      ++j;
    if (j == 4)
      continue;
    swap(x[j], x[h]);
    int y = 1;
    while (rem(y * x[h][i], p) != 1)
      ++y;
    FOR(k) x[h][k] = rem(x[h][k] * y, p);
    FOR(l) if (l != h) {
      Z r = rem(x[l][i], p);
      FOR(k) x[l][k] = rem(x[l][k] - r * x[h][k], p);
    }
    ++h;
  }
  return h;
}
// Right ideals between pI and I. The ramified case uses the radical.
vector<Ideal> adj(const Ideal &B, int p) {
  M x{}, r = B.r, j = B.j, rj = r * j;
  int s = 0;
  if (p == 11) {
    FOR(i)
    FOR(k) j[i][k] =
        divi(6 * one[i][k] + 10 * r[i][k] + 10 * j[i][k] + 2 * rj[i][k], 22);
    rj = r * j;
  }
  for (; D % p && s < p * p * p; s++) {
    FOR(i)
    FOR(k) x[i][k] = rem(r[i][k] + (s % p) * one[i][k] + (s / p % p) * j[i][k] +
                             (s / p / p) * rj[i][k],
                         p);
    if (rr(x, p) == 2)
      break;
  }
  assert(s < p * p * p);
  vector<Ideal> list;
  for (int u = 0; u <= (D % p ? p : 0); u++) {
    v y;
    FOR(i) y[i] = u == p ? x[1][i] : x[0][i] + u * x[1][i];
    M z{y, y * r, y * j, y * rj};
    if (D % p == 0)
      z = B.j;
    assert(rr(z, p) == 2);
    M a{}, b{};
    for (int i = 0, t = 0; i < 4; i++) {
      if (t < 2 && z[t][i] == 1) {
        a[i] = z[t++];
        b[i][i] = p;
        for (int l = i + 1; l < 4; l++)
          b[i][l] = -a[i][l];
      } else
        a[i][i] = p, b[i][i] = 1;
    }
    assert(divi(a * b, p) == one);
    Ideal L{divi(a * B.g * T(a), p), divi(a * r * b, p), divi(a * B.j * b, p)};
    reduce(L);
    list.push_back(L);
  }
  return list;
}
int main() {
  vector<Ideal> all;
  map<M, int> labels;
  auto add = [&](Ideal x) {
    M id = key(x);
    auto [it, fresh] = labels.emplace(id, all.size());
    if (fresh)
      all.push_back(x);
    return it->second;
  };
  reduce(base);
  add(base);
  for (int i = 0; i < all.size(); i++)
    for (auto L : adj(all[i], 3))
      add(L);
  assert(all.size() == 86000);
  vector<int> ps{3, 5, 2, 7, 41, 61, 13, 17, 23, 11, 19, 29, 31, 37, 43};
#pragma omp parallel for schedule(dynamic)
  for (int ic = 0; ic < ps.size(); ic++) {
    int p = ps[ic];
    ofstream out("h" + to_string(p), ios::binary);
    for (int i = 0; i < (int)all.size(); i++) {
      for (auto &L : adj(all[i], p)) {
        int j = labels.at(key(L));
        out.write((char *)&j, 4);
      }
    }
    cerr << "done " << p << endl;
  }
}
