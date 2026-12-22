#include <bits/stdc++.h>
#include <m4ri/m4ri.h>
using namespace std;
using u = uint32_t;
using Rows = vector<vector<int>>;
// Given a basis adapted to the nullity filtration of T3+1, lift the invariant
// graph. The same binary matrix solves each diagonal block at every precision.
int main(int argc, char **argv) {
  string file = argv[1];
  int n = atoi(argv[2]), d, bits = atoi(argv[3]);
  ifstream ff(file + "c", ios::binary);
  ff.read((char *)&d, 4);
  auto X = mzd_init(n, d);
  for (int i = 0; i < n; ++i)
    ff.read((char *)mzd_row(X, i), 8 * X->width);
  assert(ff);
  ifstream f(file + "3", ios::binary);
  vector<array<int, 4>> t(n);
  f.read((char *)t.data(), 16 * n);
  assert(f);
  auto add = [](mzd_t *Y, int i, mzd_t *Z, int j) {
    for (int k = 0; k < Y->width; k++)
      mzd_row(Y, i)[k] ^= mzd_row(Z, j)[k];
  };
  auto xt = mzd_transpose(nullptr, X);
  auto P = mzp_init(d), Q = mzp_init(n);
  assert(mzd_pluq(xt, P, Q, 0) == d);
  vector<int> idx(n), pp(n, -1);
  iota(idx.begin(), idx.end(), 0);
  for (int i = 0; i < d; i++)
    swap(idx[i], idx[Q->values[i]]);
  auto A = mzd_init(d, d), B = mzd_init(d, d);
  for (int i = 0; i < d; i++) {
    pp[idx[i]] = i;
    add(A, i, X, idx[i]);
    add(B, i, X, idx[i]);
    for (auto j : t[idx[i]])
      add(B, i, X, j);
  }
  auto V = mzd_inv_m4ri(nullptr, A, 0);
  assert(V);
  auto h = mzd_mul(nullptr, V, B, 0);
  vector<int> sizes{0};
  while (sizes.back() < d) {
    int l = sizes.back(), j = l;
    for (; j < d; j++) {
      bool ok = true;
      for (int i = l; i < d; i++)
        if (mzd_read_bit(h, i, j)) {
          ok = false;
          break;
        }
      if (!ok)
        break;
    }
    assert(j > l);
    sizes.push_back(j);
    cerr << j << " ";
  }
  cerr << endl;
  Rows a(n), col(n), bins(6);
  vector<int> deg(n), taken(n), used(n), rest, freecols;
  vector<pair<int, int>> steps;
  for (int i = 0; i < n; i++) {
    set<int> r{i};
    for (int j : t[i])
      if (!r.erase(j))
        r.insert(j);
    for (int j : r)
      if (pp[j] == -1)
        a[i].push_back(j), col[j].push_back(i);
    bins[deg[i] = a[i].size()].push_back(i);
    taken[i] = pp[i] != -1;
  }
  for (int z = 0, k = 0; z < n - d; z++) {
    int i = -1, j = -1;
    for (int l = 1; l <= 5 && i == -1; l++) {
      while (!bins[l].empty() && deg[bins[l].back()] != l)
        bins[l].pop_back();
      if (!bins[l].empty())
        i = bins[l].back();
    }
    if (i < 0) {
      while (taken[k])
        k++;
      j = k;
    } else {
      int best = -1;
      for (int u : a[i])
        if (!taken[u]) {
          int s = 0;
          for (int l : col[u])
            s += deg[l] == 2;
          if (s > best)
            best = s, j = u;
        }
    }
    assert(j >= 0 && !taken[j]);
    if (i >= 0 && deg[i] == 1)
      steps.push_back({i, j}), used[i] = 1;
    else
      freecols.push_back(j);
    taken[j] = 1;
    for (int l : col[j])
      bins[--deg[l]].push_back(l);
  }
  for (int i = 0; i < n; i++)
    if (!used[i])
      rest.push_back(i);
  int s = rest.size();
  assert(s == freecols.size() + d);
  cerr << "deferred " << s << endl;
  auto C = mzd_init(n, s), H = mzd_init(s, s);
  for (int i = 0; i < s - d; i++)
    mzd_write_bit(C, freecols[i], d + i, 1);
  for (auto [i, j] : steps) {
    memcpy(mzd_row(C, j), mzd_row(X, i), X->width * 8);
    for (int l : a[i])
      if (l != j)
        add(C, j, C, l);
  }
  for (int i = 0; i < s; i++) {
    memcpy(mzd_row(H, i), mzd_row(X, rest[i]), X->width * 8);
    for (int j : a[rest[i]])
      add(H, i, C, j);
  }
  mzd_free(C);
  auto L = mzp_init(s), R = mzp_init(s);
  assert(mzd_pluq(H, L, R, 0) == s);
  cerr << "pluq ok" << endl;
  const int w = (d + 15) / 16 * 16;
  vector<u> vals(n * w), mat(d * w);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < d; j++)
      vals[i * w + j] = mzd_read_bit(X, i, j);
  for (int i = 0; i < d; i++)
    for (int j = 0; j < d; j++)
      mat[i * w + j] = mzd_read_bit(h, i, j);
  assert(d <= 2048);
  auto calc = [&](int bit) {
    auto F = mzd_init(n, d);
#pragma omp parallel for num_threads(8)
    for (int i = 0; i < n; i++) {
      u v[2048] = {};
      for (int j = 0; j < d; j++) {
        u q = vals[i * w + j];
        if (!q)
          continue;
#pragma omp simd
        for (int k = 0; k < w; k++)
          v[k] += q * mat[j * w + k];
      }
      for (int j = 0; j < d; j++) {
        u z = v[j] - vals[i * w + j];
        for (int l : t[i])
          z -= vals[l * w + j];
        assert((z & ((1u << bit) - 1)) == 0);
        if ((z >> bit) & 1)
          mzd_write_bit(F, i, j, 1);
      }
    }
    return F;
  };
  for (int bit = 1; bit < bits; bit++) {
    auto F = calc(bit), Y = mzd_init(n, d), J = mzd_init(d, d);
    for (int z = 1; z < sizes.size(); z++) {
      int l = sizes[z - 1], r = sizes[z], m = r - l;
      auto U = mzd_submatrix(nullptr, F, 0, l, n, r);
      if (l) {
        auto Z = mzd_submatrix(nullptr, h, 0, l, d, r);
        mzd_addmul(U, Y, Z, 0);
        mzd_free(Z);
      }
      auto orig = mzd_copy(nullptr, U);
      for (auto [i, j] : steps)
        for (int k : col[j])
          if (k != i)
            add(U, k, U, i);
      auto W = mzd_init(s, m);
      for (int i = 0; i < s; i++)
        add(W, i, U, rest[i]);
      mzd_apply_p_left(W, L);
      mzd_trsm_lower_left(H, W, 0);
      mzd_trsm_upper_left(H, W, 0);
      mzd_apply_p_left_trans(W, R);
      auto F1 = mzd_init(n, m);
      for (int i = 0; i < s - d; i++)
        add(F1, freecols[i], W, i + d);
      auto U1 = mzd_init(n, m), W1 = mzd_init(d, m);
      for (int j = 0; j < d; j++)
        add(W1, j, W, j);
      mzd_mul(U1, X, W1, 0);
      mzd_add(U1, U1, orig);
      mzd_free(orig);
      for (auto [i, j] : steps) {
        add(F1, j, U1, i);
        for (int k : a[i])
          if (k != j)
            add(F1, j, F1, k);
      }
      for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
          if (mzd_read_bit(F1, i, j))
            mzd_write_bit(Y, i, j + l, 1), vals[i * w + j + l] |= 1u << bit;
      for (int i = 0; i < d; i++)
        for (int j = 0; j < m; j++)
          if (mzd_read_bit(W, i, j))
            mat[i * w + j + l] |= 1u << bit;
      for (auto xx : {U, W, F1, U1, W1})
        mzd_free(xx);
    }
    for (auto xx : {F, Y, J})
      mzd_free(xx);
    if (bit == bits - 1) {
      auto test = calc(bit + 1);
      mzd_free(test);
      ofstream out(file + "lift" + to_string(bit + 1), ios::binary);
      for (int i = 0; i < n; i++)
        out.write((char *)&vals[i * w], 4 * d);
    }
  }
}
