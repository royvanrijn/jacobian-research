// Compute the entire primary space for T3+1 on 431 with 41 and 61 flags.
#include <bits/stdc++.h>
#include <m4ri/m4ri.h>
using namespace std;
#ifdef NDEBUG
#error Enable assertions
#endif
using Rows = vector<vector<int>>;
const int n = 93312;
int main() {
  Rows a(n), col(n);
  for (int i = 0; i < n; ++i) {
    set<int> terms{i};
    for (int h = 0; h < 4; ++h) {
      int j;
      cin.read((char *)&j, sizeof j);
      assert(cin && j >= 0 && j < n);
      if (!terms.erase(j))
        terms.insert(j);
    }
    for (int j : terms)
      a[i].push_back(j), col[j].push_back(i);
  }
  assert(cin.peek() == EOF);
  // Peel singleton equations and otherwise defer a column of
  // a shortest active equation. Store the triangular substitution.
  vector<int> deg(n), used(n), taken(n), freecols, rest;
  vector<pair<int, int>> steps;
  Rows bins(6);
  for (int i = 0; i < n; ++i)
    bins[deg[i] = a[i].size()].push_back(i);
  for (int h = 0, k = 0; h < n; ++h) {
    int i = -1, j = -1;
    for (int d = 1; d <= 5 && i == -1; ++d) {
      while (!bins[d].empty() && deg[bins[d].back()] != d)
        bins[d].pop_back();
      if (!bins[d].empty())
        i = bins[d].back();
    }
    if (i < 0) {
      while (taken[k])
        ++k;
      j = k;
    } else {
      int best = -1;
      for (int l : a[i])
        if (!taken[l]) {
          int score = 0;
          for (int t : col[l])
            score += deg[t] == 2;
          if (score > best)
            j = l, best = score;
        }
    }
    assert(j >= 0 && !taken[j]);
    if (i >= 0 && deg[i] == 1)
      steps.emplace_back(i, j), used[i] = 1;
    else
      freecols.push_back(j);
    taken[j] = 1;
    for (int t : col[j])
      bins[--deg[t]].push_back(t);
  }
  for (int i = 0; i < n; ++i)
    if (!used[i])
      rest.push_back(i);
  int s = freecols.size();
  assert(s == (int)rest.size());
  auto C = mzd_init(n, s), H = mzd_init(s, s);
  for (int i = 0; i < s; ++i)
    mzd_write_bit(C, freecols[i], i, 1);
  for (auto [i, u] : steps)
    for (int j : a[i])
      if (j != u)
        mzd_row_add(C, j, u);
  auto add = [](mzd_t *Y, int i, mzd_t *Z, int j) {
    assert(Y->width == Z->width);
    for (int k = 0; k < Y->width; ++k)
      mzd_row(Y, i)[k] ^= mzd_row(Z, j)[k];
  };
  for (int i = 0; i < s; ++i)
    for (int j : a[rest[i]])
      add(H, i, C, j);
  mzd_free(C);
  auto P = mzp_init(s), Q = mzp_init(s);
  int r = mzd_pluq(H, P, Q, 0), c = s - r;
  assert(c > 0);
  cerr << "deferred " << s << " nullity " << c << endl;
  auto T = mzd_init_window(H, 0, 0, r, r);
  int d = 0;
  auto X = mzd_init(n, 1);
  for (;;) {
    // Solve A y = X z. First get constraints on z, then
    // reserve c free columns for ker A and substitute.
    auto F = mzd_copy(nullptr, X);
    for (auto [i, u] : steps)
      for (int j : col[u])
        if (i != j)
          mzd_row_add(F, i, j);
    auto B = mzd_init(s, max(1, d));
    for (int i = 0; i < s; ++i)
      add(B, i, F, rest[i]);
    mzd_free(F);
    mzd_apply_p_left(B, P);
    auto b = mzd_init_window(B, 0, 0, r, max(1, d));
    mzd_trsm_lower_left(T, b, 0);
    auto low = mzd_init_window(H, r, 0, s, r);
    auto rel = mzd_submatrix(nullptr, B, r, 0, s, max(1, d));
    mzd_addmul(rel, low, b, 0);
    mzd_free_window(low);
    mzd_t *K = d ? mzd_kernel_left_pluq(rel, 0) : nullptr;
    mzd_free(rel);
    int D = c + (K ? K->ncols : 0);
    cerr << " " << D << flush;
    assert(D >= d && D < 5000);
    if (D == d)
      break;
    auto L = mzd_init(max(1, d), D);
    if (K) {
      for (int i = 0; i < d; ++i)
        for (int j = 0; j < K->ncols; ++j)
          mzd_write_bit(L, i, j + c, mzd_read_bit(K, i, j));
      mzd_free(K);
    }
    auto Z = mzd_mul(nullptr, X, L, 0);
    auto R = mzd_mul(nullptr, B, L, 0);
    mzd_free_window(b);
    mzd_free(B);
    mzd_free(L);
    mzd_free(X);
    for (int i = 0; i < r; ++i)
      for (int j = r; j < s; ++j)
        if (mzd_read_bit(H, i, j))
          mzd_write_bit(R, i, j - r, 1);
    for (int j = r; j < s; ++j) {
      mzd_row_clear_offset(R, j, 0);
      mzd_write_bit(R, j, j - r, 1);
    }
    auto upper = mzd_init_window(R, 0, 0, r, D);
    mzd_trsm_upper_left(T, upper, 0);
    mzd_free_window(upper);
    mzd_apply_p_left_trans(R, Q);
    X = mzd_init(n, D);
    for (int i = 0; i < s; ++i)
      add(X, freecols[i], R, i);
    mzd_free(R);
    for (auto [i, u] : steps) {
      add(X, u, Z, i);
      for (int j : a[i])
        if (j != u)
          add(X, u, X, j);
    }
    for (int i = 0; i < n; ++i)
      for (int j : a[i])
        add(Z, i, X, j);
    assert(mzd_is_zero(Z));
    mzd_free(Z);
    auto test = mzd_copy(nullptr, X);
    assert(mzd_echelonize(test, 0) == D);
    mzd_free(test);
    d = D;
  }
  cerr << endl;
  cout.write((char *)&d, sizeof d);
  for (int i = 0; i < n; ++i)
    cout.write((char *)mzd_row(X, i), X->width * 8);
}
