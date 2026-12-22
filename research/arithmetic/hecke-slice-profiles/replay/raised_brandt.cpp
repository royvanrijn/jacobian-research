// Backend for check_raised_brandt.py. Input is a verified list of 703 Hom lattices.
// Right ideal classes for B of discriminant 431 with a line at q.
#include <bits/stdc++.h>
using namespace std;
#ifdef NDEBUG
#error Assertions are required
#endif
using Z = long long;
using V = vector<int>;
using Rows = vector<V>;
const int h = 37;
int q, n;
V invs;
int mod(Z a) { return (a % q + q) % q; }
int point(int u, int v) { return v ? Z(u) * invs[v] % q : q; }
struct Map {
  int j, a, b, c, d;
  int operator()(int x) const {
    int u = x == q ? 1 : x, v = x != q;
    return j * (q + 1) + point((Z(a) * u + b * v) % q, (Z(c) * u + d * v) % q);
  }
};
int S, T; // j maps to [S,T;T,-S]
map<int, array<vector<Map>, h>> ops;
V dual;
void add(int i, int j, int ell, Z u, Z v, Z w, Z t) {
  Map A{j, mod(u + w * S - t * T), mod(-v + w * T + t * S), mod(v + w * T + t * S),
        mod(u - w * S + t * T)};
  if (ell == q) {
    assert(mod(Z(A.a) * A.d - Z(A.b) * A.c) == 0 && (A.a | A.b | A.c | A.d));
    int x = (A.a | A.b) ? point(mod(-A.b), A.a) : point(mod(-A.d), A.c);
    int y = (A.a | A.c) ? point(A.a, A.c) : point(A.b, A.d);
    // Reverse the q-edge. The kernel is the source line and the image is the target line.
    int &val = dual[i * (q + 1) + x];
    if (val == -1)
      val = j * (q + 1) + y;
    return;
  }
  assert(mod(Z(A.a) * A.d - Z(A.b) * A.c));
  ops[ell][i].push_back(A);
}
int root(Z v) {
  assert(v >= 0);
  Z b = sqrt(double(v));
  while (b * b > v)
    --b;
  while ((b + 1) * (b + 1) <= v)
    ++b;
  return b;
}
struct Lattice {
  int i, j, p, r;
  Z H[4][4], B[4][4];
  Z minor3(int k) {
    int a = (k + 1) % 4, b = (k + 2) % 4, c = (k + 3) % 4;
    return H[a][a] * (H[b][b] * H[c][c] - H[b][c] * H[b][c]) +
           2 * H[a][b] * H[b][c] * H[c][a] - H[b][b] * H[a][c] * H[a][c] -
           H[c][c] * H[a][b] * H[a][b];
  }
  void shell(int ell) {
    // H[x]=2 ell. Bound each coordinate using (H^{-1})_ii.
    Z M[4][4], bound[4];
    for (int k = 1; k < 4; k++) {
      bound[k] = root(2 * ell * minor3(k) / (431 * 431));
      for (int l = 1; l < 4; l++)
        M[k][l] = H[0][0] * H[k][l] - H[0][k] * H[0][l];
    }
    for (Z a = -bound[1]; a <= bound[1]; a++)
      for (Z b = -bound[2]; b <= bound[2]; b++) {
        Z R = 2 * ell * H[0][0] - M[1][1] * a * a - M[2][2] * b * b - 2 * M[1][2] * a * b;
        Z D = 2 * (M[1][3] * a + M[2][3] * b);
        for (Z c = -bound[3]; c <= bound[3]; c++) {
          Z F = R - c * (D + M[3][3] * c);
          if (F < 0)
            continue;
          Z z = root(F);
          if (z * z != F)
            continue;
          for (int sign : {1, -1}) {
            if (!z && sign == -1)
              continue;
            Z t = z * sign - H[0][1] * a - H[0][2] * b - H[0][3] * c;
            if (t % H[0][0])
              continue;
            Z y[4];
            for (int k = 0; k < 4; k++)
              y[k] = t / H[0][0] * B[0][k] + a * B[1][k] + b * B[2][k] + c * B[3][k];
            auto [s, u, v, w] = y;
            assert(s * s + u * u + 431 * (v * v + w * w) == 4LL * p * r * ell);
            add(i, j, ell, s, u, v, w);
            if (i != j)
              add(j, i, ell, s, -u, -v, -w);
          }
        }
      }
  }
};
V orb, rep, aut;
void generate() {
  assert(q == 991 || q == 1801 || q == 2131 || q == 8447 || q == 30253 || q == 38921);
  invs.resize(q);
  invs[1] = 1;
  for (int x = 2; x < q; x++) {
    invs[x] = mod(-Z(q / x) * invs[q % x]);
    assert(Z(x) * invs[x] % q == 1);
  }
  V sq(q, -1);
  for (int b = 0; b < q; b++)
    sq[Z(b) * b % q] = b;
  for (S = 0; (T = sq[mod(-431 - Z(S) * S)]) == -1; S++) {
  }
  n = h * (q + 1);
  dual.assign(n, -1);
  for (int i = 0; i < h; i++)
    for (int j = i; j < h; j++) {
      Lattice L;
      cin >> L.i >> L.j >> L.p >> L.r;
      assert(cin && L.i == i && L.j == j && q != L.p && q != L.r);
      for (auto &row : L.H)
        for (auto &v : row)
          cin >> v;
      for (auto &row : L.B)
        for (auto &v : row)
          cin >> v;
      assert(cin);
      if (q == 30253)
        L.shell(2);
      L.shell(3);
      L.shell(1);
      L.shell(431);
      L.shell(q);
    }
  V iso(n), wp(n);
  aut.resize(h);
  for (int i = 0; i < h; i++) {
    aut[i] = ops[1][i].size();
    assert(aut[i] == 2 || aut[i] == 4 || aut[i] == 6);
    for (int l = 0; l <= q; l++) {
      int u = i * (q + 1) + l, y = u;
      for (Map A : ops[1][i]) {
        assert(A.j == i);
        y = min(y, A(l));
      }
      iso[u] = y;
      wp[u] = ops[431][i].at(0)(l);
      assert(dual[u] != -1);
    }
  }
  orb.assign(n, -1);
  for (int k = 0; k < n; k++) {
    assert(iso[wp[wp[k]]] == iso[k] && iso[dual[dual[k]]] == iso[k]);
    assert(iso[wp[dual[k]]] == iso[dual[wp[k]]]);
    assert(iso[wp[iso[k]]] == iso[wp[k]] && iso[dual[iso[k]]] == iso[dual[k]]);
    int u = min({iso[k], iso[wp[k]], iso[dual[k]], iso[wp[dual[k]]]});
    if (u == k) {
      orb[k] = rep.size();
      rep.push_back(k);
    } else {
      assert(u < k);
      orb[k] = orb[u];
    }
  }
}

// All homomorphisms of norm ell from i to j are enumerated, including
// the full left action of Aut(j). Divide BEFORE reduction modulo 2.
Rows hecke(int ell) {
  Rows H(rep.size());
  for (int k = 0; k < n; k++) {
    map<pair<int, int>, int> counts;
    for (Map A : ops[ell][k / (q + 1)])
      counts[{A.j, orb[A(k % (q + 1))]}]++;
    V dst;
    for (auto [key, count] : counts) {
      auto [j, y] = key;
      assert(count % aut[j] == 0);
      dst.insert(dst.end(), count / aut[j], y);
    }
    assert(int(dst.size()) == ell + 1);
    sort(dst.begin(), dst.end());
    if (rep[orb[k]] == k)
      H[orb[k]] = dst;
    else
      assert(H[orb[k]] == dst);
  }
  return H;
}
#include <m4ri/m4ri.h>
using U = uint64_t;
using Vec = vector<U>;
U bit(int i) {
  assert(i < 64);
  return U(1) << i;
}
struct Solver {
  Rows A, cols;
  V freeze, extra, degree;
  vector<pair<int, int>> steps;
  int m, s, rank, c;
  mzd_t *H;
  mzp_t *P, *Q;
  Solver(Rows a) : A(a), m(a.size()) {
    // Select triangular subsystem by inactivating columns on demand.
    cols.resize(m);
    V taken(m), todo, score(m);
    vector<V> buckets(128);
    int high = 0;
    auto update = [&](int i) {
      if (degree[i] == 1)
        todo.push_back(i);
      if (degree[i] == 2)
        for (int j : A[i])
          if (!taken[j]) {
            high = max(high, ++score[j]);
            buckets.at(score[j]).push_back(j);
          }
    };
    for (int i = 0; i < m; i++) {
      degree.push_back(A[i].size());
      for (int j : A[i])
        cols[j].push_back(i);
      update(i);
      buckets[0].push_back(i);
    }
    for (int l = 0; l < m; l++) {
      int u = -1;
      while (!todo.empty()) {
        int i = todo.back();
        todo.pop_back();
        if (!degree[i])
          continue;
        for (int j : A[i])
          if (!taken[j])
            u = j;
        assert(u >= 0);
        steps.emplace_back(i, u);
        break;
      }
      if (u == -1) {
        while (u == -1) {
          while (buckets.at(high).empty())
            high--;
          u = buckets[high].back();
          buckets[high].pop_back();
          if (taken[u])
            u = -1;
        }
        freeze.push_back(u);
      }
      taken[u] = 1;
      for (int i : cols[u]) {
        --degree[i];
        update(i);
      }
    }
    V used(m);
    for (auto [i, u] : steps)
      used[i] = 1;
    for (int i = 0; i < m; i++)
      if (!used[i])
        extra.push_back(i);
    s = freeze.size();

    assert(s == int(extra.size()) && s > 0);
    // Express each pivot in deferred coordinates. H is the residual system.
    auto C = mzd_init(m, s);
    H = mzd_init(s, s);
    P = mzp_init(s);
    Q = mzp_init(s);
    for (int i = 0; i < s; i++)
      mzd_write_bit(C, freeze[i], i, 1);
    for (auto [i, u] : steps)
      for (int j : A[i])
        if (j != u)
          mzd_row_add(C, j, u);
    for (int i = 0; i < s; i++)
      for (int j : A[extra[i]]) {
        auto a = mzd_row(H, i), b = mzd_row(C, j);
        for (int t = 0; t < H->width; t++)
          a[t] ^= b[t];
      }
    mzd_free(C);
    rank = mzd_pluq(H, P, Q, 0);
    c = s - rank;

    assert(c > 0 && c < 64);
  }
  // Compute a basis of the inverse image of d independent columns.
  int lift(Vec &X, int d) {
    Vec F = X;
    for (auto [i, u] : steps)
      for (int j : cols[u])
        if (j != i)
          F[j] ^= F[i];
    // Rows of earlier pivots never contain later pivots.
    auto B = mzd_init(s, 64);
    for (int i = 0; i < s; i++)
      mzd_row(B, i)[0] = F[extra[i]];
    mzd_apply_p_left(B, P);
    auto T = mzd_init_window(H, 0, 0, rank, rank);
    auto b = mzd_init_window(B, 0, 0, rank, 64);
    mzd_trsm_lower_left(T, b, 0);
    // Independent constraints on combinations of the old columns.
    Vec rel(d);
    for (int i = rank; i < s; i++) {
      U a = mzd_row(B, i)[0];
      for (int j = 0; j < rank; j++)
        if (mzd_read_bit(H, i, j))
          a ^= mzd_row(B, j)[0];
      while (a) {
        int j = __builtin_ctzll(a);
        if (!rel[j]) {
          rel[j] = a;
          break;
        }
        a ^= rel[j];
      }
    }
    // Leading c bits are free kernel coordinates. The remaining
    // bits parametrise the combinations with a preimage.
    Vec L(d);
    int D = c;
    for (int j = d - 1; j >= 0; j--) {
      if (!rel[j])
        L[j] = bit(D++);
      else
        for (int i = j + 1; i < d; i++)
          if (rel[j] & bit(i))
            L[j] ^= L[i];
    }
    auto restrict_rhs = [&](U x) {
      U y = 0;
      while (x) {
        y ^= L[__builtin_ctzll(x)];
        x &= x - 1;
      }
      return y;
    };
    for (int i = 0; i < rank; i++) {
      U a = restrict_rhs(mzd_row(B, i)[0]);
      for (int j = rank; j < s; j++)
        if (mzd_read_bit(H, i, j))
          a ^= bit(j - rank);
      mzd_row(B, i)[0] = a;
    }
    for (int i = rank; i < s; i++)
      mzd_row(B, i)[0] = bit(i - rank);
    mzd_trsm_upper_left(T, b, 0);

    for (int i = 0; i < rank && !d; i++) {
      U x = 0;
      for (int j = i; j < s; j++)
        if (mzd_read_bit(H, i, j))
          x ^= mzd_row(B, j)[0];
      assert(x == 0);
    }
    mzd_apply_p_left_trans(B, Q);
    Vec Y(m);
    for (int i = 0; i < s; i++)
      Y[freeze[i]] = mzd_row(B, i)[0];
    for (auto [i, u] : steps) {
      U a = restrict_rhs(X[i]);
      for (int j : A[i])
        a ^= Y[j];
      Y[u] = a;
    }
    // Check every column against the original sparse equations.
    for (int i = 0; i < m; i++) {
      U a = restrict_rhs(X[i]);
      for (int j : A[i])
        a ^= Y[j];
      assert(!a);
    }
    mzd_free_window(T);
    mzd_free_window(b);
    mzd_free(B);
    // Check independence without using the pivot structure.
    Vec test(D);
    int dimension = 0;
    for (U a : Y)
      while (a) {
        int i = __builtin_ctzll(a);
        if (!test.at(i)) {
          test[i] = a;
          dimension++;
          break;
        }
        a ^= test[i];
      }
    assert(dimension == D);
    X.swap(Y);
    return D;
  }
};
// Compute the row masks of D in T_ell X = X D, including a check on
// every orbit, not just the d pivots. X stores a column basis.
void restriction(int ell, const Vec &X, int d) {
  Rows B = hecke(ell);
  Vec left(d), right(d);
  for (int i = 0; i < int(X.size()); ++i) {
    U a = X[i], b = 0;
    for (int j : B[i])
      b ^= X[j];
    while (a) {
      int j = __builtin_ctzll(a);
      if (!left.at(j)) {
        left[j] = a;
        right[j] = b;
        break;
      }
      a ^= left[j];
      b ^= right[j];
    }
    assert(a || !b);
  }
  for (int i = d - 1; i >= 0; --i) {
    assert(left[i] & bit(i));
    for (int j = i + 1; j < d; ++j)
      if (left[i] & bit(j))
        right[i] ^= right[j];
  }
  cout << ell;
  for (U b : right)
    cout << " " << b;
  cout << endl;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  q = atoi(argv[1]);
  generate();
  int m = rep.size();
  Rows M = hecke(3);
  // Reduce and add the identity.
  for (int i = 0; i < m; i++) {
    V v;
    for (int j : M[i]) {
      if (!v.empty() && v.back() == j)
        v.pop_back();
      else
        v.push_back(j);
    }
    auto it = find(v.begin(), v.end(), i);
    if (it == v.end())
      v.push_back(i);
    else
      v.erase(it);
    M[i] = v;
  }
  Solver solver(M);
  Vec X(m);
  cout << m;
  int d = 0;
  for (;;) {
    int e = solver.lift(X, d);
    cout << " " << e;
    if (e == d)
      break;
    assert(e > d);
    d = e;
  }
  cout << endl;
  if (q == 30253) {
    restriction(3, X, d);
    restriction(2, X, d);
  }
}
