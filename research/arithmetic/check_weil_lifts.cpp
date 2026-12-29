// W33–W34. Compressed pair transitions and ranks on products of block lists.
#define WEIL_LIFT_CENSUS
#include "check_weil_braids.cpp"
#include <map>
#include <string>

void census() {
    read_table();
    Layer previous, current(1);
    for (const auto &p : conjugate) current[0].loops.push_back(p);
    for (int k = 1; k <= 20; ++k) {
        Layer next = extend(previous, current, k, true);
        if (k % 2 == 0) {
            std::cout << previous.size() << ' ' << next.size() << '\n';
            for (const auto &v : previous) {
                std::map<std::pair<int,int>, int> counts;
                for (int r = 0; r < n; ++r) {
                    const auto &a = v.append[r];
                    for (int s = 0; s < n; ++s) {
                        int d = r == s ? 1 : (conjugate[r][s] == s ? 2 : 3);
                        int j = current.at(a.dest).append[a.p[s]].dest;
                        assert(j >= 0);
                        ++counts[{d,j}];
                    }
                }
                for (const auto &c : counts)
                    std::cout << c.first.first << ' ' << c.first.second << ' '
                              << c.second << ' ';
                std::cout << '\n';
            }
        }
        previous = std::move(current);
        current = std::move(next);
    }
    for (int j = 0; j < int(current.size()); ++j) {
        const Word &v = current[j].word;
        if (closure(v) != n) continue;
        std::cout << j;
        for (int s : v) std::cout << ' ' << s;
        std::cout << '\n';
    }
}

namespace ranks {
constexpr int prime = 97, limit = 240;
using Matrix = std::vector<std::vector<int>>;
int cols, inv[prime];
Matrix echelon;
std::vector<std::vector<Matrix>> blocks;
std::vector<int> pivots;
int rank() { return int(pivots.size()); }

void insert(const Matrix &m) {
    for (const auto &row : m) {
        if (rank() == cols) return;
        int a[limit];
        std::copy(row.begin(), row.end(), a);
        // Each entry increases by at most 96^2 at most 240 times.
        for (int j = 0; j < cols; ++j) {
            int f = a[j] % prime;
            if (!f) continue;
            auto &b = echelon[j];
            if (b.empty()) {
                pivots.push_back(j);
                b.resize(cols);
                for (int i = j; i < cols; ++i) b[i] = a[i]*inv[f] % prime;
                break;
            }
            for (int i = j+1; i < cols; ++i) a[i] += (prime-f)*b[i];
        }
    }
}

void visit(int i, int id) {
    if (rank() == cols) return;
    if (i == int(blocks.size())) {
        std::cout << id << ' ' << cols-rank() << ' ';
        return;
    }
    int start = rank(), digit = 0;
    for (const auto &mat : blocks[i]) {
        insert(mat);
        visit(i+1, 10*id + digit++);
        while (rank() > start) {
            echelon[pivots.back()].clear();
            pivots.pop_back();
        }
    }
}

void scan() {
    for (int i = 1; i < prime; ++i)
        for (int j = 1; j < prime; ++j)
            if (i*j % prime == 1) inv[i] = j;
    int t;
    while (std::cin >> cols >> t) {
        assert(cols > 0 && cols <= limit && t > 0 && t <= 8);
        blocks.assign(t, {});
        echelon.assign(cols, {});
        for (auto &choices : blocks) {
            int l;
            assert(std::cin >> l && l > 0 && l <= 3);
            choices.resize(l);
            for (auto &m : choices) {
                int rows;
                assert(std::cin >> rows && rows >= 0);
                m.assign(rows, std::vector<int>(cols));
                for (auto &row : m)
                    for (auto &x : row)
                        assert(std::cin >> x && x >= 0 && x < prime);
            }
        }
        visit(0,0);
        std::cout << std::endl;
    }
}
}

int main(int argc, char **argv) {
    assert(argc == 2);
    if (std::string(argv[1]) == "census") census();
    else {
        assert(std::string(argv[1]) == "ranks");
        ranks::scan();
    }
}
