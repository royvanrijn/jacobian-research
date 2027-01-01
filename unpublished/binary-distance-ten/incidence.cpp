// Local lemma at length 22. C++20. No data files or external libraries.
// Orbit reduction uses only single vertices. The graph stays immutable.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Mask = unsigned;
using List = vector<int>;
void require(bool ok) {
    if (!ok) throw logic_error("failed incidence check");
}

// Each point carries its incidence label (a subset of the b blocks).
List labels(int b, int type) {
    List pts;
    for (int s = 0; s < (1<<b); ++s) {
        if (popcount(Mask(s)) != 2) continue;
        if ((type == 1 && s == 3) || (type == 2 && s < 8)) continue;
        pts.push_back(s);
    }
    if (type == 0) pts.push_back(0);
    if (type == 2) pts.push_back(7);
    for (int i = 0; i < b; ++i) {
        int left = 6;
        for (int s : pts) left -= (s >> i) & 1;
        require(left >= 0);
        pts.insert(pts.end(), left, 1<<i);
    }
    require(pts.size() == 22);
    sort(pts.begin(), pts.end());
    return pts;
}

// Enumerate 8-subsets directly, with partial intersection counts.
void generate(const List& pts, List& counts, vector<Mask>& words,
              int start=0, int left=8, Mask word=0) {
    if (!left) {
        if (counts.size() == 7 || *min_element(counts.begin(),counts.end()) == 2)
            words.push_back(word);
        return;
    }
    for (int i=start; i<=22-left; ++i) {
        int mark = pts[i];
        for (unsigned j=0; j<counts.size(); ++j) counts[j] += (mark>>j)&1;
        if (*max_element(counts.begin(),counts.end()) <= 2)
            generate(pts,counts,words,i+1,left-1,word|(1u<<i));
        for (unsigned j=0; j<counts.size(); ++j) counts[j] -= (mark>>j)&1;
    }
}

// Two vertices are equivalent iff their multisets of eight labels agree
// under a block permutation preserving the full multiset of 22 labels.
// Equal labels can be matched separately inside and outside the vertex.
vector<List> classes(int b, const List& pts, const vector<Mask>& words) {
    vector<List> group;
    List perm(b);
    iota(perm.begin(),perm.end(),0);
    do {
        List action(1<<b), trial;
        for (int s=0; s<(1<<b); ++s)
            for (int j=0; j<b; ++j) if ((s>>j)&1) action[s] |= 1<<perm[j];
        for (int c : pts) trial.push_back(action[c]);
        sort(trial.begin(),trial.end());
        if (trial == pts) group.push_back(action);
    } while (next_permutation(perm.begin(),perm.end()));
    require(!group.empty());
    map<List,List> buckets;
    for (int v=0; v<int(words.size()); ++v) {
        List key{1<<b};
        for (const auto& action : group) {
            List t;
            for (int i=0; i<22; ++i)
                if ((words[v]>>i)&1) t.push_back(action[pts[i]]);
            sort(t.begin(),t.end());
            key = min(key,t);
        }
        buckets[key].push_back(v);
    }
    vector<List> result;
    for (const auto& [key,vs] : buckets) result.push_back(vs);
    sort(result.begin(),result.end(),[](auto& x, auto& y) {
        return x.size()!=y.size() ? x.size()<y.size() : x.front()<y.front();
    });
    return result;
}

struct Search {
    // At depth n, each candidate records a mask of the selected vertices
    // it meets in two points. Recompute saturated vertices by updating
    // ordinary degrees on entry to a branch and restoring them on return.
    struct Vertex { int id; Mask hits; };
    vector<vector<signed char>> graph;
    array<vector<Vertex>,17> pool;
    int degree[17]{};
    bool six;
    unsigned long long visits=0;
    int best=0, low8=100, low9=100;

    void visit(int n, int j) {
        ++visits;
        if (six) {
            best=max(best,3*n-j);
            require(best<=30 && n<=15);
        } else {
            best=max(best,n);
            if (n==8) low8=min(low8,j);
            if (n==9) low9=min(low9,j);
            require(n<=9 && low8>=2 && low9>=9);
        }
        auto& next=pool[n+1];
        const auto& now=pool[n];
        int left=int(now.size());
        for (auto v : now) {
            if (six ? 3*(n+left)-j<=30 : n+left<8) break;
            --left;
            int marks=popcount(v.hits);
            Mask full=0;
            if (six) {
                degree[n]=marks;
                for (int i=0; i<n; ++i) degree[i] += (v.hits>>i)&1;
                for (int i=0; i<=n; ++i) if (degree[i]==2) full |= 1u<<i;
            }
            next.clear();
            int potential=3*(n+1)-j-marks;
            for (auto it=now.end()-left; it!=now.end(); ++it) {
                auto w=*it;
                int edge=graph[v.id][w.id];
                if (edge<0) continue;
                w.hits |= Mask(edge)<<n;
                if (six && ((w.hits&full) || popcount(w.hits)>2)) continue;
                next.push_back(w);
                potential += 3-popcount(w.hits);
            }
            if (!six || potential>30) visit(n+1,j+marks);
            if (six)
                for (int i=0; i<n; ++i) degree[i] -= (v.hits>>i)&1;
        }
    }

    void run(int b,int type,int expected) {
        List pts=labels(b,type), counts(b);
        vector<Mask> words;
        generate(pts,counts,words);
        int size=int(words.size());
        require(size==expected);
        auto orbits=classes(b,pts,words);
        six=(b==6);
        for (Mask x : words) {
            vector<signed char> row;
            for (Mask y : words) {
                int d=popcount(x^y);
                row.push_back(d<10 ? -1 : int(d==12));
            }
            graph.push_back(row);
        }
        // Choose a member of the last orbit met by the clique. Include
        // all its other members and all earlier orbits as possible partners.
        List available;
        for (const List& orbit : orbits) {
            available.insert(available.end(),orbit.begin(),orbit.end());
            int root=orbit.front();
            pool[1].clear();
            for (int v : available) if (graph[root][v]>=0)
                pool[1].push_back({v,Mask(graph[root][v])});
            visit(1,0);
        }
        require(int(available.size())==size);
        cout<<b<<" "<<type<<"  vertices "<<size<<"  orbits "<<orbits.size()
            <<"  visits "<<visits<<endl;
    }
};

int main() {
    int sizes[2][3]={{735,781,807},{465,155,591}};
    for (int b : {7,6}) for (int t=0; t<3; ++t)
        Search{}.run(b,t,sizes[b-6][t]);
}
