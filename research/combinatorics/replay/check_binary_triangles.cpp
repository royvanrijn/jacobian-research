// Local inequalities in BINARY_MOMENTS.md. C++17, no solver or input files.
#ifdef NDEBUG
#error Run with assertions
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>

using namespace std;
using List = vector<int>;
int bits(int x) { return __builtin_popcount(x); }

// Up to two units of defect. A mask of size two is a missing pair,
// one of size three is a triple point. Unspent units are unused points.
vector<List> patterns(int b) {
    if (b == 4) return {{}};
    vector<List> result;
    set<List> seen;
    const int defect = 22 - 6*b + b*(b-1)/2;
    for (int i = 0; i < (1<<b); ++i) for (int j = i; j < (1<<b); ++j) {
        if ((i != 0)+(j != 0) > defect || bits(i & j) > 1) continue;
        List pattern;
        if (i) pattern.push_back(i);
        if (j) pattern.push_back(j);
        if (any_of(pattern.begin(), pattern.end(),
                   [](int s){return bits(s) != 2 && bits(s) != 3;})) continue;
        if (seen.count(pattern)) continue;
        result.push_back(pattern);
        List p(b);
        iota(p.begin(), p.end(), 0);
        do {
            List moved;
            for (int s : pattern) {
                int t = 0;
                for (int h = 0; h < b; ++h) if (s>>h & 1) t |= 1<<p[h];
                moved.push_back(t);
            }
            sort(moved.begin(), moved.end());
            seen.insert(moved);
        } while (next_permutation(p.begin(), p.end()));
    }
    return result;
}

List incidence(int b, const List& pattern) {
    List col;
    for (int s : pattern) if (bits(s)==3) col.push_back(s);
    for (int i=0; i<b; ++i) for (int j=0; j<i; ++j) {
        int pair = (1<<i)|(1<<j);
        if (none_of(pattern.begin(), pattern.end(),
                    [pair](int s){return (s & pair)==pair;})) col.push_back(pair);
    }
    for (int i=0; i<b; ++i) {
        int n=0;
        for (int s : col) n += (s>>i)&1;
        assert(n<=6);
        col.insert(col.end(), 6-n, 1<<i);
    }
    int unused = b==4 ? 4 : 22-6*b+b*(b-1)/2-int(pattern.size());
    assert(int(col.size())==22-unused);
    col.resize(22, b==4 ? 1<<4 : 0);
    return col;
}

// Use a subgroup only. Every move is a point permutation preserving
// the incidence family, including the distinguished four-set for b=4.
vector<List> symmetries(int b, const List& col, const List& words) {
    vector<List> moves;
    auto add = [&](List p) {
        List q;
        for (int x : words) {
            int y = 0;
            for (int j = 0; j < 22; ++j) if ((x >> j) & 1) y |= 1 << p[j];
            auto it = lower_bound(words.begin(), words.end(), y);
            assert(it != words.end() && *it == y);
            q.push_back(it - words.begin());
        }
        moves.push_back(q);
    };
    List id(22);
    iota(id.begin(), id.end(), 0);
    for (int i = 0; i < 22; ++i) for (int j = 0; j < i; ++j)
        if (col[i] == col[j]) {
            List p = id;
            swap(p[i], p[j]);
            add(p);
        }
    for (int i = 0; i < b; ++i) for (int j = 0; j < i; ++j) {
        List p;
        map<int,List> dest;
        for (int h = 0; h < 22; ++h) dest[col[h]].push_back(h);
        for (int c : col) {
            if (((c >> i) ^ (c >> j)) & 1) c ^= (1 << i) | (1 << j);
            if (dest[c].empty()) break;
            p.push_back(dest[c].back());
            dest[c].pop_back();
        }
        if (p.size() == 22) add(p);
    }
    return moves;
}

constexpr int N=3000;
int8_t edge[N][N]; // -1 unavailable, 1 marked, 0 ordinary
struct Candidate { int id; uint64_t hit; };
Candidate choices[44][N];
int value[N], chosen[44], limit;
List words, tight;
uint64_t nodes;

// b=4,5,6. The current score is the sum of values minus marked edges.
// At value 1 all marked edges have already been forbidden. At value 4
// keep marked degree <=3. The masks mean degree >=1, >=2 and >=3.
void extend(int n, int score, int len, uint64_t once, uint64_t twice, uint64_t thrice) {
    ++nodes;
    assert(score<=limit && n<=score);
    auto c=choices[n], d=choices[n+1];
    for (int i=0; i<len; ++i) {
        auto [x,hit]=c[i];
        if (score+value[x]*(len-i)<=limit) break; // nonincreasing values
        int p=__builtin_popcountll(hit);
        uint64_t three=thrice|(twice&hit)|(uint64_t(p==3)<<n);
        uint64_t two=twice|(once&hit)|(uint64_t(p>=2)<<n);
        uint64_t one=once|hit|(uint64_t(p>0)<<n);
        int next=score+value[x]-p, upper=next, count=0;
        for (int j=i+1; j<len; ++j) {
            auto [y,f]=c[j];
            int e=edge[x][y];
            if (e<0 || (f&three)) continue;
            if (e) {
                if (p==3 || __builtin_popcountll(f)==3) continue;
                f|=uint64_t(1)<<n;
            }
            d[count++]={y,f};
            upper+=value[y]-__builtin_popcountll(f);
        }
        if (upper>limit) extend(n+1,next,count,one,two,three);
    }
}

// b=7. Test a weighted clique on the compatible tight ten-sets.
// All weights here are in half units. Discarding nonpositive vertices
// can only increase the score.
void tens(const vector<pair<int,int>>& pool, int budget) {
    assert(budget>=0);
    for (size_t i=0; i<pool.size(); ++i) {
        auto [x,w]=pool[i];
        vector<pair<int,int>> left;
        int upper=w;
        for (size_t j=i+1; j<pool.size(); ++j) if (bits(x & pool[j].first)<=5) {
            left.push_back(pool[j]);
            upper+=pool[j].second;
        }
        if (upper>budget) tens(left,budget-w);
    }
}

void seven(int n, int marks, int len) {
    ++nodes;
    assert(n<=9 && (n!=8 || marks>=2) && (n!=9 || marks>=9));
    if (n>=7) {
        vector<pair<int,int>> pool;
        for (int x : tight) {
            int gain=3;
            for (int i=0; i<n; ++i) {
                int s=bits(x & words[chosen[i]]);
                if (s>4) {gain=0; break;}
                if (s==3) --gain;
            }
            if (gain>0) pool.emplace_back(x,gain);
        }
        int misses=0;
        for (int i=0; i<n; ++i) misses+=value[chosen[i]];
        tens(pool,2*marks+6*misses+(n==7 ? 12 : n==8 ? 3 : -12));
    }
    auto c=choices[n], d=choices[n+1];
    for (int i=0; i<len && n+len-i>=7; ++i) {
        int x=c[i].id, count=0;
        chosen[n]=x;
        for (int j=i+1; j<len; ++j) {
            int y=c[j].id, e=edge[x][y];
            if (e>=0) d[count++]={y,c[j].hit+unsigned(e)};
        }
        seven(n+1,marks+int(c[i].hit),count);
    }
}

void check(int b,const List& pattern) {
    List col=incidence(b,pattern), blocks(b+(b==4));
    for (int j=0; j<22; ++j) for (int i=0; i<int(blocks.size()); ++i)
        if (col[j]>>i & 1) blocks[i]|=1<<j;
    words.clear();
    tight.clear();
    for (int x=0; x<(1<<22); ++x) {
        if (b==7 && bits(x)==10 &&
            all_of(blocks.begin(),blocks.end(),[x](int s){return bits(x&s)==3;}))
            tight.push_back(x);
        if (bits(x)!=8) continue;
        int misses=0;
        for (int i=0; i<int(blocks.size()); ++i) {
            int size=bits(x&blocks[i]), cap=(i==b?1:2);
            if (size>cap) {misses=-1; break;}
            misses+=size<cap;
        }
        if (misses<0 || (b<7 && misses>(b==6))) continue;
        assert(words.size()<N);
        value[words.size()]= b==7 ? misses : b==6 ? 4-3*misses : 1;
        words.push_back(x);
    }
    int m=words.size(), anchors=0;
    assert(m>0);
    limit=b==4?9:b==5?13:41;
    auto moves=symmetries(b,col,words);
    for (int i=0; i<m; ++i) for (int j=0; j<m; ++j) {
        int s=bits(words[i]&words[j]);
        bool forbidden=s>3 || (b<7 && s==2 && min(value[i],value[j])==1);
        edge[i][j]=forbidden ? -1 : int(s==2);
    }
    nodes=0;
    // Test a representative before deleting its orbit. Every violating
    // family can be moved at its first pair orbit without losing any pair.
    for (int i=0; i<m; ++i) for (int j=i+1; j<m; ++j) {
        int e=edge[i][j];
        if (e<0) continue;
        ++anchors;
        int len=0;
        for (int h=0; h<m; ++h) {
            int x=edge[i][h], y=edge[j][h];
            if (x>=0 && y>=0) choices[2][len++]={h,unsigned(b==7?x+y:x+2*y)};
        }
        if (b==7) {
            chosen[0]=i;
            chosen[1]=j;
            seven(2,e,len);
        } else {
            sort(choices[2],choices[2]+len,
                 [](Candidate x,Candidate y){return value[x.id]>value[y.id];});
            extend(2,value[i]+value[j]-e,len,e?3:0,0,0);
        }
        vector<pair<int,int>> pending;
        auto erase=[&](int x,int y) {
            if (edge[x][y]<0) return;
            assert(edge[x][y]==e);
            edge[x][y]=edge[y][x]=-1;
            pending.emplace_back(x,y);
        };
        erase(i,j);
        while (!pending.empty()) {
            auto [x,y]=pending.back();
            pending.pop_back();
            for (const auto& p : moves) erase(p[x],p[y]);
        }
    }
    cout<<"b="<<b<<" masks="<<m<<" tight="<<tight.size()<<" anchors="<<anchors
        <<" calls="<<nodes<<endl;
}

int main() {
    for (int b : {4,5,6,7}) {
        auto cases=patterns(b);
        assert(cases.size()==(b==4 ? 1u : b==5 ? 8u : 3u));
        for (const auto& pattern : cases) check(b,pattern);
    }
}
