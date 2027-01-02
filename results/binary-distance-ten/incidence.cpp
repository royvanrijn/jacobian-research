// Incidence lemma for size 81. C++20. No input files.
// A static ordering of pair orbits, with an ordinary degree test.
// OpenMP is optional. A failed test terminates the program.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using List = vector<int>;
using Word = uint32_t;
using Bits = uint64_t;
void test(bool ok) {
    if (!ok) { cerr<<"incidence test failed\n"; abort(); }
}

// A set of labels on {0,...,b-1}. A nonzero defect is a missing
// pair or a triple point, while zero denotes an unused point.
vector<List> cases(int b) {
    if (b==4) return {{}};
    if (b==5) return {{0,0},{0,3},{0,7},{3,5},{3,12},{3,13},{3,28},{7,25}};
    return {{0},{3},{7}};
}
List labels(int b,const List& defects) {
    List pts;
    for (int d : defects) if (d==0 || popcount(Word(d))==3) pts.push_back(d);
    for (int i=0;i<b;++i) for (int j=i+1;j<b;++j) {
        int p=(1<<i)|(1<<j);
        bool ordinary=true;
        for (int d : defects) if ((d&p)==p) ordinary=false;
        if (ordinary) pts.push_back(p);
    }
    for (int i=0;i<b;++i) {
        int left=6;
        for (int v : pts) left-=(v>>i)&1;
        test(left>=0);
        pts.insert(pts.end(),left,1<<i);
    }
    if (b==4) pts.insert(pts.end(),4,16);
    test(pts.size()==22);
    sort(pts.begin(),pts.end());
    return pts;
}

struct Union {
    List rep;
    explicit Union(int n):rep(n) { iota(rep.begin(),rep.end(),0); }
    int find(int a) {
        while (a!=rep[a]) {rep[a]=rep[rep[a]]; a=rep[a];}
        return a;
    }
    void merge(int a,int b) {
        a=find(a); b=find(b);
        rep[max(a,b)]=min(a,b);
    }
};

struct Graph {
    int b, n, limit;
    vector<Word> words, tens;
    List loss, gain;
    // Edge entries are twice the orbit representative, plus the mark.
    // Incompatible pairs (including loops) have entry -1.
    vector<List> edge;
    List roots;
    void subsets(const List& pts,List& count,int left,int start,Word x,bool ten) {
        if (left==0) {
            int misses=0;
            for (int i=0;i<int(count.size());++i)
                misses+=count[i]<(ten?3:(i==b?1:2));
            if (ten) { if (!misses) tens.push_back(x); return; }
            if (b<7 && misses>(b==6)) return;
            words.push_back(x);
            loss.push_back(misses);
            gain.push_back(b==6 ? 4-3*misses : 1);
            return;
        }
        for (int k=start;k<=22-left;++k) {
            bool ok=true;
            for (int i=0;i<int(count.size());++i) {
                count[i]+=(pts[k]>>i)&1;
                if (count[i]>(ten?3:(i==b?1:2))) ok=false;
            }
            if (ok) subsets(pts,count,left-1,k+1,x|(1u<<k),ten);
            for (int i=0;i<int(count.size());++i) count[i]-=(pts[k]>>i)&1;
        }
    }

    Graph(int blocks,const List& defects):b(blocks),limit(b==4?9:b==5?13:41) {
        auto pts=labels(b,defects);
        List count(b+(b==4));
        subsets(pts,count,8,0,0,false);
        if (b==7) subsets(pts,count,10,0,0,true);
        n=int(words.size());
        test(n>0 && n<=3000);
        map<Word,int> index;
        for (int i=0;i<n;++i) test(index.emplace(words[i],i).second);
        Union sets(n*n);
        auto join=[&](List p) {
            List act;
            for (Word x : words) {
                Word w=0;
                for (;x;x&=x-1) w|=1u<<p[countr_zero(x)];
                act.push_back(index.at(w));
            }
            for (int i=0;i<n;++i) for (int j=i+1;j<n;++j)
                sets.merge(i*n+j,min(act[i],act[j])*n+max(act[i],act[j]));
        };
        List id(22);
        iota(id.begin(),id.end(),0);
        for (int k=1;k<22;++k) if (pts[k]==pts[k-1]) {
            auto p=id; swap(p[k],p[k-1]); join(p);
        }
        for (int i=0;i<b;++i) for (int j=i+1;j<b;++j) {
            List moved=pts, p=id;
            for (int& v : moved)
                if (((v>>i)^(v>>j))&1) v^=(1<<i)|(1<<j);
            stable_sort(p.begin(),p.end(),[&](int a,int c){return moved[a]<moved[c];});
            sort(moved.begin(),moved.end());
            if (moved==pts) join(p);
        }
        edge.assign(n,List(n,-1));
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            int w=popcount(words[i]&words[j]);
            if (w>3 || (b<7 && w==2 && min(gain[i],gain[j])==1)) continue;
            int k=sets.find(i*n+j);
            edge[i][j]=edge[j][i]=2*k+(w==2);
            if (k==i*n+j) roots.push_back(k);
        }
        test(!roots.empty());
    }
};

struct Branch {
    const Graph& g;
    struct Item { int x; Bits marks; };
    struct Ten { Word mask; int value; };
    array<vector<Item>,44> pool;
    int chosen[44]{}, degree[44]{}, cut=0;
    uint64_t calls=0;
    explicit Branch(const Graph& graph):g(graph) {}

    // Branch on the last tight ten-set, allowing the empty family.
    static void test_tens(const vector<Ten>& T,int budget) {
        test(budget>=0);
        for (int i=int(T.size())-1;i>=0;--i) {
            vector<Ten> next;
            int upper=T[i].value;
            for (int j=0;j<i;++j) if (popcount(T[i].mask^T[j].mask)>=10) {
                next.push_back(T[j]);
                upper+=T[j].value;
            }
            if (upper>budget) test_tens(next,budget-T[i].value);
        }
    }
    void seven(int n,int marks) const {
        test(n<=9 && (n!=8 || marks>=2) && (n!=9 || marks>=9));
        if (n<7) return;
        int budget=2*marks+(n==7 ? 12 : n==8 ? 3 : -12);
        for (int i=0;i<n;++i) budget+=6*g.loss[chosen[i]];
        if (budget>=30) return; // at most ten tight sets of value <= 3
        vector<Ten> T;
        for (Word v : g.tens) {
            int value=3;
            for (int i=0;i<n;++i) {
                int d=popcount(v^g.words[chosen[i]]);
                if (d<10) {value=0; break;}
                value-=d==12;
            }
            if (value>0) T.push_back({v,value});
        }
        test_tens(T,budget);
    }
    // For b=7 the score counts marks. Otherwise it counts net gain.
    void visit(int n,int score,int potential) {
        ++calls;
        if (g.b==7) seven(n,score);
        else test(score<=g.limit && score>=n);
        auto& next=pool[n+1];
        const auto& now=pool[n];
        for (int i=0;i<int(now.size());++i) {
            if (g.b==7 ? n+int(now.size())-i<7 : score+potential<=g.limit) break;
            auto [x,f]=now[i];
            int hits=popcount(f);
            chosen[n]=x;
            Bits full=0;
            if (g.b==6) {
                degree[n]=hits;
                if (hits==3) full=Bits(1)<<n;
                for (int z=0;z<n;++z) {
                    degree[z]+=(f>>z)&1;
                    if (degree[z]==3) full|=Bits(1)<<z;
                }
            }
            int gain=g.gain[x]-hits, upper=0;
            potential-=gain;
            next.clear();
            const auto& row=g.edge[x];
            for (int j=i+1;j<int(now.size());++j) {
                auto w=now[j];
                int e=row[w.x];
                if (e<cut) continue;
                w.marks|=Bits(e&1)<<n;
                if (g.b==6 && ((w.marks&full) || popcount(w.marks)>3)) continue;
                next.push_back(w);
                upper+=g.gain[w.x]-popcount(w.marks);
            }
            if (g.b==7) visit(n+1,score+hits,0);
            else if (score+gain+upper>g.limit) visit(n+1,score+gain,upper);
            if (g.b==6) for (int z=0;z<n;++z) degree[z]-=(f>>z)&1;
        }
    }
    void start(int key) {
        cut=2*key;
        int a=chosen[0]=key/g.n,b=chosen[1]=key%g.n;
        int hit=g.edge[a][b]&1;
        degree[0]=degree[1]=hit;
        int total=0;
        auto& p=pool[2];
        p.clear();
        for (int v=0;v<g.n;++v) {
            int i=g.edge[a][v],j=g.edge[b][v];
            if (min(i,j)<cut) continue;
            Bits mask=(i&1)+2*(j&1);
            p.push_back({v,mask});
            total+=g.gain[v]-popcount(mask);
        }
        if (g.b==6) sort(p.begin(),p.end(),[&](Item x,Item y){
            return g.gain[x.x]>g.gain[y.x];
        });
        visit(2,g.b==7 ? hit : g.gain[a]+g.gain[b]-hit,total);
    }
};
int main() {
    for (int b : {7,4,5,6}) for (const auto& pattern : cases(b)) {
        Graph g(b,pattern);
        uint64_t visits=0;
        #pragma omp parallel reduction(+:visits)
        {
            Branch search(g);
            #pragma omp for schedule(dynamic)
            for (int i=0;i<int(g.roots.size());++i) search.start(g.roots[i]);
            visits+=search.calls;
        }
        cout<<"b="<<b<<" defects";
        for (int d : pattern) cout<<" "<<d;
        cout<<" vertices "<<g.n<<" tight "<<g.tens.size()<<" anchors "<<g.roots.size()
            <<" calls "<<visits<<endl;
    }
}
