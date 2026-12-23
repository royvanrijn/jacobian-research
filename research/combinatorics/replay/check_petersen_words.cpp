// Second enumeration of the two order-52 graphs. C++20 with assertions.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using Set=uint64_t;
Set one(int v) { return Set(1)<<v; }
int card(Set s) { return popcount(s); }
int least(Set s) { return countr_zero(s); }
using Counts=array<int,9>;

struct Audit {
    Set adj[52]{};
    Counts regions{}, partitions{};
    set<vector<Set>> survivors;
    void edge(int x,int y) { adj[x]|=one(y); adj[y]|=one(x); }
    // Describe each half directly as a path with three spokes to a pentagon.
    Audit(int mask) {
        for(int i=0;i<3;i++) {
            int v=17*i, w=17*((i+1)%3);
            for(int a:{v,v+8}) {
                int pent[]={3,5,7,4,6};
                for(int j=0;j<5;j++) edge(a+pent[j],a+pent[(j+1)%5]);
                edge(a,a+1);edge(a+1,a+2);
                for(int j=0;j<3;j++) edge(a+j,a+5+j);
            }
            edge(v+4,v+10);edge(v+3,v+16);edge(v+16,v+8);edge(v+16,51);
            int k=(mask>>i)&1;
            edge(v,w+2+10*k); edge(v+11,w+12-10*k);
        }
        for(int i=0;i<52;i++) {
            assert(card(adj[i])==3);
        }
    }

    Set flood(Set allowed) const {
        Set f=one(least(allowed)), old=0;
        while(f!=old) {
            Set todo=f^old; old=f;
            for(;todo;todo&=todo-1) f|=adj[least(todo)]&allowed;
        }
        return f;
    }

    Set region, cell[8]{}, near[8]{};
    int target, seq[24], exits[8]{};
    // At a leaf test odd crossing counts, exactly three labels and isolates.
    void leaf() {
        bool ok=true;
        for(int i=0;i<target;i++) {
            int degree=exits[i];
            Set f=cell[i];
            auto inspect=[&](Set others){
                Set rest=0;
                for(Set x=f;x;x&=x-1)
                    if(!(adj[least(x)]&others)) rest|=x&-x;
                for(Set x=rest;x;x&=x-1)
                    if(!(adj[least(x)]&rest)) ok=false;
            };
            for(Set x=near[i]&~region;x;x&=x-1) inspect(x&-x);
            for(int j=0;j<target;j++) if(i!=j && (near[i]&cell[j])) {
                if(card(near[i]&cell[j])%2==0) return;
                degree++;
                inspect(cell[j]);
            }
            if(degree!=3) return;
        }
        partitions[target]++;
        if(ok) {
            vector<Set> v(cell,cell+target);
            sort(v.begin(),v.end());
            assert(survivors.insert(v).second);
        }
    }

    // Restricted growth words in a fixed order of the region.
    // need = sum over all target cells, including unopened cells, of
    // additions needed to reach the next permitted size (odd and >= 3).
    void assign(int pos,int used,int need) {
        if(pos==card(region)) { if(!need) leaf();return; }
        int v=seq[pos];
        Set b=one(v);
        for(int i=0;i<min(used+1,target);i++) {
            int n=card(cell[i]);
            int delta=(n<3 || n%2==0) ? -1 : 1;
            if(need+delta>card(region)-pos-1) continue;
            if((near[i]&adj[v]) & ~(cell[i]|b)) {
                // A common neighbour outside this cell must eventually join it.
                Set forced=(near[i]&adj[v]) & ~(cell[i]|b);
                if(forced & ~future[pos]) continue;
            }
            Set save=near[i];
            cell[i]|=b;
            near[i]=(near[i]|adj[v])&~cell[i];
            exits[i]+=card(adj[v]&~region);
            int labels=exits[i];
            bool ok=true;
            int k=max(i+1,used);
            for(int j=0;j<k;j++) if(i!=j && (near[i]&cell[j])) {
                labels++;
                if((save&adj[v]&cell[j]) || card(adj[v]&cell[j])>1) ok=false;
                if(!(save&cell[j])) {
                    int d=exits[j];
                    for(int t=0;t<k;t++) if(near[j]&cell[t]) d++;
                    if(d>3) ok=false;
                }
            }
            if(ok && labels<=3 && (target==1 || exits[i]<3))
                assign(pos+1,k,need+delta);
            exits[i]-=card(adj[v]&~region);
            cell[i]^=b;near[i]=save;
        }
    }
    Set future[24]{};
    void visit(Set f,int cut) {
        int n=card(f);
        if(n<3 || cut>n/3+2 || flood(f)!=f) return;
        region=f;
        Set rest=f;
        for(int j=0;j<n;j++) {
            // Expose many already known neighbours early.
            int v=-1,score=-1;
            for(Set t=rest;t;t&=t-1) {
                int x=least(t),s=4*card(adj[x]&(f^rest))+card(adj[x]&~f);
                if(s>score) {v=x;score=s;}
            }
            seq[j]=v;
            rest^=one(v);future[j]=rest;
        }
        for(target=1;target<=8;target++) if(3*target<=n && n<=target+16 &&
            (n-target)%2==0 && cut<=target+2) {
            regions[target]++;
            assign(0,0,3*target);
        }
    }

    // Decide membership in numerical order, including disconnected prefixes.
    // Charge edges only when the larger endpoint is decided.
    void scan(int j,Set f,int cut) {
        if(cut>10 || card(f)>24) return;
        Set earlier=one(j)-1;
        if(j==52) {
            if(f) visit(f,cut);
            return;
        }
        if(f) {
            Set component=flood(f);
            Set touches=0;
            for(Set t=component;t;t&=t-1) touches|=adj[least(t)];
            if(!(touches&~earlier)) {
                if(component==f) visit(f,cut);
                return;
            }
        }
        scan(j+1,f,cut+card(adj[j]&f));
        scan(j+1,f|one(j),cut+card(adj[j]&earlier&~f));
    }
};
int main(){
    for(int mask=0;mask<8;mask++){
        Audit a(mask);
        a.scan(0,0,0);
        const Counts even{0,0,6,27,48,291,930,3136,7586};
        const Counts odd{0,0,6,27,48,279,744,2298,5712};
        const Counts pre{0,0,24,36,144,0,0,0,0};
        assert(a.regions==((popcount(unsigned(mask))%2)?odd:even));
        assert(a.partitions==pre);
        set<vector<Set>> expected;
        for(int i:{0,17,34}) {
            Set x=one(i)|one(i+1)|one(i+2);
            Set y=one(i+11)|one(i+12)|one(i+14);
            Set z=((one(17)-1)<<i)^x^y;
            expected.insert({x,y,z});
        }
        assert(a.survivors==expected);
        cout<<mask<<" regions";
        for(int x:a.regions) cout<<" "<<x;
        cout<<" partitions";
        for(int x:a.partitions) cout<<" "<<x;
        cout<<" isolated test survivors "<<a.survivors.size()<<endl;
    }
}
