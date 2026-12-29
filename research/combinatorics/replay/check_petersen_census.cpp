// Verify positive Petersen-colouring witnesses on the House of Graphs weak snarks.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

using Triple = array<int,3>;
struct Petersen {
    int count[10]{},third[16][16]{};
    Triple star[10]{};
    int choices[16][4][2]{}, masks[10]{};
    Petersen() {
        int e=0;
        auto edge=[&](int a,int b) {
            ++e;
            for(int x:{a,b}) {
                star[x][count[x]++]=e;
                masks[x]|=1<<e;
            }
        };
        for(int i=0;i<5;i++) {
            edge(i,(i+1)%5);
            edge(i,i+5);
            edge(i+5,(i+2)%5+5);
        }
        int k[16]{};
        for(auto s:star) do {
            auto [a,b,c]=s;
            third[a][b]=c;
            int j=k[a]++;
            choices[a][j][0]=b;
            choices[a][j][1]=c;
        } while(next_permutation(s.begin(),s.end()));
        for(int i=1;i<=15;i++) assert(k[i]==4);
    }
} const P;

struct Instance {
    struct Step {int a,b,c,known;};
    Step plan[35];
    Triple inc[34];
    int label[51]{}, n;
    // Visit vertices in connected order, preferring those with more known labels.
    void parse(const string& s,int order) {
        n=order;
        int bits=n*(n-1)/2;
        assert(int(s.size())==1+(bits+5)/6 && s[0]-63==n);
        int deg[34]{},m=0,t=0;
        uint64_t adj[34]{};
        for(int j=1;j<n;j++) for(int i=0;i<j;i++,t++) {
            int byte=s[1+t/6]-63;
            assert(byte>=0 && byte<64);
            if(byte & (32>>(t%6))) {
                assert(deg[i]<3 && deg[j]<3);
                inc[i][deg[i]++]=inc[j][deg[j]++]=m++;
                adj[i]|=1ULL<<j;
                adj[j]|=1ULL<<i;
            }
        }
        assert(m==3*n/2);
        int padding=(6-bits%6)%6;
        assert(((s.back()-63) & ((1<<padding)-1))==0);
        uint64_t seen=0,front=1,used=0;
        for(int p=0;p<n;p++) {
            int best=-1,v=-1;
            for(auto f=front;f;f&=f-1) {
                int w=countr_zero(f),k=popcount(adj[w]&seen);
                if(k>best) { best=k;v=w; if(k==3) break; }
            }
            if (best==1 && popcount(front)>1) {
                // Prefer frontier vertices joined to another by one or two steps.
                for (auto f=front; f; f&=f-1) {
                    int w=countr_zero(f);
                    if (adj[w]&front) {v=w; break;}
                    for (auto a=adj[w]&~seen;a;a&=a-1)
                        if (adj[countr_zero(a)]&front&~(1ULL<<w)) v=w;
                }
            }
            assert(v>=0);
            seen|=1ULL<<v;
            front=(front|adj[v])&~seen;
            Triple q;
            int lo=0,hi=2;
            for(int e:inc[v]) {
                if((used>>e)&1) q[lo++]=e;
                else q[hi--]=e;
                used|=1ULL<<e;
            }
            plan[p]={q[0],q[1],q[2],lo};
        }
        plan[n]={0,0,0,0};
    }
    // The plan places known edges first. Force the third label where
    // possible, branching on four ordered pairs at one known edge.
    bool solve(const Step* step) {
        while(step->known>=2) {
            auto [a,b,c,k]=*step++;
            int z=P.third[label[a]][label[b]];
            if(!z || (k==3 && label[c]!=z)) return false;
            label[c]=z;
        }
        if(!step->known) return true;
        for(auto pair:P.choices[label[step->a]]) {
            label[step->b]=pair[0];
            label[step->c]=pair[1];
            if(solve(step+1)) return true;
        }
        return false;
    }
    // Check directly against the ten stars, independently of plan and choices.
    bool verify() const {
        for(int i=0;i<n;i++) {
            int mask=0;
            for(int e:inc[i]) mask|=1<<label[e];
            if(find(begin(P.masks),end(P.masks),mask)==end(P.masks)) return false;
        }
        return true;
    }
    bool check() {
        for(int i=0;i<3;i++) label[inc[0][i]]=P.star[0][i];
        return solve(plan+1) && verify();
    }
};

int main(int argc,char** argv){
    assert(argc==4);
    int order=stoi(argv[1]);
    assert(order>=4 && order<=34 && order%2==0);
    ifstream in(argv[2]);
    assert(in);
    int total=0;
    vector<string> batch(16384);
    while(in) {
        int k=0;
        while(k<int(batch.size()) && getline(in,batch[k])) ++k;
        #pragma omp parallel for schedule(dynamic,32)
        for(int i=0;i<k;i++) {
            Instance g;
            g.parse(batch[i],order);
            assert(g.check());
            g.label[0]=0;
            assert(!g.verify());
        }
        total+=k;
    }
    assert(in.eof() && total==stoi(argv[3]));
    cout<<order<<" "<<total<<" verified"<<endl;
}
