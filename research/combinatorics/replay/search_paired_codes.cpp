// Simultaneous construction searches. Positive solutions only.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
using namespace std;
using Words = array<unsigned,128>;
uint32_t state;
uint32_t draw(int n) {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return (uint64_t(state)*n) >> 32;
}
int cost(int d) { return d>=10 ? 0 : d>=8 ? 1 : d>=6 ? 9 : 60; }
int penalty(unsigned x, unsigned y) { return cost(__builtin_popcount(x^y)); }
int score(const Words& w, int n) {
    int s = 0;
    for (int i=1;i<n;i++) for (int j=0;j<i;j++) s+=penalty(w[i],w[j]);
    return s;
}
unsigned pairMask(int n) {
    unsigned i=draw(n),j=draw(n-1);
    return (1u<<i)|(1u<<(j+(j>=i)));
}
int bit(int x) { return __builtin_parity(x); }
void search(int split) {
    bool quad=split==64;
    int n=quad ? 128 : 65, steps=quad ? 150000 : 600000;
    state=22010000+split;
    Words best{};
    int record=1000000;
    for(int trial=0;trial<12 && record;trial++){
        Words w{};
        // Last coordinate marks class. All words have even parity.
        for(int i=0;i<n;i++)w[i]=unsigned(i>=split)*((1u<<(quad?22:21))|1u);
        if(!quad) for(int i=0;i<n;i++){
            int u=draw(1<<20);
            w[i]^=(u<<1)|bit(u);
        }
        // At length 23, a move adds the same polynomial to two outputs.
        // Its restrictions to the two classes differ by an affine form.
        auto mutate=[&](Words& x){
            unsigned mask=pairMask(22);
            int a=1+draw(127), b=1+draw(127);
            switch(draw(5)){
                case 0: a=64;break;
                case 1: a=b;break;
                case 2: a=1<<draw(7);b=1<<draw(7);break;
                default:break;
            }
            for(int i=1;i<n;i++) if(bit(a&i)&&bit(b&i))x[i]^=mask;
        };
        if(quad)for(int i=0;i<60;i++)mutate(w);
        int s=score(w,n);
        for(int step=0;step<steps && record;step++){
            double temp=(quad?55.0:1.55)*exp(-4.4*step/steps);
            Words q=w;
            int delta=0;
            if(quad){
                mutate(q);delta=score(q,n)-s;
            }else{
                int i=draw(n);
                q[i]^=pairMask(21);
                for(int j=0;j<n;j++)if(i!=j)delta+=penalty(q[i],w[j])-penalty(w[i],w[j]);
            }
            if(delta<=0||draw(1000000000)<1e9*exp(-delta/temp)){
                s+=delta;w=q;
                if(s<record){record=s;best=w;}
            }
        }
    }
    assert(record==score(best,n));
    cout<<split<<"+"<<n-split<<" penalty "<<record;
    int dist[2][24]={},cols[23][2]={};
    for(int i=0;i<n;i++){
        unsigned w=best[i];int len=quad?22:21;
        assert((w>>len)==unsigned(i>=split)&&!bit(w));
        for(int k=0;k<len;k++)cols[k][i>=split]+=(w>>k)&1;
        for(int j=0;j<i;j++)dist[(j<split)&&(i>=split)][__builtin_popcount((w^best[j])&((1u<<len)-1))]++;
    }
    for(int c=0;c<2;c++){
        cout<<(c?" cross":" within");
        for(int i=0;i<24;i++)if(dist[c][i])cout<<" "<<i<<"/"<<dist[c][i];
    }
    cout<<" projections";for(int k=0;k<(quad?22:21);k++)cout<<" "<<cols[k][0]<<","<<cols[k][1];
    if(quad){
        Words q=best;
        for(int k=1;k<128;k*=2)for(int i=0;i<128;i++)if(i&k)q[i]^=q[i^k];
        for(int i=0;i<128;i++)if(__builtin_popcount(i)>2)assert(!q[i]);
    }
    if(!record)for(int i=0;i<n;i++)cout<<" "<<best[i];
    cout<<endl;
}
int main(){
    for(int s=32;s>=18;s--)search(s);
    search(64);
}
