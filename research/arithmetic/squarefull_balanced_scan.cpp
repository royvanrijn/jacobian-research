// Count balanced least square-full representatives. No floating-point filters.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <tuple>
#include <cstdlib>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

using namespace std;
using Z = int64_t;
struct Term { Z q; int y, r, e; };
using Row = array<Term,3>;
using List = vector<Term>;

Z sq(Z t) { return t*t; }
Z cube(Z t) { return t*t*t; }

bool squarefree(int n) {
    for (int p=2;p*p<=n;++p) if(n%(p*p)==0) return false;
    return true;
}

// e=d_i, f=d/d_i, so q_i=y_i^3 r_i^2/e^2 and a_i=f^2 y_i^3 r_i^2.
List terms(int T, int lo, Z X, int e, int f) {
    List a;
    for (int y=(lo/e+1)*e;y<=T;y+=e) {
        if (cube(y)*sq(f)>X/sq(lo+1)) break;
        if(!squarefree(y)||gcd(y,f)!=1) continue;
        Z m=cube(y)/sq(e);
        for(int r=lo+1;r<=T && sq(r)<=X/(cube(y)*sq(f));++r)
            if(gcd(r,e*f)==1) a.push_back({m*sq(r),y,r,e});
    }
    sort(a.begin(),a.end(),[](auto u,auto v){return u.q<v.q;});
    for(size_t i=1;i<a.size();++i) assert(a[i-1].q<a[i].q);
    return a;
}

uint64_t mix(Z n) { return uint64_t(n)*11400714819323198485ULL; }

// Solve a+b=c by looking up the largest list. The bit filter can give
// false positives only. Each match is checked using exact sorted values.
vector<Row> solve(const List& a,const List& b,const List& c) {
    vector<Row> out;
    if(a.empty()||b.empty()||c.empty()) return out;
    // If the two summand lists coincide, keep only the smaller summand first.
    bool same=a.front().e==b.front().e;
    if(a.front().q+b.front().q>c.back().q || a.back().q+b.back().q<c.front().q) return out;
    bool swap_ab=a.size()>b.size();
    const List& u=swap_ab?b:a;
    const List& v=swap_ab?a:b;
    bool diff=v.size()>c.size();
    const List& w=diff?c:v;
    const List& look=diff?v:c;
    int bits=12;
    while(bits<24 && (1U<<bits)<look.size()*80) ++bits;
    int shift=64-bits;
    vector<uint64_t> filter(1U<<(bits-6));
    for(auto x:look) {
        auto key=mix(x.q)>>shift;
        filter[key>>6]|=1ULL<<(key&63);
    }
    vector<Z> values;
    for(auto x:w) values.push_back(x.q);
    const Z low=look.front().q, high=look.back().q;
    int n=int(u.size());
    const Z cost=Z(n)*Z(w.size());
    #pragma omp parallel if(cost>5000000)
    {
        vector<Row> hits;
        #pragma omp for schedule(dynamic,32)
        for(int i=0;i<n;++i) {
            Term x=u[i];
            Z l=diff?x.q+low:low-x.q, h=diff?x.q+high:high-x.q;
            if(same) l=max(l,(diff?2:1)*x.q+1);
            auto first=lower_bound(values.begin(),values.end(),l);
            auto last=upper_bound(first,values.end(),h);
            Z delta=diff?-x.q:x.q;
            for(auto it=first;it!=last;++it) {
                Z z=*it+delta;
                auto key=mix(z)>>shift;
                if(!((filter[key>>6]>>(key&63))&1)) continue;
                auto match=lower_bound(look.begin(),look.end(),z,
                    [](const Term& p,Z q){return p.q<q;});
                if(match==look.end()||match->q!=z||gcd(x.q,z)!=1) continue;
                Term t=w[it-values.begin()];
                Row row{x,diff?*match:t,diff?t:*match};
                assert(row[0].q+row[1].q==row[2].q);
                if(row[0].q>row[1].q) swap(row[0],row[1]);
                hits.push_back(row);
            }
        }
        #pragma omp critical
        out.insert(out.end(),hits.begin(),hits.end());
    }
    return out;
}

int main(int argc, char** argv) {
    if(argc!=3) return 2;
    int T=atoi(argv[1]), width=atoi(argv[2]);
    assert(T>=8 && T<=1024 && (width==2 || width==4 || width==8) && T%width==0);
    int lo=T/width;
    Z X=sq(T)*cube(T);
    int cap=0;
    while(sq(cap+1)<=X/(sq(lo+1)*cube(lo+1))) ++cap;
    // f_i <= cap for each i, and d^2=f_1 f_2 f_3.
    vector<Row> rows;
    // Each e_i divides another complement f_j, hence e_i <= cap too.
    for(int d=1;sq(d)<=cube(cap);++d) {
        if(!squarefree(d)) continue;
        vector<int> divs;
        vector<List> lists(cap+1);
        for(int e=1;e<=cap;++e) if(d%e==0 && d/e<=cap) {
            lists[e]=terms(T,lo,X,e,d/e);
            if(!lists[e].empty()) divs.push_back(e);
        }
        for(int e:divs) for(int f:divs) if(e<=f && d%(e*f)==0) {
            int g=d/(e*f);
            if(g>cap || lists[g].empty()) continue;
            auto batch=solve(lists[e],lists[f],lists[g]);
            rows.insert(rows.end(),batch.begin(),batch.end());
        }
    }
    sort(rows.begin(),rows.end(),[](const auto& a,const auto& b){
        return tie(a[0].q,a[1].q)<tie(b[0].q,b[1].q);
    });
    Z last=0,second=0;
    for(auto& row:rows) {
        assert(row[0].q!=last || row[1].q!=second);
        last=row[0].q;second=row[1].q;
        for(auto t:row) cout<<t.q<<' '<<t.y<<' '<<t.r<<' '<<t.e<<' ';
        cout<<'\n';
    }
}
