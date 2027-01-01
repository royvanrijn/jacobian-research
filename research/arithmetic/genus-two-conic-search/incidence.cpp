// Through three or more crossings, with a second pass for long lines.
// Input is the output of k3pts off the split lines, height <= 4000.
#include <algorithm>
#include <array>
#include <iostream>
#include <fstream>
#include <numeric>
#include <cassert>
#include <vector>
#include <set>
#include <tuple>
#include <cstdint>
using namespace std;
using P=array<int,3>;
using Q=array<int64_t,6>;
int height(P a) {return max({abs(a[0]),abs(a[1]),abs(a[2])});}
int64_t dot(P a,P b){
    return int64_t(a[0])*b[0]+int64_t(a[1])*b[1]+int64_t(a[2])*b[2];
}
P normal(P a) {
    int g=gcd(a[0],gcd(a[1],a[2])); assert(g);
    if((a[0]?a[0]:(a[1]?a[1]:a[2]))<0)g=-g;
    for(int& v:a)v/=g;
    return a;
}
P cross(P a,P b){
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
constexpr int B=257, R=65521;
int inv[R], invb[B];
template<int p> int residue(int x){int a=x%p;return a<0?a+p:a;}
template<int p> void invert(int *ar){
    ar[1]=1;
    for(int i=2;i<p;i++)ar[i]=p-int(int64_t(p/i)*ar[p%i]%p);
}
// Index rational points by their reductions, then count incidences exactly.
vector<P> bins[B+1][B+1];
void insertPoint(P x) {
    int a=residue<B>(x[0]), b=residue<B>(x[1]), c=residue<B>(x[2]);
    if(c) bins[a*invb[c]%B][b*invb[c]%B].push_back(x);
    else bins[b?a*invb[b]%B:B][B].push_back(x);
}
int score(P l){
    int a=residue<B>(l[0]),b=residue<B>(l[1]),c=residue<B>(l[2]), n=0;
    auto scan=[&](int i,int j){for(auto x:bins[i][j]) n+=!dot(x,l);};
    if(b)for(int i=0;i<B;i++)scan(i,residue<B>(-(a*i+c)*invb[b]));
    else if(a)for(int j=0;j<B;j++)scan(residue<B>(-c*invb[a]),j);
    if(a) scan(residue<B>(-b*invb[a]),B);
    else if(b) scan(B,B);
    else for(int i=0;i<=B;i++)scan(i,B);
    return n;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    ios::sync_with_stdio(false);cin.tie(nullptr);
    invert<R>(inv);invert<B>(invb);
    ifstream f(argv[1]),g(argv[2]);
    vector<Q> qs;Q q;
    while(f>>q[0]>>q[1]>>q[2]>>q[3]>>q[4]>>q[5]){
        for(auto v:q)assert(abs(v)<10000000000LL);
        qs.push_back(q);
    }
    assert(f.eof()&&qs.size()>0);
    vector<P> nodes, pts;
    P x;
    while(g>>x[0]>>x[1]>>x[2])nodes.push_back(x);
    assert(g.eof()&&nodes.size()>0);
    ofstream out(argv[3]);
    size_t npoints=0,n4=0;
    while(cin>>x[0]>>x[1]>>x[2]){
        if(cin.peek()==' '){char marker;cin>>marker;assert(marker=='W');}
        assert(height(x)<=4000);
        ++npoints;
        insertPoint(x);
        auto [a,b,c]=x;
        int n=0;
        for(auto &t:qs)n+=t[0]*(a*a)+t[1]*(a*b)+t[2]*(a*c)+t[3]*(b*b)+t[4]*(b*c)+t[5]*(c*c)==0;
        if(n>=3){
            pts.push_back(x);n4+=n>=4;
            out<<a<<' '<<b<<' '<<c<<' '<<n<<'\n';
        }
    }
    assert(cin.eof()&&npoints);
    // For fixed i, parallel normals give the same projective direction
    // mod R. Resolve all bucket collisions with exact primitive normals.
    vector<int> last(R+1,-1),stamp(R+1,-1),prev(pts.size());
    set<P> lines;
    for(int i=0;i<int(pts.size());i++){
        const P u=pts[i];int k=u[2]?2:(u[1]?1:0);
        for(int j=i+1;j<int(pts.size());j++){
            P l=cross(u,pts[j]);
            auto key=[&](P v){
                int a=residue<R>(v[(k+1)%3]),b=residue<R>(v[(k+2)%3]);
                if(!b)return a?R:-1;
                return int(int64_t(a)*inv[b]%R);
            };
            int t=key(l);if(t<0)t=key(normal(l));
            assert(t>=0);
            prev[j]=stamp[t]==i?last[t]:-1;
            for(int r=prev[j];r>=0;r=prev[r]){
                if(dot(pts[r],l))continue;
                bool ok=true; for(P p:nodes) if(!dot(p,l))ok=false;
                if(ok)lines.insert(normal(l));
                break;
            }
            stamp[t]=i;last[t]=j;
        }
    }
    vector<pair<int,P>> v;
    int distant=0;
    for(auto l:lines){int s=score(l);assert(s>=3);v.push_back({s,l});distant+=height(l)>400;}
    sort(v.begin(),v.end(),greater<pair<int,P>>());
    int keep=atoi(argv[4]),extended=0;
    for(int i=0;i<int(v.size());i++){
        auto [s,l]=v[i];
        if(i>=keep && !(height(l)>400 && extended++<keep/4))continue;
        cout<<l[0]<<' '<<l[1]<<' '<<l[2]<<' '<<s<<'\n';
    }
    cerr<<npoints<<" "<<pts.size()<<" "<<n4<<" "<<v.size()<<" "<<distant<<" "<<(v.empty()?0:v[0].first)<<"\n";
}
