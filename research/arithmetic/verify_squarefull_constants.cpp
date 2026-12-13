// Finite numerical comparisons for the square-full triple counts.
// No fitted constants. Direct counting and the local-density sums are separate.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

using namespace std;
using Real = long double;
using Int = int64_t;
constexpr int X = 1000000000;
constexpr int D = 1000000;
constexpr int cut = 30;
const Real pi = acos(-1.L);
const Real K = riemann_zeta(1.5L) / riemann_zeta(3.L);

struct Entry {
    int a, x, y;
};
struct Counts {
    Int P=0, Q=0, A=0, squares=0;
    void add(bool prim, bool roots, bool square, int ways) {
        P += prim*ways;
        Q += roots*ways;
        A += ways;
        squares += square*ways;
    }
    void show(int n) const {
        Real r = sqrt(Real(n));
        cout << n << ' ' << P << ' ' << Q << ' ' << A << ' ' << squares << " | "
             << P/r << ' ' << Q/r << ' ' << 2*A/(r*log(Real(n))) << ' '
             << Real(squares)/A << '\n';
    }
};

vector<int> sieve(int limit) {
    vector<int> spf(limit+1);
    for (int p=2; p<=limit; ++p) if (!spf[p])
        for (int a=p; a<=limit; a+=p) if (!spf[a]) spf[a]=p;
    return spf;
}

// For a prime occurring in at least two y's, toggle its membership in all three.
int least_product(int a, int b, int c) {
    int e = lcm(lcm(gcd(a,b),gcd(a,c)),gcd(b,c));
    auto toggle = [e](int t) { int h=gcd(t,e); return (t/h)*(e/h); };
    return toggle(a)*toggle(b)*toggle(c);
}

// Separate equation scan. Count roots of x^2+y^2=c*z^2 with primitive roots.
int conic(int c, int U) {
    int total=0;
    for (int z=1;c*z*z<=U;++z) {
        int n=c*z*z;
        for (int x=1;2*x*x<=n;++x) {
            int y=int(sqrt(Real(n-x*x)));
            assert(y*y<=n-x*x && (y+1)*(y+1)>n-x*x);
            if (y*y==n-x*x && gcd(gcd(x,y),z)==1) total+=1+(x!=y);
        }
    }
    return total;
}

int naive(int U) { return conic(125,U)-conic(5,U/25); }

// Index by ordered least cube factors and the square root of the entry gcd.
using Type = array<int,4>;
map<Type,Real> weights;
map<Type,vector<int>> heights;
Real Ccut=0, Cpartial=0;

// Sum the limiting coefficients only for (type, multiplier) pairs which
// can have appeared by the given height. Also reconstruct Q from the
// observed least heights to check the multiplier enumeration.
void cutoff_comparison(int x, Int observed) {
    auto spf=sieve(1000);
    Real represented=0;
    Int total=0;
    for (auto [key,weight]:weights) {
        const auto& base=heights.at(key);
        int d=key[3];
        for (int f=1; f<=d; ++f) if (d%f==0)
            for (Int b=1; f*b*b*b<=x/base.front(); ++b) {
                if (gcd(b,d)!=1) continue;
                bool free=true;
                for (int n=b;n>1;n/=spf[n])
                    if (n/spf[n]%spf[n]==0) free=false;
                if (!free) continue;
                Int h=f*b*b*b;
                represented+=weight/sqrt(Real(h));
                total+=upper_bound(base.begin(),base.end(),x/h)-base.begin();
            }
    }
    assert(total==observed);
    Real q=observed/sqrt(Real(x));
    if (x==X) assert(abs(represented-6.946363787L)<1e-8L);
    cout << "cutoff " << x << " represented " << represented
         << " missing " << Ccut-represented << " represented deficit " << represented-q
         << " total " << Ccut-q << " scaled " << (Ccut-q)*pow(Real(x),1.L/6) << '\n';
}

// The primitive-root heights include both orders. Partial summation gives
// half the integral of (Q(t)/sqrt(t)-c) dt/t over [1,x] from this list.
void residuals(const vector<int>& roots, Real c, const Counts& counts) {
    Real gamma=0.57721566490153286061L;
    cout << "coefficient " << c << " c*gamma " << c*gamma << '\n';
    cout << "upper endpoint, interval integral, cumulative integral, I_X\n";
    Real sum=0, previous=0;
    size_t i=0;
    for (int x:{1000,1000000,X}) {
        while (i<roots.size() && roots[i]<=x) sum+=1/sqrt(Real(roots[i++]));
        Real value=sum-i/sqrt(Real(x))-c*log(Real(x))/2;
        cout << x << ' ' << value-previous << ' ' << value << ' ' << value+c*gamma<<'\n';
        previous=value;
    }
    assert(i==roots.size() && Int(i)==counts.Q);
    Real integral=previous+c*gamma;
    assert(abs(integral-(c==Ccut ? -27.677880924L : -127.772683524L))<1e-8L);

    // Independent check of the last column using the common-square identity.
    // Split the terms at heights X/k^2 = 10^3 and 10^6.
    Real harmonic=0, loss[3]={};
    Int a=0;
    for (Int k=1;k*k<=X;++k) {
        Int u=X/(k*k);
        Int q=upper_bound(roots.begin(),roots.end(),u)-roots.begin();
        a+=q;
        harmonic+=1.L/k;
        loss[u<=1000 ? 0 : (u<=1000000 ? 1 : 2)]+=c/k-q/sqrt(Real(X));
    }
    assert(a==counts.A);
    Real shift=c*(harmonic-log(Real(X))/2);
    Real residual=a/sqrt(Real(X))-c*log(Real(X))/2;
    assert(abs(residual-(shift-loss[0]-loss[1]-loss[2]))<1e-10L);
    cout << "harmonic shift " << shift << " losses " << loss[0] << ' ' << loss[1]
         << ' ' << loss[2] << " residual " << residual<<'\n';
}

void count_triples() {
    vector<int> all_roots, small_roots;
    vector<Entry> values;
    vector<uint64_t> present(1+X/64);
    auto spf=sieve(1000);
    for (int y=1; Int(y)*y*y<=X; ++y) {
        bool ok=true;
        for (int n=y; n>1; n/=spf[n])
            if ((n/spf[n])%spf[n]==0) ok=false;
        if (!ok) continue;
        for (Int x=1; x*x*y*y*y<=X; ++x) {
            int a=x*x*y*y*y;
            assert(!(present[a/64] >> (a%64) & 1));
            present[a/64] |= uint64_t(1) << (a%64);
            values.push_back({a,int(x),y});
        }
    }
    sort(values.begin(),values.end(),[](auto u,auto v){return u.a<v.a;});
    Counts full, small, unit, five;
    int threshold=3125;
    auto report = [&](){
        cout << "full "; full.show(threshold);
        cout << "W0<=30 "; small.show(threshold);
        cout << "111 " << unit.P << ' ' << unit.P/sqrt(Real(threshold))
             << " 115 " << five.P << ' ' << five.Q << ' '
             << five.P/sqrt(Real(threshold)) << ' ' << five.Q/sqrt(Real(threshold)) << '\n';
        int first=naive(threshold), corrected=first;
        for (int u=threshold/25;u>0;u/=25) corrected+=naive(u);
        assert(corrected==five.P && conic(125,threshold)==five.Q);
        if (threshold==3125) assert(corrected-first==2);
        cout << "115 first, corrected " << first << ' ' << corrected << '\n';
        if (threshold==1000000)
            assert(full.P==1910 && full.Q==8661 && full.A==30105 && full.squares==17105);
        threshold = threshold==X ? 0 : (threshold==3125 ? 10000 : 10*threshold);
    };
    for (const auto& c:values) {
        while (threshold && c.a>threshold) report();
        for (const auto& a:values) {
            int target=c.a-a.a;
            if (target<a.a) break;
            if (!(present[target/64] >> (target%64) & 1)) continue;
            const auto& b=*lower_bound(values.begin(),values.end(),target,
                                       [](auto v,int t){return v.a<t;});
            assert(b.a==target);
            int g=gcd(a.a,c.a), r=int(sqrt(Real(g)));
            assert(r*r<=g && Int(r+1)*(r+1)>g);
            bool square=r*r==g, prim=g==1, roots=gcd(gcd(a.x,b.x),c.x)==1;
            int ways=1+(a.a!=b.a);
            full.add(prim,roots,square,ways);
            if (roots) all_roots.insert(all_roots.end(),ways,c.a);
            if (least_product(a.y,b.y,c.y)<=cut) {
                small.add(prim,roots,square,ways);
                if (roots) small_roots.insert(small_roots.end(),ways,c.a);
                if (roots && square) {
                    heights[{a.y,b.y,c.y,r}].push_back(c.a);
                    if (ways==2) heights[{b.y,a.y,c.y,r}].push_back(c.a);
                }
            }
            if (a.y==1 && b.y==1) {
                if (c.y==1) unit.add(prim,roots,square,ways);
                if (c.y==5) five.add(prim,roots,square,ways);
            }
        }
    }
    if (threshold) report();
    assert(full.P==72124 && full.Q==415986 && full.A==2234891 && full.squares==1122682);
    assert(small.P==54000 && small.Q==221958 && small.A==1540593 && small.squares==762552);
    assert(unit.P==10056 && five.P==1502 && five.Q==2700);
    assert(heights.size()==weights.size());
    Real check=0;
    for (auto [key,weight]:weights) {
        Real multiplier=K;
        for (int n=key[3];n>1;n/=spf[n]) {
            Real u=1/sqrt(Real(spf[n]));
            multiplier*=(1+u)/(1+u/spf[n]);
        }
        check+=weight*multiplier;
    }
    assert(abs(check-Ccut)<1e-12L);
    for (int x:{1000000,10000000,100000000,X})
        cutoff_comparison(x,upper_bound(small_roots.begin(),small_roots.end(),x)-small_roots.begin());
    cout << "W0<=30\n";
    residuals(small_roots,Ccut,small);
    cout << "unrestricted counts, partial coefficient\n";
    residuals(all_roots,Cpartial,full);
}

int symbol(Int a,int p) {
    // Jacobi symbol for a and an odd prime p.
    int n=int((a%p+p)%p), result=1;
    while (n) {
        while (n%2==0) {
            n/=2;
            if (p%8==3 || p%8==5) result=-result;
        }
        if (p%4==3 && n%4==3) result=-result;
        swap(n,p);
        n%=p;
    }
    return p==1?result:0;
}

// Modulo 8, y^3 = y for odd y. If 2|y_i, branch 1 replaces y_i^3 by y_i^3/4.
int two[8][8][8][2];
void prepare_two() {
    for (int a=0;a<8;++a) for (int b=0;b<8;++b) for (int c=0;c<8;++c) {
        int y[]={a,b,c};
        if (!(a%2+b%2+c%2>=2)) continue;
        for (int h=0;h<=1;++h) {
            if (h && (a*b*c)%2) continue;
            int n=0;
            for (int i=0;i<8;++i) for (int j=0;j<8;++j) for (int k=0;k<8;++k) {
                int x[]={i,j,k}, sum=0;
                bool unit=false,valid=true;
                for (int l=0;l<3;++l) {
                    int d=y[l]*y[l]*y[l];
                    if (y[l]%2) unit |= x[l]%2;
                    else if (h) {
                        d/=4;
                        if (!(x[l]%2)) valid=false;
                    }
                    sum+=(l==2?-1:1)*d*x[l]*x[l];
                }
                n += valid && unit && sum%8==0;
            }
            two[a][b][c][h]=n;
        }
    }
}

struct Sums {
    Real P=0, B=0, C=0;
    void show(int t) const {
        cout << "W0<=" << t << ' ' << P << ' ' << B << ' ' << C << ' ' << B/C << '\n';
    }
};
// For squarefree W, each odd p|W has two possible branches, p not dividing
// d and p dividing d. Their density ratio, when soluble, is 1-1/p.
void density_sums() {
    prepare_two();
    auto spf=sieve(D);
    Sums sums;
    for (int W=1; W<=D; ++W) {
        int primes[10], count=0;
        bool free=true;
        Real scale=1/(pi*W*sqrt(Real(W))), Bfactor=1, Cfactor=K;
        for (int n=W; n>1; n/=spf[n]) {
            int p=spf[n];
            if (n/p%p==0) {free=false; break;}
            primes[count++]=p;
            if (p==2) continue;
            Real u=1/sqrt(Real(p)), v=1-1.L/p;
            scale*=2.L*p/(p+1);
            Bfactor*=1+v;
            Cfactor*=1+v*(1+u)/(1+u/p);
        }
        if (free) {
            int y[]={1,1,1}, owner[10];
            auto split=[&](auto&& self,int pos)->void {
                if (pos<count) {
                    for (int i=0;i<3;++i) {
                        owner[pos]=i;
                        y[i]*=primes[pos];
                        self(self,pos+1);
                        y[i]/=primes[pos];
                    }
                    return;
                }
                if (y[0]>y[1]) return;
                const int* h=two[y[0]%8][y[1]%8][y[2]%8];
                if (!h[0] && !h[1]) return;
                for (int i=(W%2==0);i<count;++i) {
                    int j=owner[i];
                    int a=(W/y[j])*(j==2?-1:1);
                    if (symbol(a,primes[i])!=1) return;
                }
                Real v=scale*(1+(y[0]!=y[1]))/64;
                if (W<=cut) {
                    // Expand the local factors by d for the finite-height comparison.
                    for (int d=1;d<=W;++d) if (W%d==0) {
                        Real weight=scale*h[d%2==0]/64;
                        for (int j=0;j<count;++j) {
                            int p=primes[j];
                            if (p>2 && d%p==0) weight*=1-1.L/p;
                        }
                        if (!weight) continue;
                        weights[{y[0],y[1],y[2],d}]=weight;
                        weights[{y[1],y[0],y[2],d}]=weight;
                    }
                }
                sums.P+=v*h[0];
                sums.B+=v*Bfactor*(h[0]+h[1]);
                sums.C+=v*Cfactor*(h[0]+h[1]*(1+1/sqrt(2.L))/(1+1/sqrt(8.L)));
            };
            split(split,0);
        }
        if (W==1 || W==cut || W==1000 || W==10000 || W==100000 || W==D)
            sums.show(W);
        if (W==cut) {
            Ccut=sums.C;
            assert(abs(sums.P-1.711255305L)<1e-8L && abs(sums.B-2.957397192L)<1e-8L);
            assert(abs(sums.C-7.392969288L)<1e-8L);
        }
        if (W==D) {
            Cpartial=sums.C;
            assert(abs(sums.P-2.661275615L)<1e-8L && abs(sums.B-7.172014438L)<1e-8L);
            assert(abs(sums.C-19.499254381L)<1e-8L);
        }
    }
}

int main() {
    cout << fixed << setprecision(9);
    density_sums();
    cout << "111 limit " << 1/pi << " 115 limits " << 1/(3*pi*sqrt(5.L))
         << ' ' << 3/(5*pi*sqrt(5.L)) << '\n';
    cout << "sample X P Q A square_gcd | P/sqrtX Q/sqrtX 2A/(sqrtX logX) square_gcd/A\n";
    count_triples();
}
