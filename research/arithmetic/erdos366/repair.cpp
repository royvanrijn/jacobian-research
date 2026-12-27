// Enumerate x with x^2-1 powerful away from 2 and a specified odd prime.
// See ERDOS_366_NAM_BOUND.md. All decisions use integers.
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>

using U = __uint128_t;
using L = uint64_t;
using namespace std;
constexpr U cap = U(1)<<76;
#ifndef KERNEL_LIMIT
#define KERNEL_LIMIT 5400
#endif
constexpr unsigned B = KERNEL_LIMIT, Dmax = 6*B*B, P = 127;
static_assert(B==5400 || B==7200);
constexpr unsigned cube = 43000000, small = 40000;
static_assert(U(cube)*cube*cube>cap && U(small)*small*small*small*small>cap);
vector<bool> squarefree(Dmax+1,true);
vector<unsigned> primes;
constexpr L slots = L(1)<<29;
vector<L> bits(slots);

string decimal(U n) {
    string s;
    do { s=char('0'+n%10)+s; n/=10; } while(n);
    return s;
}

bool square(U n) {
    if ((n&7)!=1) return false; // only called on odd inputs
    L a=sqrt(double(n));
    while(U(a)*a>n) --a;
    while(U(a+1)*(a+1)<=n) ++a;
    return U(a)*a==n;
}

// One word, three bits. Collisions can only cause extra exact tests.
struct Key {
    L index, mask;
    explicit Key(U n) {
        L v=L(n)*0x9e3779b97f4a7c15ULL;
        index=v>>(64-29);
        mask=(L(1)<<((v>>10)&63))|(L(1)<<((v>>16)&63))|(L(1)<<((v>>22)&63));
    }
};

void prepare() {
    vector<bool> prime(Dmax+1,true);
    for(L p=2;p<=small;++p) if(prime[p]) {
        primes.push_back(p);
        for(L j=p*p;j<=small;j+=p) prime[j]=false;
        for(L j=p*p;j<=Dmax;j+=p*p) squarefree[j]=false;
    }
    static_assert(L(small)*small>Dmax && Dmax>cube);
    // After division by small primes, every nonsquare powerful remainder
    // has the form a^2 b^3 with b>P. Store a necessary membership test.
    constexpr L top=200000000;
    static_assert(U(top)*top*(P+1)*(P+1)*(P+1)>cap);
    vector<bool> rough(top+1,true);
    for(unsigned p:primes) if(p<=P)
        for(unsigned j=p;j<=top;j+=p) rough[j]=false;
    vector<unsigned> roots;
    for(unsigned j=1;j<=top;++j) if(rough[j]) roots.push_back(j);
    for(size_t i=1;i<roots.size();++i) assert(roots[i]<=256*L(roots[i-1]));
    L count=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:count)
    for(unsigned b=P+1;b<=cube;++b) {
        if(!rough[b] || !squarefree[b]) continue;
        U coeff=U(b)*b*b;
        for(L a:roots) {
            U n=coeff*a*a;
            if(n>cap) break;
            Key key(n);
            #pragma omp atomic update
            bits[key.index] |= key.mask;
            ++count;
        }
    }
    cerr<<"rough products "<<count<<endl;
}

bool exact(U n, unsigned exception) {
    assert(n>0 && n<=cap);
    for(unsigned p:primes) {
        if(n==1) return true;
        if(n%p) continue;
        n/=p;
        if(p!=2 && p!=exception && n%p) return false;
        while(n%p==0) n/=p;
    }
    if(square(n)) return true;
    L a=1,b=cube;
    while(a+1<b) {
        L m=(a+b)/2;
        if(U(m)*m*m<=n) a=m;
        else b=m;
    }
    return U(a)*a*a==n;
}

bool test(U n) {
    while(!(n&1)) n/=2;
    while(n%3==0) n/=3;
    for(unsigned p:primes) {
        if(p<=3) continue;
        if(p>P) break;
        if(n%p) continue;
        n/=p;
        if(n%p) return false;
        do { n/=p; } while(n%p==0);
    }
    if(square(n)) return true;
    Key key(n);
    return (bits[key.index]&key.mask)==key.mask && exact(n,3);
}

void hit(unsigned p, U x) {
    #pragma omp critical
    cout<<p<<" "<<decimal(x)<<'\n';
}

void pell() {
    L fields=0,solutions=0,hits=0;
    #pragma omp parallel for schedule(dynamic,512) reduction(+:fields,solutions,hits)
    for(unsigned D=2;D<=Dmax;++D) {
        if(!squarefree[D]) continue;
        ++fields;
        L a0=sqrt(double(D));
        assert(a0*a0<D && D<(a0+1)*(a0+1));
        L a=a0,m=0,d=1;
        U xm=0,x=1,ym=1,y=0;
        for(unsigned i=0;;++i) {
            U X=a*x+xm,Y=a*y+ym;
            if(X>=cap) break;
            xm=x; x=X; ym=y; y=Y;
            m=d*a-m;
            assert(m*m<D && (D-m*m)%d==0);
            d=(D-m*m)/d;
            a=(a0+m)/d;
            if((i&1) && d==1) {
                ++solutions;
                if(Y%(D/gcd(D,6u))) continue;
                if(exact(X-1,3) && exact(X+1,3)) {
                    hit(3,X);
                    ++hits;
                }
            }
        }
    }
    cerr<<"Pell fields "<<fields<<" solutions "<<solutions<<" hits "<<hits<<endl;
}

void large() {
    L count=0,hits=0;
    #pragma omp parallel for schedule(dynamic,8) reduction(+:count,hits)
    for(unsigned b=B+1;b<=cube;b+=2) {
        if(b%3==0 || !squarefree[b]) continue;
        for(unsigned c:{1,2,3,6}) {
            U coeff=U(b)*b*b*c;
            for(L a=1; ;++a) {
                U h=coeff*a*a;
                if(h>cap) break;
                ++count;
                if(test(h-2)) { hit(3,h-1); ++hits; }
                if(h+2<=cap && test(h+2)) { hit(3,h+1); ++hits; }
            }
        }
    }
    cerr<<"large sides "<<count<<" hits "<<hits<<endl;
}

// For p>=5 enumerate just x-1 with the two allowed exceptional primes.
void other() {
    L count=0,hits=0;
    for(unsigned p:primes) {
        if(p<5) continue;
        if(p>=228) break;
        L limit=L(1)<<((228+p-1)/p);
        // A rounded-up binary envelope. Exact height is checked downstream.
        array<unsigned,4> masks{1u,2u,p,2*p};
        #pragma omp parallel for reduction(+:count,hits) num_threads(4)
        for(unsigned c:masks) {
            for(L b=1;b*b*b*c<limit;b+=2) {
                if(b%p==0 || !squarefree[b]) continue;
                L coeff=c*b*b*b;
                for(L a=1;coeff*a*a<limit;++a) {
                    L x=coeff*a*a+1;
                    ++count;
                    if(exact(x+1,p)) { hit(p,x); ++hits; }
                }
            }
        }
    }
    cerr<<"higher sides "<<count<<" hits "<<hits<<endl;
}

int main() {
    double start=omp_get_wtime();
    prepare();
    for(unsigned n=1;n<100000;++n) assert(test(n)==exact(n,3));
    assert(test(U(101)*101*101*101*101) && !test(U(131)*137));
    assert(test(U(131)*131*131*137*137) && !test(U(131)*131*131*137));
    cerr<<"prepared "<<omp_get_wtime()-start<<endl;
    pell();
    cerr<<"elapsed "<<omp_get_wtime()-start<<endl;
    large();
    cerr<<"elapsed "<<omp_get_wtime()-start<<endl;
    other();
    cerr<<"elapsed "<<omp_get_wtime()-start<<endl;
}
