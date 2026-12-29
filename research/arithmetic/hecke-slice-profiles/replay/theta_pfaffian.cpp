// Integer counts for theta_higher_rank.gp. Run from GP as in the research note.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Z = int64_t;

void check(bool ok) {
    if (!ok) throw logic_error("theta count");
}

// Correct the starting estimate by integer comparisons.
Z root(Z a) {
    Z v = sqrt(double(a));
    while (v*v > a) --v;
    while ((v+1)*(v+1) <= a) ++v;
    return v;
}

void genus() {
    // At n=12i+7 the positive odd x=2j+1 leaves 3(i-j(j+1))+1.
    constexpr int size = 10000000;
    vector<int> binary(size), mass(size);
    // Each variable has square at most 4*(3*size-1)/3.
    for (int y=-6324; y<=6324; ++y)
        for (int z=-6324; z<=6324; ++z) {
            int m=y*y+y*z+z*z;
            if (m<3*size && m%3==1) ++binary[m/3];
        }
    for (int& v : binary) {
        check(v%6 == 0);
        v /= 6;
    }
    for (int start=0; start<size; start+=8192) {
        int end = min(start+8192,size);
        for (int j=0; j*(j+1)<end; ++j) {
            int k=j*(j+1);
            for (int i=max(k,start); i<end; ++i) mass[i]+=binary[i-k];
        }
    }
    for (int i=0; i<size; ++i) {
        check(mass[i] > 0);
        if (mass[i]%27==0) cout<<"["<<12*i+7<<","<<mass[i]<<"]\n";
    }
}

// Search for witnesses only. GP checks all the arithmetic hypotheses.
void triples(Z n, int bound, int height) {
    array<bool,65536> possible{};
    for (Z i=0; i<65536; ++i) possible[i*i%65536]=true;
    cout << "[";
    for (Z d : {3*n,-n}) {
        cout << (d>0 ? "[" : ",[");
        bool first=true;
        int step = d>0 ? 3 : 1;
        for (Z v=step; v<=height; v+=step) {
            Z t=d*v*v;
            for (Z a=d>0 ? 1-bound : 1; a<=bound; a+=2) {
                Z w=4*a*a*a+t;
                if (w<=0 || !possible[w%65536]) continue;
                Z u=root(w);
                if (u*u!=w || gcd(a,6*n*v)!=1) continue;
                if (!first) cout << ",";
                first=false;
                cout << "[" << a << "," << u << "," << v << "]";
            }
        }
        cout << "]";
    }
    cout << "]\n";
}

Z theta(Z n) {
    Z count=0;
    for (Z a=0; a*a<=n; ++a) {
        if ((n-a*a)%27) continue;
        Z m=(n-a*a)/27;
        for (Z z=a%2; z*z<=m; z+=2) {
            Z y=root(m-z*z);
            if (y*y+z*z==m) count+=(1+(a!=0))*(1+(y!=0))*(1+(z!=0));
        }
    }
    // 7Q2 = a^2 + 27(b^2+7z^2), b=2y+z and a=7x+b.
    for (Z a=0; a*a<=7*n; ++a) {
        if ((7*n-a*a)%108) continue;
        Z m=(7*n-a*a)/27;
        for (Z z=0; 7*z*z<=m; ++z) {
            Z b=root(m-7*z*z);
            if (b*b+7*z*z!=m || (b+z)%2) continue;
            count-=(1+(a!=0))*(1+(z!=0))*(((a-b)%7==0)+(b!=0 && (a+b)%7==0));
        }
    }
    check(count%2==0);
    return count/2;
}

// Sum (i/n) in residue classes of i for 0 <= i < n.
// For prime n = 3 mod 4, the nonresidues are negatives of the squares.
constexpr int period=2187;
using Histogram = array<Z,period>;
Histogram jacobi(Z n) {
    Histogram sums{};
    vector<Z> primes;
    Z rem=n;
    for (Z p=2; p*p<=rem; ++p) if (rem%p==0) {
        rem/=p;
        check(rem%p!=0);
        primes.push_back(p);
    }
    if (rem!=1) primes.push_back(rem);
    if (primes.size()==1) {
        Z s=0;
        for (Z a=1; a<=n/2; ++a) {
            s+=2*a-1;
            if (s>=n) s-=n;
            ++sums[s%period];
            --sums[(n-s)%period];
        }
    } else {
        vector<vector<int8_t>> legendre;
        for (Z p : primes) {
            vector<int8_t> v(p,-1);
            v[0]=0;
            for (Z a=1; a<=p/2; ++a) v[a*a%p]=1;
            legendre.push_back(std::move(v));
        }
        // Assemble the product in blocks, using antisymmetry for the second half.
        constexpr int block=65536;
        for (Z lo=1; lo<=n/2; lo+=block) {
            Z len=min<Z>(block,n/2+1-lo);
            array<int8_t,block> chi;
            fill_n(chi.begin(),len,1);
            for (const auto& v : legendre) {
                Z p=v.size(), t=lo%p, j=0;
                while (j<len) {
                    Z k=min(p-t,len-j);
                    for (Z i=0; i<k; ++i) chi[j+i]*=v[t+i];
                    j+=k;
                    t=0;
                }
            }
            for (Z j=0; j<len; ++j) {
                sums[(lo+j)%period]+=chi[j];
                sums[(n-lo-j)%period]-=chi[j];
            }
        }
    }
    return sums;
}

int main(int argc, char **argv) {
    check(argc==2 || argc==4);
    Z n=stoll(argv[1]);
    if (n==0) {
        genus();
    } else {
        check(n>0 && n<10000000000LL && n%12==7);
        if (argc==4) {
            int b=stoi(argv[2]), h=stoi(argv[3]);
            check(b>0 && b<=125000 && b%2==0 && h>0 && h<=1500);
            triples(n,b,h);
        } else {
            cout << "[" << theta(n) << ",[";
            bool first=true;
            for (Z v : jacobi(n)) {
                if (!first) cout << ",";
                first=false;
                cout << v;
            }
            cout << "]]\n";
        }
    }
    cout << "done\n";
}
