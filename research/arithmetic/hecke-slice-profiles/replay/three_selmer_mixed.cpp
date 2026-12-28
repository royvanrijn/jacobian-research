// Exhaustive mixed moments by positive Hessian reduction of binary cubics.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>
using I = int64_t;
constexpr I X = 100000000;
constexpr I limit = 8*X;
void check(bool condition) {
    if (!condition) throw std::runtime_error("cubic count failed");
}

int rank_from_weight(I w) {
    for (I r=0, h=1; r<=10; ++r, h*=3)
        if (w == 2*(h-1)) return r;
    throw std::runtime_error("invalid orbit weight");
}

int main() {
    std::vector<bool> keep(X+1, true);
    for (I k=2; k*k<=X; ++k)
        for (I n=k*k; n<=X; n+=k*k) keep[n]=false;
    std::vector<uint16_t> left(X+1), right(X+1);
    // |Q| <= P <= R, a > 0. Pair b and -b by changing the sign of y.
    for (I a=1; 729*a*a*a*a<=16*limit; ++a) {
        for (I b=0; b<=270; ++b) {
            for (I c=(b*b-29000)/(3*a); 3*a*c<b*b; ++c) {
                I P=b*b-3*a*c;
                if (P*P>limit) continue;
                for (I d=(b*c-P)/(9*a); 9*a*d<=b*c+P; ++d) {
                    I Q=b*c-9*a*d, R=c*c-3*b*d;
                    if (std::abs(Q)>P || R<P) continue;
                    I disc=(4*P*R-Q*Q)/3;
                    if (disc>limit) continue;
                    bool doubled=disc%8==0;
                    I n=doubled ? disc/8 : disc;
                    if (n<=1 || n>X || n%4!=1 || !keep[n]) continue;
                    check(4*P*R-Q*Q == 3*disc && !(P==R && P==std::abs(Q)));
                    I weight=(P==R || P==std::abs(Q)) ? 1 : 2;
                    auto& cell=(doubled ? right : left)[n];
                    check(cell<=65531);
                    cell += (b ? 2 : 1)*weight;
                }
            }
        }
    }
    check(left[229]==4 && left[5]==0 && right[5]==0);
    I count=0,s=0,t=0,u=0,v=0,w=0,asym=0,first[11]={}, table[11][11]={};
    for (I n=5; n<=X; n+=4) if (keep[n]) {
        int i=rank_from_weight(left[n]), j=rank_from_weight(right[n]);
        I a=left[n]/4, b=right[n]/4, planes=a*(a-1)/12;
        ++count;
        ++table[i][j];
        s+=a; t+=b; u+=a*b;
        v+=planes; w+=planes*b;
        if (i && !j) {
            ++asym;
            if (!first[i]) first[i]=n;
        }
    }
    std::cout << "X N sum_M sum_partner product planes planes_times_partner asymmetric\n"
              << X << ' ' << count << ' ' << s << ' ' << t << ' ' << u << ' '
              << v << ' ' << w << ' ' << asym << '\n';
    for (int i=0; i<=10; ++i) for (int j=0; j<=10; ++j)
        if (table[i][j]) std::cout << i << ' ' << j << ' ' << table[i][j] << '\n';
    for (int i=1; i<=10; ++i)
        if (first[i]) std::cout << "first " << i << " 0: " << first[i] << '\n';
}
