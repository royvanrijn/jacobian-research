// Slice-rank profile over GF(2): for every functional lambda, rank of B_lambda(x,y)=lambda(xy).
// Input: n, then n*n hex masks M[i][j] (coordinates of b_i*b_j). Output: counts by rank 0..n.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
    int n; if(scanf("%d",&n)!=1) return 1;
    static uint64_t M[64][64], S[64][64], G[64], W[64];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){ unsigned long long x; if(scanf("%llx",&x)!=1) return 1; M[i][j]=x; }
    for(int k=0;k<n;k++)for(int i=0;i<n;i++){ uint64_t r=0; for(int j=0;j<n;j++) if(M[i][j]>>k&1) r|=1ULL<<j; S[k][i]=r; }
    unsigned long long *cnt=calloc(n+1,sizeof *cnt);
    // optional split: fix top bits (argv[1]=number of fixed bits t, argv[2]=value)
    int t=argc>2?atoi(argv[1]):0; unsigned long long fix=argc>2?strtoull(argv[2],0,10):0;
    int fb=n-t; for(int i=0;i<n;i++)G[i]=0;
    for(int k=0;k<t;k++) if(fix>>k&1) for(int i=0;i<n;i++) G[i]^=S[fb+k][i];
    unsigned long long total=1ULL<<fb;
    for(unsigned long long g=0;;){
        for(int i=0;i<n;i++)W[i]=G[i];
        int rk=0;
        for(int i=0;i<n;i++){
            uint64_t w=W[i]; if(!w) continue;
            uint64_t low=w&-w; rk++;
            for(int j=i+1;j<n;j++) if(W[j]&low) W[j]^=w;
        }
        cnt[rk]++;
        if(++g==total) break;
        int k=__builtin_ctzll(g);
        for(int i=0;i<n;i++) G[i]^=S[k][i];
    }
    for(int r=0;r<=n;r++) printf("%llu%c",cnt[r],r==n?'\n':' ');
    return 0;
}
