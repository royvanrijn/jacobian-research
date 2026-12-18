// Rank distribution of a linear space of matrices over GF(2).
// Input: s d, then d blocks of s row-masks (hex). Output: counts by rank 0..s over all 2^d parameter vectors.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(void){
    int s,d; if(scanf("%d %d",&s,&d)!=2) return 1;
    static uint64_t S[64][64], G[64], W[64];
    for(int k=0;k<d;k++)for(int i=0;i<s;i++){ unsigned long long x; if(scanf("%llx",&x)!=1) return 1; S[k][i]=x; }
    unsigned long long *cnt=calloc(s+1,sizeof *cnt), total=1ULL<<d;
    for(int i=0;i<s;i++)G[i]=0;
    for(unsigned long long g=0;;){
        for(int i=0;i<s;i++)W[i]=G[i];
        int rk=0;
        for(int i=0;i<s;i++){ uint64_t w=W[i]; if(!w) continue; uint64_t low=w&-w; rk++;
            for(int j=i+1;j<s;j++) if(W[j]&low) W[j]^=w; }
        cnt[rk]++;
        if(++g==total) break;
        int k=__builtin_ctzll(g);
        for(int i=0;i<s;i++) G[i]^=S[k][i];
    }
    for(int r=0;r<=s;r++) printf("%llu%c",cnt[r],r==s?'\n':' ');
    return 0;
}
