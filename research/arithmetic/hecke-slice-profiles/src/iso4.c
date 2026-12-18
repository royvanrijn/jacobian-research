// Count totally isotropic k-subspaces of F_q^y (q = 2 or 4) for a vector-valued alternating form
// beta(e_i,e_j) = pr[i][j] (bit mask over an F_2-basis of the target). Each subspace is generated once (RREF order).
// Input: q y k then y*y hex masks. Output: count; with "list" as argv[1], also prints each basis.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int q,y,k,list; static uint64_t pr[16][16]; static unsigned long long count,nodes;
static int W[16][16]; static uint64_t B0[16][16],B1[16][16]; static int ispiv[16];
static inline void smul(int c,uint64_t a0,uint64_t a1,uint64_t*r0,uint64_t*r1){
    if(c==1){*r0^=a0;*r1^=a1;} else if(c==2){*r0^=a1;*r1^=a0^a1;} else if(c==3){*r0^=a0^a1;*r1^=a0;}
}
static void rec(int depth,int minp){
    if(depth==k){ count++; if(list){ for(int d=0;d<k;d++){ for(int j=0;j<y;j++) printf("%d",W[d][j]); printf(d==k-1?"\n":" "); } } return; }
    int need=k-depth;
    for(int p=minp-1;p>=need-1;p--){
        int fr[16],nf=0; for(int j=p+1;j<y;j++) if(!ispiv[j]) fr[nf++]=j;
        unsigned long long tot=1; for(int i=0;i<nf;i++) tot*=q;
        int x[16];
        for(unsigned long long a=0;a<tot;a++){
            memset(x,0,sizeof x); x[p]=1; unsigned long long t=a; for(int i=0;i<nf;i++){ x[fr[i]]=t%q; t/=q; }
            int ok=1;
            for(int d=0;d<depth&&ok;d++){ uint64_t r0=0,r1=0; for(int j=p;j<y;j++) if(x[j]) smul(x[j],B0[d][j],B1[d][j],&r0,&r1); if(r0|r1) ok=0; }
            if(!ok) continue;
            nodes++;
            memcpy(W[depth],x,sizeof x);
            for(int j=0;j<y;j++){ uint64_t r0=0,r1=0; for(int i=0;i<y;i++) if(x[i]) smul(x[i],pr[j][i],0,&r0,&r1); B0[depth][j]=r0; B1[depth][j]=r1; }
            ispiv[p]=1; rec(depth+1,p); ispiv[p]=0;
        }
    }
}
int main(int argc,char**argv){
    list=argc>1; if(scanf("%d %d %d",&q,&y,&k)!=3) return 1;
    for(int i=0;i<y;i++)for(int j=0;j<y;j++){ unsigned long long v; if(scanf("%llx",&v)!=1) return 1; pr[i][j]=v; }
    rec(0,y); if(!list) printf("%llu\n",count); fprintf(stderr,"nodes %llu\n",nodes); return 0;
}
