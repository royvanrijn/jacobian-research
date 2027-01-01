/* Use the upstream exact binary-form test after removing entire batches
   of conics using non-square values in the affine chart z=1. */
#define main upstream_main
#include "models/conicmodp.c"
#undef main
#define P 41
int main(int argc,char **argv){
    if(argc!=2) return 2;
    FILE *f=fopen(argv[1],"r");
    if(!f) return 1;
    p=P;
    int64_t inv[P]={0},roots[P];
    signed char chars[P];
    inv_tab=inv; sqrt_tab=roots; chi=(void*)chars;
    for(int r=0;r<P;r++){chars[r]=-1;roots[r]=-1;}
    for(int r=0;r<P;r++){chars[r*r%P]=r!=0;roots[r*r%P]=r;inv[r]=pw(r,P-2);}
    int n=0;
    for(int i=6;i>=0;i--)for(int j=6-i;j>=0;j--){
        SI[n]=i;SJ[n]=j;SK[n]=6-i-j;
        if(fscanf(f,"%ld",&Sc[n])!=1)return 1;
        Sc[n]=md(Sc[n]);n++;
    }
    fclose(f);
    const uint64_t full=(1ULL<<P)-1;
    uint64_t allow[2][P][P];
    for(int a=0;a<2;a++)for(int y=0;y<P;y++)for(int u=0;u<P;u++)allow[a][y][u]=full;
    for(int x=0;x<P;x++)for(int y=0;y<P;y++)if(chars[evalS(x,y,1)]<0)
        for(int a=0;a<2;a++)for(int u=0;u<P;u++)
            allow[a][y][u]&=~(1ULL<<((2*P*P-a*x*x-u*x)%P));
    for(int first=0;first<=2;first++){
        int a=first==0;
        for(int b=first==1;b<(first==0?P:(first==1?2:1));b++)
        for(int d=0;d<P;d++){
            int skip=!a&&chars[evalS(1,0,0)]<0;
            for(int x=0;x<P;x++)if((a*x*x+b*x+d)%P==0&&chars[evalS(x,1,0)]<0)skip=1;
            if(skip)continue;
            for(int c=first==2;c<(first==2?2:P);c++){
                uint64_t row[P];
                for(int y=0;y<P;y++)row[y]=allow[a][y][(b*y+c)%P];
                for(int e=0;e<P;e++){
                    uint64_t mask=row[0];
                    for(int y=1;y<P&&mask;y++){
                        int k=((d*y+e)*y)%P;
                        mask&=(row[y]>>k)|(row[y]<<(P-k));
                    }
                    while(mask){
                        int h=__builtin_ctzll(mask);
                        mask&=mask-1;
                        if((4*a*d*h+b*c*e-a*e*e-d*c*c-h*b*b)%P==0)continue;
                        int64_t q[6]={a,b,c,d,e,h};int sign;
                        if(test_conic(q,&sign)&&sign==1)printf("%d %d %d %d %d %d 1\n",a,b,c,d,e,h);
                    }
                }
            }
        }
    }
}
