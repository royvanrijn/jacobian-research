"""Exact cubic and quartic norm checks and the norm used at 7223.

Run with Python 3 and PARI/GP 2.15.4. No Hecke input. At a dyadic
place we print the odd unit part modulo 8 after the valuation.
"""

import json
import subprocess

GP = r"""
bits(a)={my(v=valuation(a,2));if(padicprec(a,2)<v+3,error("prec"));[v,lift(a/2^v)%8]};
atz(a,r)=subst(lift(a),y,r);
bit(a,l)={my(z=nfmodpr(L,a,l));if(!z,error("nonunit"));if(z^((l.p^l.f-1)/2)==1,0,1)};
P=y^3-13*y-20;z=5*y^2-11*y-43;un=-8*y^2+14*y+83;p=503;q=193;
{
K=bnfinit(P,1);
z=Mod(z,P);A=-p*z; B=nfeltnorm(K,z)*z;
if(!isprime(p)||!isprime(q)||kronecker(-p,q)!=-1||kronecker(3,q)!=1,error("primes"));
if(K.disc!=-p||!bnfcertify(K)||K.no!=1||nfeltnorm(K,z)!=-q||denominator(nfalgtobasis(K,z))!=1,error("cubic"));
if(nfeltnorm(K,un)!=-1||abs(bnfisunit(K,Mod(un,P))[1])!=1,error("unit"));
C=Mod(4237847802415518612135*y^2 - 11481029635651546062569*y - 15809129506855159330956,P)/2;
H=Mod(51928439944410878261905*y^2 - 66587933920523070294591*y - 322417881635197111614370,P)/1006;
if(C^2-A*H^2!=B||denominator(nfalgtobasis(K,2*C))!=1,error("cubic norm"));
roots=polrootspadic(P,2,200);L=K;
l=select(t->t.f==2,idealprimedec(K,q))[1];r0=select(t->t.e==2,idealprimedec(K,p))[1];
if(bit(2*C,l)||!bit(un,l)||bit(z,l)||bit(z,r0),error("normalization or moving correction"));
print(select(t->idealprimedec(K,t)[1].f==3,[3,5,7,11,13]));
for(i=1,3,
  r=roots[i];
  print([bits(atz(un,r)),bits(atz(z,r)),vector(2,j,if(bits(atz(z,r))[2]==1,bits(atz(C,r)+(-1)^j*atz(H,r)*sqrt(atz(A,r))),bits(2*atz(C,r)+2*(-1)^j*sqrt(atz(B,r)))))]))
}
{
for(k=1,2,
  if(k==1,
    T=y^6+11*y^4-32*y^3+156*y^2-176*y+256;
    C=Mod(-221513627759/96*y^5 + 617440008929/48*y^4 - 1291280646267/32*y^3 + 3239090030855/48*y^2 - 864269735797/12*y + 133923016633/3,T);H=Mod(26102574349/288*y^5 - 407973656275/144*y^4 + 1126314080849/96*y^3 - 5058028612117/144*y^2 + 1705316571983/36*y - 490312286000/9,T),
    P=y^3+y^2-18*y-40;z=71*y^2+403*y+607;un=363*y^2-611*y-5083;p=1607;q=11;
    T=y^6-4*y^5+41*y^4-202*y^3+1000*y^2-2368*y+4096;
    C=Mod(-5451429052803052385541158544899443537/6464*y^5 + 34619748755094526772048368247475121655/1616*y^4 - 941763836220917484416934851883016184169/6464*y^3 + 2009037031301288590385767414413011018889/3232*y^2 - 1136062835524025113092789744711067369247/808*y + 189976730841937250445860072054803222078/101,T);H=Mod(-80084250656385970137001479651812374595/6464*y^5 + 171464478623693481021848665234192796225/1616*y^4 - 3482665303513091169346024776004369499019/6464*y^3 + 4784815024092933810486168032300278752515/3232*y^2 - 2031831698394865732569975671490914852449/808*y + 139676172956791473741623277672663271241/101,T));
  L=bnfinit(T,1);
  RR=nfroots(L,subst(P,y,x));XX=vector(3,i,subst(lift(z),y,RR[i]));U=vector(3,i,subst(un,y,RR[i]));
  if(!bnfcertify(L)||L.no%2==0||#RR!=3||matdet(matrix(3,3,i,j,bnfisunit(L,U[j])[i]))%2==0,error("closure"));
  A=XX[3];B=XX[2];
  if(C^2-A*H^2!=B||denominator(nfalgtobasis(L,2*C))!=1,error("quartic norm"));
  h=if(k==1,1,(-RR[3]^2+3*RR[3]+8)/2);
  if(denominator(nfalgtobasis(L,h))!=1||abs(nfeltnorm(L,h))!=if(k==1,1,4),error("correction"));
  l=select(t->idealval(L,XX[1],t)==1,idealprimedec(L,q))[1];
  if(l.f!=2||bit(A,l)||bit(B,l)||bit(U[1],l)||!bit(U[2],l)||!bit(U[3],l),error("prime"));
  g=nfmodpr(L,h,l)*(nfmodpr(L,C,l)+nfmodpr(L,H,l)*sqrt(nfmodpr(L,A,l)));
  if(g^((q^2-1)/2)!=1,error("Frobenius square"));
  roots=polrootspadic(T,2,240);if(#roots!=6,error("dyadic places"));
  for(i=1,6,
    r=roots[i];
    print([vector(3,j,bits(atz(U[j],r))[2]),vector(3,j,bits(atz(XX[j],r))[2]),vector(2,j,bits(atz(h,r)*if(bits(atz(A,r))[2]==1,atz(C,r)+(-1)^j*atz(H,r)*sqrt(atz(A,r)),2*(atz(C,r)+(-1)^j*sqrt(atz(B,r))))))]))
)
}
P=y^3-y^2-2*y-32;K=bnfinit(P,1);
{
un=Mod(-454909*y^2+3111411*y-5262795,P);
C=Mod(479*y^2+1719*y-13316,P)/2;H=Mod(-8077*y^2-20833*y+193758,P)/466;
if(K.disc!=-7223||!bnfcertify(K)||K.no!=1||nfeltnorm(K,un)!=-1||abs(bnfisunit(K,un)[1])!=1,error("7223"));
if(C^2-233*H^2!=-un||denominator(nfalgtobasis(K,2*C))!=1,error("7223 norm"));
roots=polrootspadic(P,2,120);
for(i=1,3,r=roots[i];print([bits(atz(un,r)),vecsort(vector(2,j,bits(atz(C,r)+(-1)^j*atz(H,r)*sqrt(233+O(2^120)))))]))
}
"""


def main():
    job = subprocess.run(
        ["gp", "-fqs", "512M"], input=GP, text=True, capture_output=True, check=True
    )
    if job.stderr:
        raise ValueError(job.stderr)
    rows = [json.loads(line) for line in job.stdout.splitlines()]
    assert len(rows) == 19 and rows[0] == [3, 7, 11, 13]
    assert sorted(rows[1:4]) == [
        [[0, 1], [0, 7], [[10, 7], [2, 1]]],
        [[0, 3], [0, 1], [[0, 3], [0, 5]]],
        [[0, 5], [0, 1], [[0, 3], [0, 5]]],
    ]
    for n, subset, exc, expected in [
        (97079, rows[4:10], 7, 3),
        (17677, rows[10:16], 3, 7),
    ]:
        assert len({tuple(a) for a, b, w in subset}) == 6
        for a, b, w in subset:
            assert sorted(a) == [1, 3, 5] and b == [exc if z == 1 else 1 for z in a]
            assert all(v % 2 == 0 for v, z in w)
            if a[0] == 1:
                assert w == [[0, expected], [0, expected]]
        print(n, "corrected fourth bit", int(expected in (3, 5)))
    assert sorted(rows[-3:]) == [
        [[0, 5], [[0, 1], [0, 3]]],
        [[0, 5], [[0, 5], [0, 7]]],
        [[0, 7], [[0, 7], [0, 7]]],
    ]
    print("7223: opposite lower readings against -2")


if __name__ == "__main__":
    main()
