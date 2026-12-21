#!/usr/bin/env python3
"""Check the binary Selmer-line examples from equations with PARI/GP.

Run with Python 3 and gp (tested with PARI 2.15). No curve database or
rank input. The cycle tests both local components for all 16 subsets.
The output ranks use the local and global proof in the paper.
Matrices of (tau-1)/2 mod 2 have columns indexed by the nonzero points
P_i, in even-sum coordinates. Column i is the Kummer class of P_i
evaluated at local reciprocity of -1.
"""
import argparse
import json
import subprocess


COMMON = r"""
require(b,s)=if(!b,error(s));
line(j)=vector(3,i,i!=j);
dy(a)=vector(3,i,lift(subst(a,y,roots[i]))%8);
bits(a)=vector(3,i,dy(a)[i]%4==3);
prepare(f,N,r,u)={
  my(K=bnfinit(f),rs=polrootspadic(f,2,64));
  require(polisirreducible(f)&&K.disc==-N&&isprime(N),"field");
  require(K.no==1&&bnfcertify(K)==1,"class number");
  require(abs(bnfisunit(K,u)[1])==1&&nfeltnorm(K,u)==1,"unit");
  require(#rs==3&&#Set(r)==3,"dyadic splitting");
  roots=vector(3,i,select(t->lift(t)%32==r[i],rs)[1]);
  require(dy(u)==if(N==431,[5,7,3],[3,5,7]),"unit residues");
  return(K)
};
signbit(t)={
  my(b=t/2^valuation(t,2));
  require(padicprec(b,2)>=2&&valuation(b,2)==0,"precision at 2");
  return(lift(b)%4==3)
};
curve(v,N,a,kernel,d,b)={
  my(E=ellinit(v),aa,M,idx,img);
  require(ellglobalred(E)[1]==N&&E.disc==if(N==20623,-503*41^2,-N),"model");
  require(ellap(E,2)==-1&&if(N==20623,ellap(E,41)==1,1),"local signs");
  require(subst(elldivpol(E,2),x,Mod(a,K.pol))==0,"division polynomial");
  aa=vector(3,i,subst(a,y,roots[i]));
  idx=select(i->valuation(aa[i],2)<0,[1,2,3]);
  require(idx==[kernel]&&valuation(aa[kernel],2)==-2,"formal point");
  M=matrix(3,3,j,i,if(i==j,0,signbit(aa[i]-aa[j])));
  for(i=1,3,M[i,i]=sum(j=1,3,M[j,i])%2);
  require(lift(Mod(M,2)*[1,1,1]~)==[0,0,0]~,"linear on V");
  img=Set(vector(3,i,Vec(M[,i])));
  require(img==Set([[0,0,0],line(kernel)]),"inertia image");
  require(d!=[0,0,0]&&vecsum(d)==2,"global line");
  print([N,kernel,d,b,b+(line(kernel)==d)])
};
K=prepare(y^3-y-8,431,[24,13,27],13-6*y);
"""

GP = r"""
d=bits(13-6*y);
curve([1,0,0,0,-1],431,(y^2-1)/4,1,d,0)
curve([1,-1,1,-9,-8],431,(3*y^2+7*y)/8,2,d,0)
/* A four-cycle and a prime with diagonal one. Use the same division
   root as the first 431 curve. Do not use any Selmer rank as input. */
{
  my(Q=[73,79,239,743,7],n=#Q,P,Z,u=13-6*y,a=(y^2-1)/4);
  my(w=[9-4*y,2*y+3,2*y^2+2*y-13,4*y+7,2*y^2+4*y+7],e=[0,1,0,0,1]);
  my(delta=3*a^2+a/2, M, H, J, nr, ct, oddpart);
  require(nfeltnorm(K,delta)==431/16,"division derivative");
  P=vector(n,i,idealprimedec(K,Q[i]));
  Z=vector(n,i,Q[i]*w[i]*u^e[i]);
  for(i=1,n,
    my(q=Q[i],p=P[i],h=nfmodpr(K,delta,P[i][1]));
    require(isprime(q)&&#p==2&&p[1].f==1&&p[2].f==2,"reflection");
    require(nfeltnorm(K,w[i])==q&&nfeltnorm(K,Z[i])==q^4,"global norms");
    require(idealval(K,Z[i],p[1])==2&&idealval(K,Z[i],p[2])==1,"ramification");
    require(bits(Z[i])==[0,0,0],"strict dyadic class");
    require(nfmodpr(K,u,p[2])^((q^2-1)/2)==1,"old class localisation");
    require(h^((q-1)/2)==if(i==5,-1,1),"quadratic obstruction"));
  M=matrix(n,n,i,j,
    my(q=Q[i],aij=Z[j]/if(i==j,q,1),t=nfmodpr(K,aij,P[i][2]));
    require(t!=0,"strip uniformizer");
    t^((q^2-1)/2)!=1);
  require(M==M~&&M[5,5]==1,"reciprocity and diagonal control");
  H=vecextract(M,15,15);
  require(H==[0,1,0,1;1,0,1,0;0,1,0,1;1,0,1,0],"cycle");
  /* Directly test the two local components on every candidate,
     including the empty support and the choice of unit. */
  ct=vector(16);
  for(mask=0,15,
    my(I=select(i->bittest(mask,i-1),[1,2,3,4]),count=0);
    for(sub=0,15,if(bitand(sub,mask)==sub,
      for(l=0,1,
        my(z=u^l*prod(i=1,4,if(bittest(sub,i-1),Z[i],1)),ok=1);
        if(bits(z)!=[0,0,0],next);
        for(k=1,#I,
          my(i=I[k],q=Q[i],m=bittest(sub,i-1));
          if(nfmodpr(K,z/q^(2*m),P[i][1])^((q-1)/2)!=1,ok=0);
          if(nfmodpr(K,z/q^m,P[i][2])^((q^2-1)/2)!=1,ok=0));
        count+=ok)));
    nr=if(mask,#I-matrank(Mod(vecextract(H,mask,mask),2)),0);
    require(count==2^nr,"strict order and nullity");
    ct[mask+1]=nr);
  print("431 cycle, strict dimensions by subset mask: ",ct)
}
u=5*y^2+y-9;
K=prepare(y^3-y^2+2*y+8,503,[4,26,3],u);
w=y^2+5*y+5; z=-41*w;
require(subst(x^3-13*x-20,x,Mod((y^2-3*y+2)/2,K.pol))==0,"503 generator");
require(nfeltnorm(K,w)==-41&&nfeltnorm(K,z)==41^4,"41 norms");
require(dy(z)==[7,5,3]&&bits(z)==bits(u),"second global class");
pr=idealprimedec(K,41);
require(#pr==2&&pr[1].f==1&&pr[2].f==2&&pr[1].e==1,"transvection");
require(idealval(K,z,pr[1])==2&&idealval(K,z,pr[2])==1,"independent");
require(subst(K.pol,y,Mod(-9,41))==0,"fixed root");
for(i=1,2,require(nfmodpr(K,[u,w][i],pr[2])^((41^2-1)/2)==1,"split condition"))
d=bits(u);
curve([1,0,0,-210,-1189],503,9*y^2/4-11*y/2+4,3,d,0)
curve([1,1,1,20,36],20623,3*y^2/8+11*y/8-1/2,2,d,1)
E=ellinit([1,0,1,-5,-5]);
require(ellglobalred(E)[1]==2351&&ellap(E,11)%2==0,"2351 model");
require(Mod(elldivpol(E,2)-4*(x+2)*(x+4)*(x+8),11)==0,"Frobenius at 11")
print("2351 at 11: split completely")
"""

EXPECTED = """[431, 1, [0, 1, 1], 0, 1]
[431, 2, [0, 1, 1], 0, 0]
431 cycle, strict dimensions by subset mask: [0, 1, 1, 0, 1, 2, 0, 1, 1, 0, 2, 1, 0, 1, 1, 2]
[503, 3, [1, 0, 1], 0, 0]
[20623, 2, [1, 0, 1], 1, 2]
2351 at 11: split completely"""


# The search reads existing columns at fresh primes. After constructing
# the new column, test it in the reverse direction at every earlier prime.
SEARCH = r"""
n=#target; u=13-6*y; a=(y^2-1)/4; delta=3*a^2+a/2;
Q=vector(n); Z=vector(n); places=vector(n);
reading(z,P)={
  my(q=P.p,t=nfmodpr(K,z,P));
  require(t!=0,"nonunit at reading");
  return(t^((q^P.f-1)/2)!=1)
};
{
  my(q=1,P,w,z,found);
  for(i=1,n,
    found=0;
    while(!found,
      q=nextprime(q+1);
      if(q>bound,error("search limit exceeded at vertex ",i));
      if(q==2||kronecker(-431,q)!=-1,next);
      P=idealprimedec(K,q);
      require(#P==2&&P[1].f==1&&P[2].f==2,"reflection");
      if(reading(u,P[2])||reading(delta,P[1]),next);
      found=1;
      for(j=1,i-1,if(reading(Z[j],P[2])!=target[i][j],found=0;break)));
    require(isprime(q),"prime");
    w=lift(nfbasistoalg(K,bnfisprincipal(K,P[1])[2]));
    if(nfeltnorm(K,w)<0,w=-w);
    z=q*w;
    if(bits(z)!=[0,0,0],z*=u);
    require(bits(z)==[0,0,0]&&nfeltnorm(K,z)==q^4,"strict class");
    require(idealval(K,z,P[1])==2&&idealval(K,z,P[2])==1,"valuations");
    Q[i]=q; Z[i]=z; places[i]=P);
  print(Q);
  print(vector(n,i,vector(n,j,
    reading(Z[j]/if(i==j,Q[i],1),places[i][2]))));
  print(vector(n,i,vector(3,j,polcoef(lift(Mod(Z[i],K.pol)),j-1,y))))
}
"""


TRANSITIONS = r"""
/* Each prime contributes a cubic class z, a dyadic vector and two
   places. Neither the rank transition nor the graph law is an input. */
u=13-6*y;
vertex(q)={
  my(P=idealprimedec(K,q),w,z);
  require(#P==2&&P[1].f==1&&P[2].f==2,"reflection");
  w=lift(nfbasistoalg(K,bnfisprincipal(K,P[1])[2]));
  if(nfeltnorm(K,w)<0,w=-w);
  z=q*w;
  require(nfeltnorm(K,z)==q^4&&idealval(K,z,P[1])==2&&idealval(K,z,P[2])==1,"norm and valuations");
  return([q,P,z,bits(z)])
};
localbit(v,z,m)={
  my(q=v[1],x=nfmodpr(K,z/q^(2*m),v[2][1]),t=nfmodpr(K,z/q^m,v[2][2]));
  require(x!=0&&t!=0,"local unit");
  x=x^((q-1)/2); t=t^((q^2-1)/2);
  require((x==1)==(t==1),"norm on the two local units");
  return(x!=1)
};
state(T)={
  my(n=#T,U=matrix(3,n+1,i,j,if(j==1,bits(u)[i],T[j-1][4][i])));
  my(R=matrix(n,n+1,i,j,localbit(T[i],if(j==1,u,T[j-1][3]),i==j-1)));
  my(H=if(n,matker(Mod(R,2)),Mod(matid(1),2)),J=U*H);
  require(matrank(J)==1,"one global line");
  my(d=select(i->J[i,]==0,[1,2,3]));
  require(#d==1,"line index");
  return([matsize(H)[2]-1,d[1]])
};
{
  my(Q=[[],[73],[73,239],[7],[13],[7,13],[7,73]],n=#Q);
  my(T=vector(n,i,apply(vertex,Q[i])),s=vector(n,i,state(T[i])));
  my(ct=matrix(n,5),v,e,j);
  forprime(q=3,99999,if(kronecker(-431,q)!=-1,next);
    v=vertex(q);
    for(i=1,n,if(setsearch(Set(Q[i]),q),next);
      e=state(concat(T[i],[v]));
      require(abs(e[1]-s[i][1])<=1,"dimension jump");
      if(e[1]!=s[i][1],require(e[2]==s[i][2],"line on jump"));
      j=if(e[1]==s[i][1],e[2]+1,if(e[1]<s[i][1],1,5));
      ct[i,j]++));
  for(i=1,n,print([Q[i],s[i],Vec(ct[i,])]))
}
"""

TRANSITION_COUNTS = [
    [[], [0, 1], [0, 1204, 1153, 1220, 1215]],
    [[73], [1, 1], [2388, 602, 585, 620, 596]],
    [[73, 239], [2, 1], [3578, 303, 294, 317, 298]],
    [[7], [0, 1], [0, 1205, 1204, 1169, 1213]],
    [[13], [0, 2], [0, 1174, 1187, 1237, 1193]],
    [[7, 13], [0, 2], [0, 1223, 1186, 1188, 1193]],
    [[7, 73], [1, 1], [2388, 604, 609, 596, 593]],
]


def matrix_state(rows, v):
    """Count classes in each dyadic fibre directly from the two equations."""
    fibres = [0] * 4
    for x in range(1 << len(rows)):
        y = sum(((r & x).bit_count() & 1) << i for i, r in enumerate(rows))
        bit = (v & x).bit_count() & 1
        if not y:
            fibres[bit] += 1
        if y == v:
            fibres[bit + 2] += 1
    k = fibres[0]
    if k & (k - 1) or sorted(fibres[1:]) != [0, 0, k]:
        raise ArithmeticError((rows, v, fibres))
    return k.bit_length() - 1, fibres.index(k, 1)


def check_borders(rows=(), v=0):
    """Try every symmetric matrix and extra row up through size four."""
    n = len(rows)
    b, line = matrix_state(rows, v)
    total = 0
    counts = [0] * 5
    for w in range(1 << n):
        top = tuple(r | (((w >> i) & 1) << n) for i, r in enumerate(rows))
        for z in range(2):
            new = top + (w | (z << n),)
            for e in range(2):
                new_v = v | (e << n)
                h, d = matrix_state(new, new_v)
                if h == b:
                    counts[d] += 1
                elif abs(h - b) == 1 and d == line:
                    counts[0 if h < b else 4] += 1
                else:
                    raise ArithmeticError((rows, v, w, z, e, h, d))
                total += 1
                if n < 3:
                    total += check_borders(new, new_v)
    unit = 1 << (n - b)
    if counts != [(1 << (n + 2)) - 4 * unit] + [unit] * 4:
        raise ArithmeticError((rows, v, counts))
    return total


def gp(script):
    run = subprocess.run(["gp", "-fq", "-s", "256M"], input=script, text=True,
                         capture_output=True, check=True)
    if run.stderr:
        raise SystemExit(run.stderr)
    return run.stdout.strip()


def realize(rows, bound):
    n = len(rows)
    if not n or any(len(row) != n or set(row) - {"0", "1"} for row in rows):
        raise ValueError("expected a square binary adjacency matrix")
    target = [list(map(int, row)) for row in rows]
    if any(target[i][i] or target[i] != list(col)
           for i, col in enumerate(zip(*target))):
        raise ValueError("expected a symmetric matrix with zero diagonal")
    setup = COMMON + f"target={target}; bound={int(bound)};\n"
    primes, matrix, classes = map(json.loads, gp(setup + SEARCH).splitlines())
    if (len(primes) != n or primes != sorted(set(primes)) or
            primes[-1] > bound or matrix != target):
        raise ValueError("constructed primes do not realize the requested graph")
    return dict(primes=primes, adjacency=matrix, classes_in_power_basis=classes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--transitions", action="store_true",
                      help="count fresh transvection primes below 100000 at level 431")
    mode.add_argument("--graph", help="comma-separated adjacency rows, e.g. 010,101,010")
    parser.add_argument("--limit", type=int, default=1_000_000,
                        help="largest prime to try in graph mode")
    args = parser.parse_args()
    if args.transitions:
        print("Verified symmetric borders:", check_borders())
        rows = list(map(json.loads, gp(COMMON + TRANSITIONS).splitlines()))
        if rows != TRANSITION_COUNTS:
            raise SystemExit(f"transition counts changed: {rows}")
        print("prefix | strict dimension, line | fall, holds by line 1/2/3, rise")
        for prefix, state, counts in rows:
            print(prefix, state, counts, sep=" | ")
        return
    if args.graph is not None:
        try:
            result = realize(args.graph.split(","), args.limit)
        except ValueError as exc:
            parser.error(str(exc))
        print(json.dumps(result))
        return
    result = gp(COMMON + GP)
    if result != EXPECTED:
        raise SystemExit(result)
    if realize(["0101", "1010", "0101", "1010"], 743)["primes"] != [73, 79, 239, 743]:
        raise SystemExit("four-cycle search mismatch")
    print("[conductor, connected index, global vector, strict dimension, Selmer dimension]")
    print(result)


if __name__ == "__main__":
    main()
