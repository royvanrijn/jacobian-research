\\ A parity code and its translate, using only two-descent on the twists.
\\ Run with gp -q -f -s 256M bridge.gp in this directory.
E=ellinit([1,-1,1,-9,-8]);
X=[13,89,317,401];
T=[421,557,509,577];
Q=[79,487,3659,7];
answers=[0,0,0,1;0,1,1,0;1,0,1,1;1,1,0,0];
descent(D)={my(z=ellrank(elltwist(E,D),0));[z[2]+z[3],z[3]]};
checkprime(v,r)={if(!isprime(v)||v%4!=r||kronecker(v,431)!=-1,error("bad prime ",v))};
checkpair(u,v,m)={if(descent(u*if(v%4==1,v,-v))[1]!=2-2*m,error("edge ",u," ",v))};
{
for(i=1,4,checkprime(X[i],1);checkprime(T[i],1);checkprime(Q[i],3);
 for(j=i+1,4,checkpair(X[i],X[j],0));
 for(j=1,4,checkpair(X[i],T[j],bittest([8,4,12,4][j],i-1));
  checkpair(X[i],Q[j],i==2)));
}
{
for(i=1,4,
 for(j=1,4,
  D=-prod(k=1,4,X[k])*T[j]*Q[i];
  if(descent(D)!=[2,2*answers[i,j]],error("pairing ",D)));
 print(Q[i]," ",answers[i,]));
}
print("38 pair dimensions and 16 full twists verified.");
