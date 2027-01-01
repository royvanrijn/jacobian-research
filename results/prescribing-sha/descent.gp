E=ellinit([1,-1,1,-9,-8]);
if(E.disc!=-431,error("discriminant"));
F=x^3-x-8;
K=nfinit(F);
if(K.disc!=-431,error("cubic field"));
if(norm(Mod(13-6*x,F))!=1,error("unit"));
for(i=1,3,h=[x-2,(x^2-x-2)/2,(x^2-3*x+2)/2][i];if(norm(Mod(h,F))!=2,error("generator")));
roots2=polrootspadic(F,2,16);
{
for(i=1,3,t=roots2[i];idx=lift(t)%32;
 j=if(idx==24,1,if(idx==13,2,if(idx==27,3,error("root"))));
 if(lift(13-6*t)%8!=[5,7,3][j],error("unit residues"));
 for(k=1,3,h=[0,2,6][k]-(3*t^2+7*t)/8;
  if(valuation(h,2)!=[0,-2,0][j]||lift(h/2^valuation(h,2))%8!=[7,5,3;1,5,5;5,5,1][k,j],error("local class"))));
}
desc(D)={my(z=ellrank(elltwist(E,D),0));[z[2]+z[3],z[3]]};
{
for(i=1,3,p=[73,181,193][i];
 for(j=1,6,t=[13*137,13*p,137*p,-13*367,-137*367,-p*367][j];
  if(desc(t)[1]!=if(j==6,0,2),error("row ",p," ",t)));
 if(desc(-13*137*p*367)!=[2,2],error("first pairing ",p));
 print("Third prime ",p," checked at 367"));
}
if(desc(-13*137*181*487)!=[2,0],error("survivor"));
