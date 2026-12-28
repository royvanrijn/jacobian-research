\\ PARI/GP 2.15.4. No class number or class group oracle.
require(b,why) = if(!b,error(why));
D=378299145286766059274522169812658966292;
q=196375809688292829164869970064773;
m=401*1201*q;
pr=[401,1201,q];
form(k,a,b) = {
  my(c=(b^2+k*D)/(4*a));
  require(a>0 && denominator(c)==1 && gcd([a,b,c])==1,"invalid form");
  qfbred(Qfb(a,b,c))
};
\\ First two coefficients from Gu, Table 1, and (X,Y,Z) from Table 2 and ICARM 5643.
F=[[3438840095223238222, -2137029132045481094],\
   [4533355509753942878, 512034498715170802],\
   [3947259570567348317, 2224331228864408116],\
   [5902844005694117102, -3158560150629505466],\
   [1078946488733950742, -244650382726081834],\
   [8996728632257655857, 4793410373925379734],\
   [6080259579201778094, 3355595380517291602],\
   [489943774046904221, 76765684134896490],\
   [461523792209211037, 97806519496116802]];
P=[[8162915944381, 12869422621214378007, 1],\
   [9151252868222, 19699656153903607766, 1],\
   [15093639769381, 55320006312412878243, 1],\
   [16184890929622, 62139715742645954334, 1],\
   [20207654354198, 88732644802937807710, 1],\
   [24275217505822, 118011656914353621366, 1],\
   [28651708182557, 152126500237602721799, 1],\
   [47633119169782, 328172445211044628926, 1],\
   [31346091608417, 81171532865226985745, 2],\
   [69290581685782, 238530510516497459930, 3],\
   [110571417729313, 1152232292494470349647, 2],\
   [131142139137382, 1406995598840489495990, 3],\
   [510076907513393, 11518976032506035547863, 2],\
   [181831203796486, 317625235879899954234, 5],\
   [4943870608243438, 347327414315857630072630, 9],\
   [4557248881734958, 292431326704347529169958, 17],\
   [118018360205717254, 25949944832357170138878746, 117],\
   [3416368473924489833, 5212565388425722517353365323, 568]];
point_class(row) = {
  my(X=row[1],Y=row[2],Z=row[3],u);
  require(X^3==Y^2+D*Z^6 && Z>0 && gcd(X,Z)==1,"Mordell point");
  if(X%2,u=lift(Mod(Y,X)/(2*Z^3)),
    require(X%4==2 && Y%2==0,"even point");
    u=lift(Mod(Y/2,X/2)/Z^3); if(u%2==0,u+=X/2));
  require((2*Z^3*u-Y)%X==0 && (u^2+m)%X==0,"ideal basis");
  form(1,X,2*u)
};
verify_basis() = {
  my(A=vector(9,i,point_class(P[i])),one=form(1,1,0),H=Map(),a,v,C);
  for(i=1,9,require(A[i]^3==one && A[i]!=one,"order three"));
  for(n=0,3^9-1,
    v=vector(9,i,(n\3^(i-1))%3);
    a=one; for(i=1,9,if(v[i],a=qfbred(a*A[i]^v[i])));
    mapput(H,Vec(a),v));
  require(#H==3^9,"class relation");
  C=matrix(9,9,i,j,mapget(H,Vec(form(1,F[i][1],F[i][2])))[j]);
  require(matrank(Mod(C,3))==9,"Gu basis");
  print("Table 1 in Table 2 coordinates"); for(i=1,9,print(C[i,]));
  require(lift(Mod(1,9)*lift((P[1][2]+2*Mod(x,x^2+m))^8))==1+6*x,"inert test");
};
verify_group(k) = {
  my(g,N,one=form(k,1,0),I,J,H,A,S,h);
  if(k==1,g=form(k,13399,-5904); N=104987389552116,
    g=form(k,14843674429858921043,13176085324570883882); N=2916085384588263252);
  require(g^N==one && N%8==4 && valuation(N,3)==1,"order multiple");
  my(f=factor(N)[,1]);
  for(i=1,#f,require(isprime(f[i]) && g^(N/f[i])!=one,"order"));
  I=form(k,401,0); J=form(k,2,2*(2-k));
  require(I^2==one && J^2==one,"ambiguous forms");
  H=[g,I,J];
  S=matrix(3,3,i,j,A=Vec(H[i]);kronecker(if(A[1]%pr[j],A[1],A[3]),pr[j]));
  require(prod(i=1,3,prod(j=1,3,S[i,j]))!=0,"symbol domain");
  require(matrank(Mod(matrix(3,3,i,j,(1-S[i,j])/2),2))==3,"genus characters");
  h=4*N*if(k==1,3^8,1);
  require((3*314*h)^2>if(k==1,133,399)^2*k*D,"class number threshold");
  print("multiplier ",k,", h = ",h,", group generator order = ",N,", symbols = ",S);
};
verify_partner() = {
  my(X=15345591179242912059,Y=38002295055619112283374826773,Z=3386715265);
  require(Y^2+2*m*Z^2==X^3 && gcd(Y,Z)==1,"partner virtual unit");
  require((-2*m)%9==4 && (Y+2*Z)%9==4,"split test");
};
verify_rank() = {
  my(B=matrix(0,18),v,roots,t);
  for(i=1,18,my([X,Y,Z]=P[i]);require(X^3==Y^2+D*Z^6 && Z>0,"point"));
  forprime(p=5,500,
    if(D%p==0,next);
    roots=polrootsmod(x^3-D,p);
    for(j=1,#roots,
      t=lift(roots[j]);
      v=vector(18,i,kronecker(P[i][1]-t*P[i][3]^2,p));
      if(prod(i=1,18,v[i]),B=matconcat([B;vector(18,i,(1-v[i])/2)]))));
  require(matrank(Mod(B,2))==18,"mod 2 independence");
  print(matsize(B)[1]," residue rows of rank 18");
};
run() = {
  require(D==4*m && m%12==1 && prod(j=1,3,isprime(pr[j])),"factorization");
  verify_rank();
  verify_basis(); verify_group(1); verify_group(2); verify_partner();
  print("form, point, local and threshold checks passed");
};
iferr(run(),err,print(err);quit(1));
quit(0);
