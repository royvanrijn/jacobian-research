\\ Run with gp -fq research/arithmetic/hecke-slice-profiles/replay/visibility_433.gp
\\ Exact inputs for HECKE_ORDINARY_VISIBILITY.md. No database or analytic rank.
require(b, msg) = if(!b, error(msg));

reading(q, k, pts) = {
  my(n = 25*2^k, A, Z, row);
  require(isprime(q) && q % 433 && q % 7 && q % 2, "good prime");
  require(kronecker(-433,q) == -1 && kronecker(-7,q) == 1, "wrong Frobenius");
  A = ellinit([1,0,0,0,1],q);
  require(#polrootsmod(elldivpol(A,2),q) == 1, "expected a transposition");
  require((q + 1 - n)^2 <= 4*q && 16*q < 4^k, "Hasse interval");
  Z = apply(P -> ellmul(A,P,n/2), pts);
  require(Z[1] != [0] || Z[2] != [0], "no witness for exact depth");
  require(apply(T -> elladd(A,T,T), Z) == [[0],[0]], "wrong multiple");
  \\ Some point order contains 2^k. Hasse leaves just n as group order.
  require(ellcard(A) == n, "point count");
  row = apply(T -> T != [0], Z);
  print([q,q+1-n,k,row]);
  row
};

oddreading(q, a, i, pts) = {
  my(n=q+1-a, A, Z);
  require(isprime(q) && q%25 == 24 && a%25 == 0, "odd Frobenius");
  A = ellinit([1,0,0,0,1],q);
  require(ellcard(A) == n && valuation(n,5) == 2, "order at odd precision");
  Z = apply(P -> ellmul(A,P,n/25),pts);
  require(Z[3-i] == [0] && ellmul(A,Z[i],5) != [0] && ellmul(A,Z[i],25) == [0],
          "expected a unit and a strict class at 25");
  print([q,a,n,apply(T -> ellorder(A,T,n),Z)])
};

check() = {
  my(E=ellinit([1,0,0,0,1]),D=elltwist(E,-7),pts=[[0,1],[-1,1]],B,R);
  setrand(1);
  require(E.disc == -433 && ellglobalred(E)[1] == 433, "base");
  require(polisirreducible(elldivpol(E,2)) && ellap(E,2) == -1, "image and ordinary");
  require(ellap(E,433) == 1 && ellcard(E,7) == 11, "local conditions");
  require(apply(P -> ellisoncurve(E,P),pts) == [1,1], "points");
  require(D[1..5] == [-1,-2,0,0,-343] && ellglobalred(D)[1] == 433*49, "twist");
  require(ellcard(D,2) == 4 && ellap(D,433)^2 == 1, "twisted local data");
  B = [ellrank(E,0)[1..3],ellrank(D,0)[1..3]];
  require(B == [[2,2,0],[0,0,2]], "rank bounds and Cassels pairing");
  print(version(), "  ellrank first three entries ", B);
  R = [reading(26218571,20,pts),reading(13112443,19,pts)];
  require(R == [[1,0],[0,1]], "point basis");
  require(matrank(Mod(Mat([R[1]~,R[1]~]),2)) == 1, "repeated row control");
  require(ellap(E,5) == -4 && ellap(E,3) == -2 && kronecker(-8,5) == -1, "mod five");
  oddreading(191449,50,1,pts);
  oddreading(33749,175,2,pts);
  print("433 and twist -7 passed")
};

iferr(check(), err, print(err); quit(1))
quit(0)
