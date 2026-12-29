\\ eight_torsion_four_selmer.gp
\\ First Cassels-Tate pairings on common quadratic twists of E = [1,-1,1,-9,-8] (conductor 431) and the curve
\\ A = E_0 of Bruin-Fisher, Lemma 6.1 (t = 0), which has A[4] = E[4] and A[8] != E[8].
\\ Usage, from this directory (PARI/GP 2.15.4, a few minutes):
\\   nice -n 19 gp -q eight_torsion_four_selmer.gp < /dev/null 2>&1 | grep -v Warning > ../data/eight_torsion_four_selmer.txt
\\ Notation. ellrank returns [r, R, s, points]; with no rational 2-torsion, dim Sel_2 = R + s, the first
\\ Cassels-Tate pairing on Sel_2 has rank s and radical of dimension R, and Sel_4 = (Z/4)^R + (Z/2)^s.
\\ Rows are [dim Sel_2(E^d), rank b_E, dim Sel_2(A^d), rank b_A].
\\ Predictions fixed before the first run of each part (HECKE_EIGHT_TORSION_FOUR_SELMER.md):
\\  P1. For a split prime p with both Selmer dimensions 2 and three-cycle primes q, all locally square at
\\      2, 61, 431, 8689 and q square at p: whether rank b_E = rank b_A on the twist by pq depends only on p,
\\      and both values of rank b_E occur.
\\  P2. For d0 a product of two primes of the kind "differ" with both Selmer dimensions 4: on the twists by d0*q,
\\      whenever one rank is 0 the other is 4.
default(parisize, "2G");
print(version());
E = ellinit([1,-1,1,-9,-8]);
\\ ---- the pair
{my(Es = ellinit([-139,-634]), g = (2536*x+19321)*(x^3-139*x-634), a, b, c, d, e, I, J, A4 = -139, B4 = -634, gam0, dd);
 print("y^2 = x^3-139x-634 is the curve [1,-1,1,-9,-8]: ", ellminimalmodel(Es)[1..5] == E[1..5]);
 gam0 = A4^2/(4*B4);   \\ gamma(0) of Lemma 6.1
 print("Lemma 6.1 at t=0: -f(0)(x-gamma(0)) f(x) = (1/4)(2536x+19321) f(x): ",
       -B4*(x-gam0)*(x^3+A4*x+B4) == g/4, ";  d(0) = -A^3-8B^2 = ", -A4^3-8*B4^2, " (nonzero, so t=0 is not a cusp)");
 a=polcoef(g,4); b=polcoef(g,3); c=polcoef(g,2); d=polcoef(g,1); e=polcoef(g,0);
 I = 12*a*e-3*b*d+c^2; J = 72*a*c*e+9*b*c*d-27*a*d^2-27*e*b^2-2*c^3;
 A = ellinit(ellminimalmodel(ellinit([-27*I,-27*J])));
 print("A = Jacobian of y^2 = (2536x+19321)(x^3-139x-634), minimal model ", A[1..5]);
 print("conductor of A: ", ellglobalred(A)[1], " = ", factor(ellglobalred(A)[1])~, ";  [p, Kodaira, a_p]: ",
       vector(3, i, my(p=[61,431,8689][i]); [p, elllocalred(A,p)[2], ellap(A,p)]));
 print("#E(F_7), #A(F_7): ", 8-ellap(E,7), " ", 8-ellap(A,7), ";  a_19(E), a_19(A): ", ellap(E,19), " ", ellap(A,19));}
{my(n=0, b4=0, b8=0, NA=ellglobalred(A)[1]);
 forprime(p=3, 20000, if((2*431*NA)%p==0, next); n++; my(dl=ellap(E,p)-ellap(A,p)); if(dl%4, b4++); if(dl%8, b8++));
 print("good primes below 20000: ", n, "; a_p(E) != a_p(A) mod 4 at ", b4, "; mod 8 at ", b8);}
f = x^3-x-8;
print("2-division fields: ", polredabs(elldivpol(E,2)), " ", polredabs(elldivpol(A,2)));
loc(d) = (d%8==1) && kronecker(d,61)==1 && kronecker(d,431)==1 && kronecker(d,8689)==1;
typ(p) = #polrootsmod(f,p);
dat(d) = {my(rE = ellrank(elltwist(E,d)), rA = ellrank(elltwist(A,d)));
  [rE[2]+rE[3], rE[3], rA[2]+rA[3], rA[3]]};
print("d=1: ", dat(1));
SP = List(); TC = List();
forprime(p=5, 120000, if(!loc(p), next); if(typ(p)==3 && p<22000, listput(SP,p)); if(typ(p)==0, listput(TC,p)));
\\ ---- single split primes
print("split primes p < 22000, locally square: [p, row]");
good = List();
{for(i=1, #SP, my(p=SP[i], D=dat(p)); print("  ", p, " ", D); if(D[1]==2 && D[3]==2, listput(good,p)));}
\\ ---- P1
{my(bad=0, tot=0);
 for(i=1, #good, my(p=good[i], cnt=0, pat=-1, seen=[0,0]);
   for(j=1, #TC, my(q=TC[j], D, x); if(kronecker(q,p)!=1, next); cnt++; if(cnt>10, break);
     D = dat(p*q); tot++;
     if(D[1]!=2 || D[3]!=2, print("  p=", p, " q=", q, " dimension changed ", D); bad++; next);
     x = (D[2]!=D[4]); if(pat<0, pat=x); if(x!=pat, bad++); seen[D[2]/2+1]++);
   print("  P1 base p=", p, ": ", if(pat, "differ", "agree"), " at all 10 q;  rank b_E = 0 at ", seen[1], ", = 2 at ", seen[2]));
 print("P1: ", tot, " twists, violations ", bad);}
\\ ---- P2
{print("rows at d = p for the primes of the P2 bases, [p, roots of f mod p, locally square, row]: ",
      vector(6, i, my(p=[17921,114217,35521,115793,106121,106921][i]); [p, typ(p), loc(p), dat(p)]));}
{my(L=[[17921,114217],[35521,115793],[106121,106921],[106121,115793]], bad=0, hits=0, tot=0);
 for(i=1, #L, my(d0=L[i][1]*L[i][2], D0=dat(d0), cnt=0);
   print("  P2 base d0 = ", L[i][1], "*", L[i][2], " = ", d0, ": ", D0);
   for(j=1, #TC, my(q=TC[j], D); if(kronecker(q,L[i][1])!=1 || kronecker(q,L[i][2])!=1, next); cnt++; if(cnt>60, break);
     D = dat(d0*q); tot++;
     if(D[1]!=4 || D[3]!=4, bad++; print("    q=", q, " dimension changed ", D); next);
     if(D[2]==0 || D[4]==0, hits++; print("    q=", q, " ", D); if(D[2]+D[4]!=4, bad++))));
 print("P2: ", tot, " twists, ", hits, " with a zero pairing, violations ", bad);}
