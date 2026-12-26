# Counting arithmetic progressions of powerful numbers

Let \(A_k(X)\) count \(a,d\in\mathbb Z_{>0}\) with \(a+(k-1)d\le X\)
and every \(a+id\), \(0\le i<k\), powerful. This means no prime occurs
to exponent one. We include 1. For each fixed \(k\ge4\) and every
\(\varepsilon>0\),
\[
 A_k(X)=C_k X^{1/2}-B_k X^{1/3}
         +O_{k,\varepsilon}(X^{3/11+\varepsilon}),\qquad C_k,B_k>0. \tag{1}
\]
Both constants are absolutely convergent series given below. In particular
the error after the first term alone has exact order \(X^{1/3}\).
With the additional restriction \(\gcd(a,d)=1\) the count is
\(O_\varepsilon(X^\varepsilon)\), also an upper bound under pairwise
coprimality.
The [paper, equation (2)](../../unpublished/powerful-progressions/paper.pdf#page=2)
takes the joint radical estimate from OpenAI's Lean development. All the
asymptotic results may also be read conditionally on that estimate.
Only ordinary \(abc\) is needed from it in the coprime case.
The main estimate also uses Dujella's bound
and classical inputs. The [quarter-power refinement](#quarter-power-refinement)
uses the same joint radical theorem together with two imported results on
curves and number fields. In fact (1) holds with error
\(O_\varepsilon(X^{1/4+\varepsilon})\) uniformly for \(k\ge4\), with
[exponentially summable errors and an exact-length formula](#summing-over-progression-lengths).
The manuscript retains its original hypotheses. The bounded-degree
argument and all-length results below are separate written proofs.

[Bajpai, Bennett and Chan, Theorem 1.2 and Proposition 5.2](https://arxiv.org/pdf/2302.03113#page=19)
give infinitude in the four-term coprime problem [Erdős 937](https://www.erdosproblems.com/937).
[Their Theorem 1.1, (1.2) and (1.8)](https://arxiv.org/pdf/2302.03113#page=3)
give finiteness under \(abc\) with coprime first term and step for
\(k\ge5\). For powerful numbers the numerator \(k/2-2\) of the
exponent vanishes precisely at the exceptional length four.
[Bennett and Walsh, §§2 and 5](https://math.colgate.edu/~integers/a3Proc23/a3Proc23.pdf#page=2)
use a genus-one curve for a prescribed signature in a search for small examples.
Their §5 calls a quadruple primitive if no common integer divisor
greater than one can be removed while keeping all entries powerful.
This is precisely the least multiple counted by \(F_4\) below.
Here the count in (1) includes all common factors. Its two terms arise
from counting the admissible multiples of each reduced progression.
To resolve the second term we need fewer than \(X^{1/3}\) reduced
progressions whose least powerful multiple has height at most \(X\).

## Least multiples and the two constants

Write a reduced progression as \(q_i=u+iv\) with \(u,v>0\) coprime.
Set
\[
 D_k(q)=\prod_{p:\ \exists i<k,\ v_p(q_i)=1}p,\qquad
 L_k(q)=D_k(q)^2 q_{k-1}.
\]
Test each entry separately. For instance \(q=(1,2,3,4)\) has
\(D_4=6\) even though \(v_2(\prod q_i)=3\), and its least powerful
multiple is \((36,72,108,144)\).

At each prime some entry is a unit. Thus \(gq\) is powerful entrywise
exactly when \(g\) is powerful and \(D_k^2\mid g\). Equivalently
\(g=D_k^2 m\), with \(m\) powerful outside the primes of \(D_k\).
For squarefree \(D\) let \(N_D(U)\) count these \(m\le U\) with the
exceptional primes of \(D\). Unique reduction by the gcd gives
\[
 A_k(X)=\sum_{q:L_k(q)\le X}N_{D_k(q)}(X/L_k(q)).
\]
Use the [uniform multiplier estimate](SQUAREFULL_RATIO_TAIL_AND_ENTROPY.md#from-ordinary-square-full-numbers-to-the-weighted-inverse)
for \(U\ge1\),
\[
 N_D(U)=K_D U^{1/2}+J_D U^{1/3}+O_\eta(D^\eta U^{1/6}),
 \quad R_D(s)=\prod_{p\mid D}\frac{1+p^{-s}}{1+p^{-3s}},
\]
\[
 K_D=\frac{\zeta(3/2)}{\zeta(3)}R_D(1/2),\qquad
 J_D=\frac{\zeta(2/3)}{\zeta(2)}R_D(1/3).
\]
Here \(K_D>0>J_D\) and both are \(O_\eta(D^\eta)\) for every \(\eta>0\).
The estimate uses the ordinary square-full count
([Suryanarayana and Rao, Theorem 3.1](sources/suryanarayana-rao-square-full-1973.pdf#page=3))
and the local series ratio \(R_D\). No triple-count asymptotic enters it.

Put \(F_k(X)=\#\{q:L_k(q)\le X\}\). The first four entries determine
\(q\), and \(D_4\mid D_k\), so \(F_k(X)\le F_4(X)\). We will show
\[
 F_4(X)\ll_\varepsilon X^{3/11+\varepsilon}. \tag{2}
\]
It follows that
\[
 C_k=\sum_q K_{D_k(q)}L_k(q)^{-1/2},\qquad
 B_k=-\sum_q J_{D_k(q)}L_k(q)^{-1/3}. \tag{3}
\]
Indeed on \(T\le L_k<2T\) the sum of \(D_k^\eta\) is
\(O_\eta(T^{3/11+3\eta/2})\) by (2). Take \(3\eta/2<\min(\varepsilon,2/33)\).
For either \(s=1/2,1/3\), summing this bound times \((X/T)^s\)
above \(X\) costs \(O_\varepsilon(X^{3/11+\varepsilon})\).
Below \(X\) the same holds with \(s=1/6\) for the remainder.
This proves convergence and (1), with strict signs already from \(u=v=1\).

## Four entries and one elliptic curve

Write \(H=q_3\) and use only \(0\le i\le3\). Suppose
\(\prod q_i=M r^2\) for a fixed positive integer \(M\le X^4\) and
some rational \(r\), with \(H\le X\). Then there are
\(O_\varepsilon(X^\varepsilon)\) such reduced progressions.
Indeed, for \(t=v/u\) we have
\((1+t)(1+2t)(1+3t)=M(r/u^2)^2\).
Consequently
\[
 x=6Mt,\qquad y=6M^2r/u^2,\qquad
 y^2=(x+6M)(x+3M)(x+2M).
\]
The three distinct roots give rational 2-torsion. The exponential
height of \(x\) is at most \(6MX\) and the projective coefficient
height of the monic model is \(H(1:11M:36M^2:36M^3)=36M^3\).
Thus the logarithmic height is \(\log(36M^3)\), and a point with
\(x=-6M,y=0\) has exact order two.
Apply [Marta Dujella, Corollary 1.3](sources/dujella-bounded-height-2312.03655v1.pdf#page=3)
over \(\mathbb Q\) with \(\ell=2\) and \(B=100X^{12}\), \(X\ge2\).
This exceeds both the point bound and \(\exp(\max(h(E),e))\).
The resulting \(B^{O(1)/\log\log B}\) is subpower in \(X\).
The ratio \(t\) recovers the coprime \(u,v\).

We also use [Theorem 1.1 of the paper on Erdős 943](../../results/square-full-sums-and-triples/paper.pdf#page=1)
for sums and bounded differences. Its Lean declaration for real heights is
`SquareFull.realHeight`. In particular for fixed positive
integers \(b,c\le X^{O(1)}\) and fixed nonzero integer \(n\) of
polynomial size, there are \(O_\varepsilon(X^\varepsilon)\) pairs of
powerful numbers \(h,j\le X\) with \(bh\pm cj=n\). Multiply by
\((bc)^2\) to make both coefficients powerful, reverse a negative
difference and use a sufficiently large polynomial height bound.
The exponent in the pointwise estimate can be made arbitrarily small.

### A shorter route to the one-term estimate

For the first four terms of a powerful progression write
\(a_i=x_i^2 y_i^3\) uniquely with \(y_i\) squarefree.
If some \(y_i>T\), there are \(O(\sqrt{X/T})\) choices for this term by
summing \(\sqrt X y^{-3/2}\). In a consecutive triple containing it,
the other two terms satisfy a sum or difference equation as above.
The triple determines the progression. If all \(y_i\le T\), the product
of the reduced entries has squareclass represented by \(\prod y_i\),
since reduction removes a fourth power. Each of the at most \(T^4\)
tuples therefore gives \(O_\varepsilon(X^\varepsilon)\) reduced
progressions. Apply this dichotomy to the least multiples with
\(T=X^{1/9}\) to get \(F_4(X)\ll_\varepsilon X^{4/9+\varepsilon}\).
Using just \(N_D(U)=K_D\sqrt U+O_\eta(D^\eta U^{1/3})\) in the same
dyadic summation proves the one-term estimate with error
\(O_\varepsilon(X^{4/9+\varepsilon})\) for every length.
This implies the exponent \(k/(2k+1)\) since it increases from \(4/9\). The rest of the proof isolates the second term.

## A shared divisor for four terms

Let \(P=\operatorname{rad}(\prod_{i=0}^3 q_i)\).
For fixed \(\delta>0\), uniformly in squarefree \(E\ge1\), there are
\(O_\delta(1)\) reduced progressions over all heights with
\[
 E\mid P,\qquad P/E\le H^{2-\delta}. \tag{4}
\]
To deduce this from the three-marked line, put
\(a=q_0,b=q_1,c=q_2=2b-a,d=q_3=3b-2a\). The identity
\[
 16a^3c+d^2(4a^2+4ab+3b^2)=27b^4 \tag{5}
\]
gives a positive additive triple. Its common divisor divides \(16\cdot27\) since
\((ac,b)=1\). After reduction the largest entry \(w\asymp H^4\)
because \(b\ge H/3\). Write \(R\) for the radical of the reduced
triple and \(E'=E/\gcd(E,6)\). Then \(E'\mid R\), and
\[
 R/E'\ll (P/E)H^2\ll H^{4-\delta}.
\]
In fact the extra primes outside \(6P\) come only from the quadratic
in (5). For \(0<\delta<1\) and sufficiently large \(H\) this gives
\(R/E'\le w^{1-\delta/8}\). Larger \(\delta\) may be decreased.
Apply the [shared radical divisor estimate](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate)
with \(m>24/\delta\), using the all-dimensional joint radical input of
[the square-full proof](formal/square-full/README.md#pinned-inputs).
There are boundedly many reduced triples. Each fixes
\(16(a/b)^3(2-a/b)/27\), strictly increasing in \(a/b\in(0,1)\),
and hence fixes \(q\). Bounded heights cost only a constant.

Separate the primes 2 and 3 by writing uniquely
\[
 q_i=e_i s_i h_i,\qquad h_i=x_i^2 y_i^3.
\]
Here \(e_i\) collects primes \(p\le3\) with \(v_p(q_i)=1\),
\(s_i\) collects primes \(p>3\) with that valuation, and \(y_i\) is
squarefree. The \(s_i\) are pairwise coprime since a common prime
would divide the index difference. Set \(S=\prod s_i,\ Y=\prod y_i\).
Then \(S\mid D_4,\ S\mid P\), and
\[
 P\le\prod_i e_i s_i x_i y_i\ll H^2\sqrt{S/Y}. \tag{6}
\]

**Fixed \(S\).** Uniformly for \(H\le X\), each value of \(S\) gives
\(O_\varepsilon(X^\varepsilon)\) progressions. If \(SY\ge X^\lambda\)
then \(P/S\ll H^2 X^{-\lambda/2}\), so (4) applies with \(E=S\).
Otherwise \(M=\prod e_i s_i y_i\le6^4 X^\lambda\) represents the
squareclass of the product. Sum the elliptic bound over these integers
with \(\lambda\) and the exponent in that bound each smaller than
\(\varepsilon/2\). This proves the assertion. For powerful reduced
entries \(S=1\), giving the coprime bound directly.

**Only ordinary \(abc\) is needed in the coprime case.** For
\(Y\ge X^\lambda\) take \(E=1\) and \(\delta=\lambda/4\). Then
\(P\le H^{2-\delta}\) for large \(X\). The reduced triple in (5)
satisfies \(R\le w^{1-\delta/8}\) for large heights. The one-variable
case of the radical estimate with tolerance below \(\delta/8\) bounds
\(w\) away from finitely many exceptional fractions. Each fraction
determines at most one progression. The small-\(Y\) case uses Dujella
as before. Uniformity in an arbitrary \(E\) enters the unrestricted count.

## Counting least multiples

### Three direct counts

Assume \(L_4\le X\), so \(HS^2\le X\). Order the four \(s_i\) as
\(A\le B\le C\le W\), remembering their positions. Split \(H\) and
these four factors into dyadic intervals. There are \(O(\log^5(2X))\)
boxes, including the assignments to positions. We may use the values
at any one point of the box for its scales, up to absolute factors.

The fixed-\(S\) bound summed over the possible \(S\) gives
\(O_\varepsilon(SX^\varepsilon)\) progressions per box. A second bound comes from
the entries in the positions of \(A,B\), which determine the progression.
For each \(s_i\asymp A\) there are \(O(\sqrt{H/A})\) choices for the
powerful part, by convergence of \(\sum y^{-3/2}\). Summing over
\(s_i\) and the boundedly many \(e_i\) gives \(O(\sqrt{HA})\)
choices for that entry. Pairing gives a bound of
\[
 O(H\sqrt{AB}). \tag{7}
\]
Alternatively, fix \(A,B,C\), all the \(e_i\), and the entry in
the position of \(C\). Any three entries at positions \(i<j<l\) satisfy
\((l-j)q_i+(j-i)q_l=(l-i)q_j\).
This gives a weighted sum or difference for the other two powerful
parts with nonzero target and polynomially bounded coefficients.
The weighted pointwise bound gives \(O_\varepsilon(X^\varepsilon)\) completions, since
the fourth entry is determined. There are \(O(ABC)\) choices for
the three factors and \(O(\sqrt{H/C})\) for the specified entry, giving
\[
 O_\varepsilon(X^\varepsilon\sqrt H AB\sqrt C). \tag{8}
\]

### Choosing part of the radical

Put \(Z=X^{1/4}\). Suppose the bound \(F_4(X)\ll_\varepsilon
Z^{\theta+\varepsilon}\) fails at a fixed \(\theta\ge1\).
Along a sequence tending to infinity we can choose boxes containing
at least \(Z^{\theta+\delta}\) progressions for some fixed \(\delta>0\), even after
dyadically subdividing by the four \(r_i\) in
\[
 q_i=f_i r_i^2,\qquad f_i=e_i s_i y_i,\qquad r_i=x_i y_i.
\]
Indeed the total number of boxes is \(O(\log^9(2X))\). Each \(f_i\)
is squarefree. Pass to a subsequence so that the ordering of positions
is fixed and the logarithms of all nine scales to base \(Z\) converge.
Write \(a,b,c,d,h\) for the limits for \(A,B,C,W,H\). Then
\[
 0\le a\le b\le c\le d\le h,\quad
 2\sigma=a+b+c+d,\quad h+4\sigma\le4. \tag{9}
\]
All \(o(1)\) in exponents are uniform within the chosen boxes.
The three limiting direct exponents are at least \(\theta+\delta\). Hence
\[
 2\sigma>1,\quad h+(a+b)/2>1,\quad h/2+a+b+c/2>1. \tag{10}
\]

For each position assign weights \(j,t_j=(h-j)/2\) to \(s_i,r_i\)
respectively, where \(j\) is the corresponding one of \(a,b,c,d\).
They bound the limiting exponents since \(r_i^2 y_i\le H/s_i\).
Their sum is \(2h+\sigma\). For any selection of weight \(T\),
take \(E\) to be the radical of the product of the selected factors.
Then
\[
 E\mid P,\qquad E\le Z^{T+o(1)},\qquad
 P/E\le 6H^2 Z^{\sigma-T+o(1)}. \tag{11}
\]
The last bound uses only the omitted factors, which account for every
prime of \(P/E\) above 3. If \(\sigma<T\le\theta\), the shared divisor estimate (4)
gives \(O(1)\) progressions per \(E\), since \(H\le Z^4\) and
\(T-\sigma\) is fixed. This contradicts the size of our boxes.

**Selection lemma.** Assume (9) and (10). If no subset of the
eight weights has sum in \((\sigma,1]\), then either
\[
 \mathrm{(I)}\quad a=b=c=m,\quad d=h=3m,
 \qquad\text{or}\qquad
 \mathrm{(II)}\quad a=b=c=d=m,\quad 1/3<t_m\le m .
\]

**Proof.** Call a sum low if it is at most \(\sigma\), high if it exceeds 1.
Tied positions remain distinct. The third exponent is at most \(2-d\),
so \(d<1\). Also \(h<2\) since \(2\sigma>1\). Thus \(d,t_a\) are low.

Suppose first \(d=\sigma\), so \(a+b+c=\sigma\). Then
\(b+t_a\le\sigma/2+\min(\sigma,2-2\sigma)\le1\), hence it is low.
If \(a=0\), the third exponent is at most \(\sigma+c/2\), and also
at most \(2-\sigma-c/2\), impossible. Thus \(a+d\) is high, giving
\(a>1-\sigma\). Now \(b+c+t_a=\sigma+(h-3a)/2<1\)
by \(h\le4-4\sigma\). Being low, it forces \(h\le3a\).
Since \(3a\le d\le h\), we have (I).

Suppose \(d<\sigma\) and \(a<d\). Both \(c+d\) and \(a+b+c\)
exceed \(\sigma\), hence are high. Thus
\(a+b+t_a\le 2\sigma-(c+d)+h/2<1\), so it is low. This gives
\(3h+2a+4b\le4\), whereas \(4h+2a+2b>4\). Hence
\(b<h/2\le2-2\sigma\). Since \(d<2\sigma-1\), we see \(b+d\)
is low. Consequently \(a=b,\ c=d\). Now \(a+c+t_c\) cannot be low,
as this would give \(h=c\) and \(h+a=\sigma<1\).
Being high it gives \(2a+c+h>2\), hence \(2a+3c<2\) by
(9). But \(2a+c>1\) and \(2c>1\), a contradiction.

Finally let all four exponents equal \(m\), and write \(t=t_m\).
We have \(9m+2t\le4\) and \(t\le2m\), whence
\(m+t\le\min(3m,2-7m/2)<1\). Thus \(t\le m\). Since
\(2m+2t>1\) and \(m\le4/9\), we have \(t>0\).
So \(2m+t\) is high. This forces \(2t>m\), since otherwise
\(9m+2t\ge4(2m+t)>4\). Hence \(m+2t\) is high.
If \(3t\le2m\), then \(m>3/7\) and
\(9m+2t>8m+1>4\). Thus \(3t\) is high, giving (II).

### The cost of three factors

Take \(\theta=12/11\). A counterexample to (2) would give the
boxes above, in which no sum in \((\sigma,12/11]\) can occur.
In (I), \(15m\le4\), so the second direct exponent is
\(4m\le16/15<12/11\). In (II) put \(t=t_m\). Since \(9m+2t\le4\)
and \(1/3<t\le m\), we have \(m\le10/27\) and \(11t\le4\). Choose
any three roots. Their weight satisfies
\[
 \sigma=2m\le20/27<1<3t\le12/11 .
\]
This contradiction proves (2) since \(Z^{12/11}=X^{3/11}\).
The multiplier sum above now proves (1).

Equality in the last bound requires \(m=t=4/11\). There every
weight equals \(4/11\). A sum exceeding \(\sigma=8/11\) costs at
least \(12/11\) and all three direct counts cost \(16/11\).
This gives the exact limit of these estimates, without asserting a
lower bound on the number of progressions.

## Numerical check of the second term

The [table in Section 6](../../unpublished/powerful-progressions/paper.pdf#page=7)
uses the exact counts at each power of ten from \(10^5\) to \(10^{12}\).
Let \(C(T),B(T)\) truncate (3) at \(L_4\le T\). At \(T=10^{12}\),
we obtain 2,912 reduced progressions and 1,182,546 total progressions, with
\(C(T)\simeq 1.26768500\) and \(B(T)\simeq 8.16507163\). These are rounded
partial sums. The two tails are bounded only up to implicit constants
by \(T^{-5/22+\varepsilon}\) and \(T^{-2/33+\varepsilon}\), respectively.

For the whole family, subtracting \(\sqrt{10}\,A_4(X/10)\) from \(A_4(X)\)
cancels the square-root term. After division by
\((\sqrt{10}-10^{1/3})(X/10)^{1/3}\) the difference tends to \(B_4\)
by (1). The values are positive but still drift. For just the 18 reduced
progressions with \(L_4\le10^5\), write \(A^*(X)\) for their contribution.
Then \((C(10^5)\sqrt X-A^*(X))/X^{1/3}\) is 2.07201 at \(10^9\)
and 2.06507 at \(10^{12}\), compared with \(B(10^5)\simeq2.06448\).

From this directory, compile the [enumerator](verify_powerful_progressions.cpp)
and run the [multiplier and series check](verify_powerful_progressions.py)
with Python and mpmath. The output files below are temporary.

~~~sh
work=$(mktemp -d)
g++ -O3 -std=c++17 -fopenmp verify_powerful_progressions.cpp -o "$work/ap4"
"$work/ap4" 1000000000000 > "$work/pairs.txt"
"$work/ap4" 1000000000 endpoints > "$work/endpoints.txt"
awk '$1+3*$2<=1000000000' "$work/pairs.txt" | cmp - "$work/endpoints.txt"
sha256sum "$work/pairs.txt" "$work/endpoints.txt"
python3 verify_powerful_progressions.py "$work/pairs.txt" 12
~~~

Both searches generate all powerful integers as \(x^2y^3\) and remove
duplicates. One loops over the first two terms and confirms the last
two by binary search after a residue filter. The other tests both middle
terms with a bitmap for each admissible endpoint pair. For every reduced
pair and cutoff the Python check recomputes the least height and the
number of multiples by the unique decomposition \(b x^2 y^3\) of the
remaining multiplier, with \(b\mid D\), \(y\) squarefree and \((y,D)=1\).
See [the verification record](../../unpublished/powerful-progressions/verification.json)
for both output digests and the full comparison.

## Quarter-power refinement

The companion note uses the following two uniformity hypotheses.
An [alternative for Lemma 3.1](#a-bounded-degree-lift-for-lemma-31)
uses [theorems on curves and restricted ramification](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#source-and-verification-scope)
in place of (E). Project 08 also gives (U) by specialization. Both
routes retain the joint radical input of the main estimate.

* (U) For each fixed genus at least two, smooth projective geometrically
  integral curves over the rationals have uniformly bounded rational point counts.
* (E) Over every number field of degree at most \(D\), the number of
  elliptic curve points avoiding the origin on reduction at every good
  finite place outside a finite set \(\mathcal S\) is
  \(O_{D,\eta}(\exp(\eta|\mathcal S|))\) for each \(\eta>0\),
  uniformly in the field and the elliptic curve.

Under these hypotheses [companion Theorem 1.1](../../unpublished/powerful-progressions/refinement.pdf#page=1)
improves (2) to \(F_4(X)\ll_\varepsilon X^{1/4+\varepsilon}\) and
the error in (1) to \(O_{k,\varepsilon}(X^{1/4+\varepsilon})\).
Use the same argument with \(\theta=1\), now assuming boxes
of size at least \(Z^{1+\delta}\).

### The plane in case (I)

In either case select weight exactly \(\sigma\) using \(W\) in (I)
or two of the \(s_i\) in (II). All \(r_i\) are omitted. If even one
has limiting exponent strictly below \(t_j\), the last bound in
(11) gains a fixed power of \(Z\), again impossible.
Therefore at each position
\[
 r_i=Z^{t_j+o(1)},\qquad y_i=Z^{o(1)},\qquad f_i=Z^{j+o(1)} .
\]

In (I) fix the three \(r_i\) at the small positions. This costs
\(Z^{3m+o(1)}\), where \(15m\le4\). The three corresponding \(f_i\)
lie in a plane through zero whose normal has entries \(c_i r_i^2\),
with \(1\le |c_i|\le3\) from the progression relation.
Since \(\gcd(q_i,q_j)\mid i-j\) for distinct indices, the primitive
integer normal has length \(Z^{2m+o(1)}\). The cross product of any
two independent solution vectors is a nonzero integral multiple of
this normal. Both vectors have length \(O(Z^{m+o(1)})\), so the sine
of their angle is at least \(Z^{-o(1)}\). Packing directions on the
unit circle gives only \(Z^{o(1)}\) rays. Each ray has boundedly many
solutions by the same gcd bound on the \(f_i\). The three entries
determine the progression. This contradicts the box size.

### Matching squarefree parts

The [proof in Sections 2–4 of the companion note](../../unpublished/powerful-progressions/refinement.pdf#page=2)
treats (II). Here are its estimates and the uniformity inputs.
Write \(t=t_m\), so
\[
 1/3<t\le m,\quad 9m+2t\le4,\quad h=m+2t,\quad
 f_i=Z^{m+o(1)},\quad r_i=Z^{t+o(1)} . \tag{12}
\]
In particular \(m\le10/27,\ h\le12/11\). Take
\(0<\kappa<\min(\delta/4,1/8)\). Discard any progression with
\(D\mid r_i,\ Z^\kappa<D\le Z^{1/4}\). Select \(D\) and two other
positions' \(s_j,s_l\) in (11), leaving \(r_i/D\) in the omitted product.
The cost exponent \(2m+1/4<1\) and the saving \(\kappa\) give
\(O(Z)\) discards by (4).

Group by \(n=q_0\) into at most \(Z^{m+t+o(1)}\) rows. Fixing any
entry and either factor at a second position leaves \(O(1)\)
progressions by (4), since the omitted exponent is at most
\(3m+2t+o(1)<2h\). Thus each entry has at most \(Z^{t+o(1)}\)
completions.

**Matches.** Fix rows \(n,n'\) and \(1\le i\le3\). Match at
\(f_i=f'_i=f\), writing \(U=q_i=fr^2,\ V=q'_i=f{r'}^2,\ z=r/r'\).
Take sixteen matches with repetitions. For the 32 triples from (5)
the joint radical exponent is at most
\(2(m+t)+16(5m+6t+4h)+o(1)\), paying for the fixed entries once
and using one common factor per match. This is less than
\(0.99\cdot16\cdot8h\) since \(2t-m\ge8/27\). As in the
[joint radical argument](ERDOS_943_TRUNCATED_VOJTA.md#the-shared-radical-divisor-estimate),
the entire Cartesian power lies on the exceptional polynomial.
Each input is nonconstant in its own entry. Specializing one pair
at a time while preserving nonvanishing gives a nonzero polynomial
\(F(U,V)\) of bounded degree and polynomial height vanishing on all
matches of the two rows.

**Integral values on curves.** [Lemma 3.1](../../unpublished/powerful-progressions/refinement.pdf#page=3)
applies to the components of \(F(z^2V,V)=0\) with the two integral
functions \(U,V\). The coefficients and point heights are polynomial
in \(Z\), and all degrees bounded. Singularities and intersections of
conjugates cost \(O(1)\). The proposed sources of (U) and (E) and the genus-zero argument are as follows.

* [Caporaso, Harris and Mazur, Theorem 1.1](https://doi.org/10.1090/S0894-0347-97-00195-1)
  over the rationals for genus at least two, using weak Lang from
  [OpenAI, Theorem C(i)](sources/openai-vojta-2026-12-11.pdf#page=4).
* [Goel, Theorem 1.1, (1.2)](https://hexagonmath.org/pdf/2612.01636v1#page=4)
  in genus one, using [OpenAI, Theorem A](sources/openai-vojta-2026-12-11.pdf#page=2)
  for his premise. Choose a pole as origin over a bounded degree field.
  Weierstrass coordinates satisfy monic relations over the algebra
  generated by \(U,V\). Hence they are integral and avoid the origin
  at good reduction outside a set of places of norm product \(Z^{O(1)}\).
  The estimate is uniform over these fields and gives \(Z^{o(1)}\).
* In genus zero send two poles, if available, to zero and infinity.
  The parameter and its inverse are integral outside a set of the
  same size, giving \(Z^{o(1)}\) possibilities by the bounded height
  unit count. The proof of the lemma makes the coefficient and field
  bounds uniform by working over the generic curve on finitely many
  strata.

The companion assumes (U) and (E). AP-Lift below bypasses (E). The varying-curve
argument in Section 3 of the companion note gives separate controls for the algebraic
data over each parameter stratum, their specialized heights and
the excluded places. Only genus zero
with a single pole remains. Taking that pole at infinity gives
\(U=A(s)P(s)^2,\ V=A(s)Q(s)^2,\ z=P(s)/Q(s)\) with coprime
polynomials \(P,Q\). Put \(w=\gcd(r,r')\). The quotient
\(\lambda/w\), where \(\lambda=r/P(s)=r'/Q(s)\), is a unit
outside a set as above by a polynomial Bézout identity. Thus for
\(w\le Z^\kappa\) there are at most \(Z^{\kappa+o(1)}\) choices
of \(\lambda\). Each gives a polynomial image
\((r,f)=(\lambda P(s),A(s)/\lambda^2)\).

**Second moment.** Call a point \((r_i,f_i)\) rich if some line
contains it and at least \(L=Z^{m/2+\kappa}\) points in total at
this index in its row. On nonlinear images use
[Bombieri and Pila, Theorem 5](sources/bombieri-pila-arcs-ovals-1989.pdf#page=17)
to count \(Z^{m/2+o(1)}\) points. On lines count fewer than \(L\)
nonrich points. Each has boundedly many partners. This costs
\(Z^{m/2+2\kappa+o(1)}\) matches per row pair with first point
nonrich and \(w\le Z^\kappa\). Otherwise \(w>Z^{1/4}\) for the
remaining gcd range. Summing \(Z^{2t+o(1)}/w^2\) over that range
and enumerating \(f\) and both completions gives a global bound
\(Z^{m+4t-1/4+o(1)}\). Hence if \(M_f\) counts nonrich progressions
at this index with squarefree part \(f\), Cauchy–Schwarz gives
\[
 \sum_f M_f\ll Z^{m+2t-1/8+o(1)}+Z^{7m/4+t+\kappa+o(1)}
 \ll Z^{1+\kappa+o(1)} . \tag{13}
\]
Here \(7m/4+t\le(9m+2t)/4\le1\).

A row of size \(M=o(L^2)\) has \(O(M/L)\) rich lines per index by
pairwise intersections. Each gives \(q_i=P_i(r_i)\) for a cubic
with a multiple root at zero. Of \(P_j(y)=jP_1(x)+(1-j)n\),
\(j=2,3\), at least one has no linear component. Otherwise \(P_1\)
would have critical values \(0,n/2,2n/3\). Count only that pair of
lines. Its irreducible cubic has three distinct poles at infinity,
so Lemma 3.1 gives \(Z^{o(1)}\) integral pairs. The contribution
rich at all three indices is \(O((M/L)^2 Z^{o(1)})=o(M)\).
Together with (13) this contradicts the assumed box size for
\(\theta=1\). This proves the bound for \(F_4\) given the integral-value lemma.
The multiplier summation works with \(1/4\) and the gap \(1/12\)
in place of \(3/11\) and \(2/33\), with the same two series.

The [Lean supplement](formal/powerful-progressions/README.md)
checks the real selection lemma, the exact 12/11 bound using subsets of
positions, the balanced obstruction, the multiplier criterion,
the quartic and elliptic identities and the weighted pointwise bound.
The limiting argument, four-term radical application, elliptic count,
lattice and curve arguments and summations are written proofs.

### A bounded-degree lift for Lemma 3.1

**Proposition AP-Lift.** The conclusion of
[companion Lemma 3.1](../../unpublished/powerful-progressions/refinement.tex)
holds using the following two results in place of (U) and (E).

* \(U_{\rm bd}\) is [Input U](LEVIN_YAN_WILJANEN_FIXED_DENOMINATOR_FIFTH_CLASS.md#counting-fields-under-uniformity)
  over number fields. In particular we need uniformity for genus three
  as the field varies with bounded degree. Uniformity over \(\mathbb Q\)
  alone suffices for the original components of genus at least two.
* (F) For fixed \(d\) and every \(\eta>0\), there are
  \(O_{d,\eta}(m^\eta)\) subfields of \(\overline{\mathbb Q}\) of
  degree \(d\) whose discriminant has all prime factors dividing
  \(m\ge1\). In [ClassGroupsAndFields.Statement](sources/alpoge-statements/ClassGroupsAndFields.lean)
  take the first conjunct of CountsFiveExponentials, namely
  UnramifiedOutsideWith. Its exponent is \(1/(g+1)\), so choose
  \(g\) with \(1/(g+1)\le\eta\). It counts embedded subfields.

The [project 08 and 11 proofs](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#source-and-verification-scope)
supply exactly these two inputs. Use [the extension count (R)](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#counting-through-an-extension)
with the curve and the common support constructed below. The local
challenge files contain placeholders. The upstream proof targets and
their external verification are separate from this written application.

**Specialization.** The only use of (E) in the proof is after the
norm bound in “Heights and places”. We check the data entering that
step. In genus one, choose a geometric pole of one of the two functions
as origin on the normalization. The map to its image in
\(\mathbb P^1\times\mathbb P^1\) is nonconstant and finite. Over
the affine part of that image the short Weierstrass coordinates \(x,y\)
are regular, as their only pole is removed. Hence each satisfies a
monic equation over the algebra generated by the two functions \(U,V\).

The choice of origin, the model \(E:y^2=x^3+Ax+B\), both rational
maps and these monic relations use one finite extension of the generic
coefficient field on a stratum. As in Lemma 3.1, write the extension
using a monic polynomial \(p\) over a localization of the base ring.
Localize also at norms of nonzero denominators, of the discriminant
\(\Delta_E\), and of nonzero coefficients witnessing that the chart
denominators are nonzero in the function fields. The inverse identities
and monic relations then persist after specialization. Thus any one
root \(\xi\) of the specialized \(p\) works for the whole curve,
giving a smooth model over \(K=\mathbb Q(\xi)\) and an injection
of the counted points into \(E(K)\) off \(O(1)\) chart exceptions
by Bézout. The finite stratification in the lemma bounds all degrees
and the number of coefficients. At the given rational tuple, each
coefficient of \(p\) has multiplicative height \(Z^{O(1)}\), as do
\(\xi\) and the model and relation coefficients by the root and
evaluation bounds there.

**One ramification set per curve.** Let \(a\) be the product of the
denominators of the specialized coefficients of \(p\) in lowest terms.
Then \(a=Z^{O(1)}\) and \(a\xi\) is integral
by the monic equation \(a^{\deg p}p(T/a)=0\), and all its conjugates
are \(Z^{O(1)}\). Use its *minimal* polynomial, since the specialization
of \(p\) need not be irreducible. The discriminant of the power basis
is a product of squared differences of those conjugates and equals
\([\,\mathcal O_K:\mathbb Z[a\xi]\,]^2\operatorname{disc}K\).
Hence \(|\operatorname{disc}K|\le Z^{O(1)}\).

Take the finite places of \(K\) above \(6\), those dividing denominators
of the model and monic relation coefficients, and those where
\(\Delta_E\) is not a unit. The product of their norms is \(Z^{O(1)}\)
since the numerator and denominator ideals of each nonzero coefficient
and of \(\Delta_E\) have norms bounded by its height to the power
\([K:\mathbb Q]\). Let \(m\) be the product of the distinct underlying
rational primes together with those dividing \(\operatorname{disc}K\).
Then \(m\le Z^{O(1)}\) uniformly. At every place over \(p\nmid m\)
the monic relations give integral \(x,y\) for each point \(P\) counted
on this chart. In particular \(P\) reduces away from the origin on a
good model.

**The cover.** Take the smooth projective model \(C\) of \(w^2=y\)
over \(E\). The simple zeros of \(y\) at the three nonzero geometric
two-torsion points and its triple pole at the origin give four branch
points. Odd orders ensure geometric connectedness, and Riemann–Hurwitz
gives \(2g(C)-2=4\). Compose with \([2]\) on \(E\) to obtain a degree-eight
map \(C\to E\) étale away from the origin. This is the setting of
[affine Chevalley–Weil, Bilu–Strambi–Surroca, Theorem 1.5](https://arxiv.org/pdf/0908.1233#page=2)
with abscissa \(x\). For (F) we need a common ramification support,
so we check the primes directly.

Choose \(2Q=P\) and \(w^2=y(Q)\) in a fixed \(\overline{\mathbb Q}\).
Above \(p\nmid m\) multiplication
by two on the good elliptic scheme is finite étale of degree four
(its differential is multiplication by a unit). Pulling back along
\(P\) shows that the halves are defined over unramified local extensions.
No half reduces into \(E[2]\), since \(P\) avoids the origin. Thus \(Q\)
has affine integral coordinates and \(y(Q)\) is a unit. Adjoining its
square root is again unramified, since \(2\) is invertible. This holds
at every place over \(p\), and \(K/\mathbb Q\) is unramified there.
Consequently \(L=K(Q,w)\) has \([L:\mathbb Q]\le8[K:\mathbb Q]\)
and discriminant supported on the primes of \(m\).

By (F), summed over the bounded degrees, there are \(Z^{o(1)}\)
possible \(L\)'s. Indeed for any desired exponent \(\epsilon>0\)
choose \(\eta<\epsilon/B_0\) for a fixed \(B_0>0\) with \(m\le Z^{B_0}\).
For each \(L\) containing the chosen \(K\), \(U_{\rm bd}\) gives
\(O(1)\) points of \(C(L)\), since the genus is three and the
absolute degree is bounded. Their images cover the counted \(P\)'s.
This proves the required genus-one estimate. Genus zero, including
the one-pole exception, is unchanged.

The two applications in Section 4, to \(F(z^2V,V)=0\) and to the
cubic from two rich lines, use just this lemma. With the remaining
matching and summation arguments and the joint radical estimate,
the same \(1/4+\varepsilon\) error follows using the imported curve and field bounds. The argument needs polynomial control of the field discriminant,
the model and the excluded places. It leaves (E) for arbitrary data
undecided. Neither of the new imports enters the original \(3/11\) estimate.

## When a point height bound is unnecessary

**Corollary AP-H.** Keep the degree and coefficient-height bounds of
Lemma 3.1. In positive genus, or in genus zero with at least three
distinct geometric poles in the union, the number of rational affine
points with both values integral is \(O_\varepsilon(Z^\varepsilon)\)
without a height restriction on the points.

Only the original coefficient tuple enters the bound for \(m\) in
AP-Lift. In genus one the monic equations force integrality off that
set of places regardless of point height, and the lift counts all the
resulting points. The conclusion also follows directly from
[the intrinsic bound R1](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#avoiding-the-origin-on-an-elliptic-curve).
In genus at least two use (U). In genus zero send three poles to
\(0,1,\infty\) over a bounded-degree extension. The four functions
\(s,1/s,1-s,1/(1-s)\) are regular over the affine image of \(U,V\).
They satisfy monic equations there, by finiteness of the map to its
image. To see the same uniformity as in AP-Lift, on a genus-zero
stratum split the finite pole divisor over the generic field by a
finite extension. Keep its distinct sections disjoint and its
multiplicities constant by removing the zeros of the differences and
the leading coefficients in the factored denominators in homogeneous
coordinates. Keep numerator and denominator coprime by their resultant.
Record this coordinate change and the four monic relations over the
same extension. On the remaining closed subsets repeat by dimension
induction, as in Lemma 3.1. Thus the same discriminant and denominator
argument gives \(m\le Z^{O(1)}\) uniformly. Both \(s,1-s\) are units
off these primes. Apply [R2](UNIFORM_POINTS_AND_RESTRICTED_RAMIFICATION.md#three-missing-points).
The finitely many chart and singular exceptions cost \(O(1)\). With two
poles a height restriction can be necessary, as shown by
\(x^2-2y^2=1\) and the two coordinate functions.

## Summing over progression lengths

For \(k\ge4\), let \(H_k=\min_q L_k(q)\). Thus \(H_k\) is the smallest
possible final entry of a positive increasing powerful progression of
length \(k\). Write \(P(y)=\prod_{p\le y}p\). We have
\[
           (k-1)P(k/2)\le H_k\le kP(k)^2 .                     \tag{14}
\]
Indeed for \(p\le k/2\) either \(p\mid v\) or among the first \(2p\)
entries two are divisible by \(p\) at distance \(p\) in the index.
Their difference \(pv\) has valuation one, so \(p\mid D_k\) in
the second case. Thus \(P(k/2)\mid vD_k\), giving the lower bound.
Take \(u=v=1\) for the upper bound. In particular \(\log H_k\) lies
between \((1/2+o(1))k\) and \((2+o(1))k\) by the prime number theorem.
For the exponential estimate below only \(H_k\gg e^{k/4}\) is needed.
This follows elementarily by taking \(r=\lfloor k/4\rfloor\) and using
\[
  2^{2r}/(2r+1)\le {2r\choose r}\le P(2r)(2r)^{\sqrt{2r}} .
\]
Each prime power in the binomial coefficient is at most \(2r\) by
the factorial floor differences, and only primes through \(\sqrt{2r}\)
can occur more than once.

**Theorem AP-S.** Put \(a=\min(\varepsilon,1/16)>0\).
The counts in (1), with the same constants (3), satisfy
\[
 \sum_{k\ge4} e^{ak/8}
 \left| A_k(X)-C_k\sqrt X+B_k X^{1/3}\right|
       \ll_\varepsilon X^{1/4+\varepsilon}\qquad(X\ge1).          \tag{15}
\]
Both coefficient sequences are exponentially summable with this weight.

Indeed the quarter-power estimate gives
\(F_k(T)\le F_4(T)\ll_a T^{1/4+a/8}\) uniformly in \(k\). If a dyadic
shell \(T\le L_k<2T\) is nonempty then \(e^{ak/8}\ll_a T^{a/2}\)
by (14), and only \(O(\log(2T))\) lengths occur. Take \(\eta=a/4\).
Since \(D_k^2\le L_k\), summing \(e^{ak/8}D_k^\eta\) over all
lengths and all progressions in the shell costs
\[
       O_a(T^{1/4+3a/4}\log(2T))=O_a(T^{1/4+a}).
\]
Here the progressions are reduced. The exponent is strictly between
\(1/6\) and \(1/3\). Use (3) and the uniform multiplier estimate.
For \(L_k\le X\) multiply the shell bound by \(O((X/T)^{1/6})\).
For \(L_k>X\) use the two powers \(1/2,1/3\) instead. The shell
straddling \(X\) may be split. The geometric sums give (15), and the
same estimate on the two infinite coefficient series gives the claimed
summability. In particular all fixed polynomial weights in \(k\) are
allowed with the same exponent, with a constant depending on the weight.

## Maximal progressions in a finite interval

Call a progression maximal if it cannot be extended at either end by one
term **with the same step** among the positive powerful integers at most
\(X\). Write \(M_k(X)\) for their number of length exactly \(k\), and
\(\Delta^2 f_k=f_k-2f_{k+1}+f_{k+2}\).

**Theorem AP-M.** In (15) one can replace \(A_k,C_k,B_k\) by
\(M_k,\Delta^2 C_k,\Delta^2 B_k\), respectively. Moreover
\[
                  \Delta^2 C_k>0,\qquad \Delta^2 B_k>0
                    \qquad(k\ge4).                             \tag{16}
\]
Thus the cube-root term for exact maximal length is strictly negative.

Each extendible end gives one copy of \(A_{k+1}\) and extending both
gives \(A_{k+2}\). Inclusion-exclusion gives \(M_k=\Delta^2 A_k\)
and hence the error estimate. Positivity of the second coefficient
requires a further argument.

For \(s=1/2,1/3\), independently allow each prime \(p\) with probability
\[
   \rho_s(p)=p^{-2s}\frac{1+p^{-s}}{1+p^{-3s}}
            =\frac{1}{p^{2s}-p^s+1}\in(0,1).
\]
Call an integer admissible when every prime of valuation one in it
is allowed. For real \(x\ge1\) count progressions of admissible
integers up to \(x\) with \(\gcd(u,v)=1\), writing \(N_k(x)\)
for this random count. Only finitely many primes enter at each \(x\).
A progression has probability \(\prod_{p\mid D_k}\rho_s(p)\).
Since \(\int_H^\infty sx^{-s-1}dx=H^{-s}\), (3) gives
\[
 \int_1^\infty sx^{-s-1}\mathbb E_s N_k(x)\,dx
   = \sum_q q_{k-1}^{-s}\prod_{p\mid D_k(q)}\rho_s(p)
   = \begin{cases}C_k/K_1 &s=1/2,\\ B_k/(-J_1)&s=1/3.\end{cases}
\]
All summands are nonnegative and both integrals finite. At either
end extension preserves the gcd with the step, so the second difference
of \(N_k(x)\) counts maximal admissible progressions and is nonnegative.
For \(k\le x<k+1\), allowing every prime through \(k\) gives the maximal
progression \(1,\ldots,k\) with positive probability. Integrating proves
(16). Summing over \(k\ge4\) gives the two constants \(C_4-C_5\)
and \(B_4-B_5\) for all maximal progressions of length at least four.

**Open question AP-L.** Does \(k^{-1}\log H_k\) converge, and what are
its lower and upper limits? Equivalently, for the longest length
\(K(X)=\max\{k\ge4:H_k\le X\}\) at large \(X\), find the sharp
constants in \(K(X)/\log X\). The bounds (14) give the interval
\([1/2,2]\) for limit points of both ratios. Prefix restriction gives
\(H_{k+1}>H_k\), so the lower and upper limits for one ratio are the
reciprocals of the upper and lower limits for the other. The same
minimum controls the coefficient tails. For \(s=1/2,1/3\) let \(V_s(k)\)
be the integral above. Then
\[
 H_k^{-s}\le V_s(k)\ll_\delta H_k^{\,1/4+\delta-s}
             \qquad (0<\delta<1/12).
\]
For the lower bound retain a minimizer and use \(R_D(s)\ge1\).
For the upper bound start the fixed-length dyadic sum at \(H_k\)
and use \(F_k\le F_4\), with the exponent losses chosen to sum to
\(\delta\). These estimates do not identify a limiting rate.
