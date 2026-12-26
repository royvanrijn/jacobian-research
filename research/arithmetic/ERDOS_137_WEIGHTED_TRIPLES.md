# Two restricted triple lists from one weighted inequality

Write \(w(t)=\prod_{p\parallel t}p\). For \(N\ge2\) consider the conditions
\[
  w(N-1)\mid6,\qquad c=w(N)\mid30,\qquad w(N+1)\mid6.             \tag{1}
\]
Call the centers with \(5\nmid c\) the set \(T\), and those with
\(5\mid c\) the set \(T_5\). In the latter case \(5\parallel N\).
We prove the two lists in [Pham, Theorem 1.2(a)](https://hexagonmath.org/pdf/2612.04745v1#page=3)
from the weighted inequality [(W)](ERDOS_137_LARGE_SIMPLE_PRIMES.md#short-blocks-above-the-finite-range)
of [An, Lemma 3](https://github.com/dawncx0825/jsp-000141-erdos-137/blob/440bfff66c97b0fa8dfd8b6299a359ba4e201a54/Erdos-137.tex).
The finite argument has its own bounds and calculation. Pham uses a
different spectral estimate and the two-lattice search of
[page 10](https://hexagonmath.org/pdf/2612.04745v1#page=10). Here an ideal
of index dividing six absorbs the simple factors of the upper neighbor.
This keeps the short-vector limit below \(2^{16}\) even at height \(2^{79}\).

## A finite bound and its consequence

Write \(N=c b^3 x^2\), with \(b\) the product of primes of odd valuation
at least three in \(N\). Then \(b\) is squarefree and coprime to \(c\).
Put \(d=b/\gcd(b,6)\) and
\[
 B=\left\lceil(137+u_2+u_3+114\,{\bf1}_{5\mid c})/10\right\rceil .
\]

| \(p\) | \(p\mid c\) | \(p\mid b\) | \(p\nmid cb\) |
|---|---:|---:|---:|
| \(u_2\) | 153 | 49 | 207 |
| \(u_3\) | 243 | 78 | 329 |

**Theorem 1 (Finite exclusion).**
Every solution of (1) outside
\(2,3,5,49\) satisfies both
\[
 N\ge10^{19}, \qquad N\lfloor\sqrt{d^3}\rfloor>2^B.             \tag{2}
\]
This assertion uses no spectral hypothesis.

**Corollary 2 (Restricted lists).**
Assuming (W), we have
\(T=\{2,3,49\}\) and \(T_5=\{5\}\).

*Proof of the corollary.* At a new solution \(N>2^{63}\) and \(w(N)\le30\),
so the size and stability hypotheses of (W) hold. The simple prime
product above three in \(N^2-1\) is one since the neighbors share no
odd prime. That in \(N\) is either one or five. In the
[bit ceilings of Proposition 4](ERDOS_137_LARGE_SIMPLE_PRIMES.md#short-blocks-above-the-finite-range)
a prime dividing \(b\) receives the cost for valuation at least two.
For \(p\nmid cb\) take the larger cost allowed for \(p=2,3\).
The left side of (W), divided by \(A\), is at least
\(\log N+\tfrac32\log d\), since \(Z-Y>A/2\). The right side in the same
units is at most \(B\log2\). Thus \(N\sqrt{d^3}\le2^B\), contradicting
(2). The four small centers satisfy (1) directly. \(\square\)

## Proof of the finite exclusion

For \(N\le2^{26}+1\), mark the numbers up to \(2^{26}+2\) of the form
\(c' b'^3 x'^2\) for \(c'\) dividing 6 or 30, separately. A number is
marked exactly when its simple prime product divides the chosen mask.
Indeed the canonical factorization above suffices, and conversely
each prime of exponent one must come from \(c'\). The two tables give
precisely the four centers in the corollary. For \(2^{26}+1\le N<10^{19}\)
all three entries would belong to the set with no simple prime above
13, contrary to the [scaled interval enumeration](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth).

For the second bound we allow the overlap \(N>2^{63}\). Put
\[
 H=\left\lfloor 2^B/\lfloor\sqrt{d^3}\rfloor\right\rfloor .
\]
We only need \(H>2^{63}\). Since \(B\le79\), this implies \(b<10000\).
Indeed \(b\ge10000\) gives \(d\ge1667\) and
\(\lfloor\sqrt{1667^3}\rfloor>2^{16}\).
The [checker](verify_erdos137_weighted_triples.cpp) finds the following
numbers of eligible \(b\).

| \(c\) | 1 | 2 | 3 | 6 | 5 | 10 | 15 | 30 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 3 | 0 | 0 | 0 | 412 | 41 | 10 | 1 |

### Handling the upper neighbor

For each of these 467 pairs put \(s=cb\). We first search for
\(2\le N=sh^2\le H\) with \(w(N+1)\mid6\), relaxing \(b\mid h\).
Use the [odd-center construction](ERDOS_137_ODD_CENTERS.md#two-lattices-for-the-upper-test)
with the following choices covering both parities. Write
\[
 \omega^2=-s,\quad
 \delta=\begin{cases}2&s\equiv3\pmod4\text{ and }h\text{ odd},\\
                      1&\text{otherwise},\end{cases}\qquad
 e=\delta-1,\quad \theta=(e+\omega)/\delta,\quad
 O=\mathbb Z+\mathbb Z\theta .
\]
Then \(\theta^2=e\theta-t\), \(t=(s+e)/\delta^2\), and
\[
 \alpha=(1+h\omega)/\delta\in O,\qquad
 m=\operatorname{Nm}\alpha=(N+1)/\delta^2,\qquad
 \rho=w(m)\mid6,\qquad C=m/\rho .
\]
Here \(C\) is powerful and coprime to \(\rho\), and \(m\) is coprime to
\(s\). If \(\delta=1\) then \(m\) is odd or \(m\equiv2\pmod4\), so
\(C\) is odd. If \(\delta=2\) the trace of \(\alpha\) is one.
In particular \(\gcd(C,\operatorname{Tr}\alpha)=1\) in both cases.

Write \(K_j=(j,\alpha)\) for \(j\mid m\). The identities
\[
 K_j\bar K_j=jO,\qquad K_jK_l=K_{jl}\quad(jl\mid C)
\]
for divisors of \(C\) follow as in the
[completeness argument](ERDOS_137_ODD_CENTERS.md#why-every-eligible-center-occurs).
The first product lies in \(jO\) and contains \(j^2,j\operatorname{Tr}\alpha\).
The second contains \(jl,j\alpha,\alpha^2\), which recover \(\alpha\)
using its trace and norm. For \(R=K_\rho\) we also have
\(R\bar R=\rho O\), since the product lies in \(\rho O\) and contains
\(\rho^2,m\) with gcd \(\rho\). Finally \(RK_C=\alpha O\) by
coprimality of \(\rho,C\) and \(\rho C=m\). No maximal-order assumption
is needed.

Write \(C=D^2 E^3\), \(X=K_D,\ Y=K_E,\ L=XY,\ w_0=DE\).
Then \(\alpha O=RX^2Y^3\), \(L\bar L=w_0 O\).
Take a shortest nonzero \(z\in L\) and put
\(J=z\bar L/w_0,\ a=\operatorname{Nm}(z)/w_0\).
Thus \(J\subset O,\ LJ=zO,\ J\bar J=aO\).
For an ideal \(I\) with \(I\bar I=jO\), the \(\theta\)-coordinates
of \(u\bar v\) for \(u,v\in I\) are signed determinants, so
\([O:I]=j\). Neither \(R\) nor \(J\) lies in \(kO\) for any
integer \(k>1\). This follows from the squarefree index of \(R\),
and for \(J\) from \(LJ=zO\), which would give \(z/k\in L\).
Closure under \(\theta\) shows that the second coordinates generate
\(\mathbb Z\), since any common factor divides the first coordinates too.

Hence both ideals have the form \(\mathbb Zj+\mathbb Z(y+\theta)\).
Closure is equivalent to \(j\mid n_y=y^2+ey+t\). The product with the
conjugate divided by \(j\) is spanned by \(j,y+\theta,y+\bar\theta,n_y/j\).
It equals \(O\) exactly when \(\gcd(j,2y+e,n_y/j)=1\).
For \(R\) try every \(y\bmod\rho\). For \(J\) use \(j=a\) and
\(|2y+e|\le a\). Since \(y+\theta=z\bar v/w_0\) for some nonzero
\(v\in L\), we have \(a^2\le n_y\le a^2/4+s/\delta^2\). This gives
\(3\delta^2a^2\le4s\).

Form \(U=\bar R J^3,\ V=R\bar J^2\) and the normalized norms
\(q_U=\operatorname{Nm}/(\rho a^3),\ q_V=\operatorname{Nm}/(\rho a^2)\).
The displayed ideal products give integral forms and
\(U^2V^3=\rho^2 a^6 R\). The required pair occurs among the vectors
\(u\in U,v\in V\) with
\[
  \rho\delta^2 q_U(u)^2 q_V(v)^3\le H+1,\qquad
  \left|\ell\left(\frac{u^2v^3}{\rho^2a^6}\right)\right|=1,
\]
where \(\ell=\operatorname{Re}\) for \(\delta=1\) and
\(\ell=\operatorname{Tr}\) otherwise. Indeed take
\(u=\rho z^3/\alpha,\ v=\bar z^2\alpha/w_0^2\).
Substituting \(LJ=zO,\ L\bar L=w_0 O\) and \(\alpha O=RX^2Y^3\)
gives \(uO=XU,\ vO=YV\) and the quotient inside \(\ell\) is
\(\alpha\) itself. Conversely the quotient for any hit is in \(O\)
and up to sign has the form \((1+h\omega)/\delta\). Its norm yields
\(N=\rho\delta^2 q_U(u)^2 q_V(v)^3-1\).
The absolute value permits independent sign changes of the two vectors.

### Exhausting the vectors

The function `lattice` generates the ideal products, checks the index by
the gcd of determinants and verifies containment of all generators in
the triangular basis of that index. Gauss reduction gives basis vectors
\(u_0,v_0\) with
\(-\|u_0\|^2/2\le\langle u_0,v_0\rangle\le0\) and
\(\|u_0\|\le\|v_0\|\). The rays \(u_0,u_0+v_0,v_0,-u_0\) split a half
plane into three unimodular cones with nonnegative inner products.
Both required vectors are primitive in their lattices, since any
integer factor greater than one would divide the value of \(\ell\).

One normalized norm is at most \(((H+1)/(\rho\delta^2))^{1/5}\).
Try both choices of this short vector. Enumerate coprime coordinates
\(j\ge1,k\ge0\) in each cone up to the norm limit. The norm is
nondecreasing in both coordinates. Skip a short norm sharing a prime
with \(\rho s\), since it must divide \(C\).

For a fixed short vector the other has exponent \(r=2\) or \(3\).
Test the first ray of each cone. In its interior recursively insert the
sum of the rays, retaining the two resulting unimodular cones. This
visits every primitive interior vector by the subtractive Euclidean
algorithm on its positive coordinates. The inserted vector has least
norm among interior vectors, giving the stopping test from \(H\).
Store the doubled norm and the degree-\(r\) functional as symmetric
multilinear values on tuples of rays. Adding adjacent values implements
subdivision by multilinearity. If all functional entries have one weak
sign, the smallest absolute value in the interior is at the inserted
vector. Thus either a coefficient of magnitude above one or an absolute
value above one there suffices to prune in this case.

### Checking the lower neighbor

There are 120 hits above \(2^{63}\) counted with multiplicity. For 28
of them \(s b^2\mid N\), as required by \(b\mid h\). Each has
\(w(N-1)\nmid6\). The test removes primes below \(2^{16}\), rejecting
a simple factor above three immediately. Since \(N-1<2^{80}\), at most
four prime factors with multiplicity remain. Such a remainder is
powerful exactly when it is a square or a cube, including one.
This proves (2). \(\square\)

## Even centers and order sweeps

There is a shorter route from (W) to Erdős #364. It uses neither list
nor any lattice search. If three consecutive positive integers are
powerful, the center \(N\) is even. Otherwise one neighbor is two
modulo four. For an even center the three integers are pairwise coprime,
so individual powerfulness is equivalent to powerfulness of their product.
By the [all-width result through \(10^{19}\)](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth),
\(N+1>10^{19}\). Then \(w(N)=1\) gives stability and both simple
prime costs above three vanish. Since \(4\mid N\), the same bit
ceilings in (W), even after dropping the extra nonnegative term,
give
\[
  \log_2 N\le (137+49+329)/10=51.5.
\]
This contradicts the lower bound. Thus the even-center case of (W)
alone suffices here. In particular the [base-two order sweep and
admissible Pell index sweeps](ERDOS_137_ODD_CENTERS.md#a-separate-lean-submission-for-step-one)
cannot stabilize under this hypothesis.

One may also combine this even-center argument with the
[separate odd-square and odd-nonsquare exclusions](ERDOS_366_EVEN_POWERS.md#square-successors),
retaining their two spectral estimates and searches.

The [square-successor equivalence](ERDOS_366_EVEN_POWERS.md#the-square-successor-equivalence)
for #366 also requires odd centers. For these use Corollary 2 under
the full (W). A powerful triple product forces membership in \(T\),
since no odd prime divides two entries. But 3 is simple in the product
at each of \(2,3,49\). This argument leaves nonsquare successors open.

## Reproduction

The new computation used GCC 13.3.0. From the repository root run

~~~sh
g++ -std=c++20 -Wall -Wextra -Werror -O3 -fsanitize=signed-integer-overflow -fno-sanitize-recover=all research/arithmetic/verify_erdos137_weighted_triples.cpp -o /tmp/triples137
/tmp/triples137
~~~

The signed integer calculations use up to 128 bits. The compiler flags
abort on signed overflow. All root estimates are corrected by integer
powers in both directions. For each family the set of upper-neighbor
hits through \(2^{26}+1\), before requiring \(b\mid h\), agreed exactly
with direct enumeration of \(h\) using the small table. There were 184
matches summed over the families. The distinct centers after the
divisibility test and the final counts were

~~~text
center 12971951903085436815
center 28890394531209630720
center 33172543728943101125
center 46897872650144505125
center 116903366249966604049
center 804051738503276578560
center 3241121929827149048040
center 9302617316461999622480
center 15989097254349504479045
total 467 lattices 107701 vectors 14777119 cones 1210384339
direct matches 184 high 120 divisible 28
~~~

The [earlier enumeration](EFFECTIVE_ABC_POWERFUL_NUMBERS.md#the-all-width-exclusion-through-ten-to-the-nineteenth)
supplies the middle range. The new computation neither replays that
enumeration nor verifies the analytic inequality (W).
