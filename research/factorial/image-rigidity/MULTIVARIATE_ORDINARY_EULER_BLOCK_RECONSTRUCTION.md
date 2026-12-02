# Reconstruction and nonuniqueness of ordinary Euler blocks

For a fixed terminal, the canceled Euler quotient of an ordinary
factorial pair determines the signed gap multiplicities and the
total sizes of the two common blocks. It also gives a finite exact
test for whether a proposed pair of Euler symbols comes from any
ordinary rows. Nevertheless, distinct fully shared ordinary
profiles can have the same physical upper log-ratio law and
canceled quotient while having different lower moments. This
ambiguity occurs at every terminal and persists for arbitrarily
diffuse tails.

More generally, specifying the entire normalized log-ratio law
at an arbitrary finite set of orders leaves the log-ratio law
at any other prescribed order undetermined, even among ordinary
profiles with identical gap multisets. Matching both orders of a
particular pair gives identical full Euler symbols there, so
those symbols also need not determine the profile at other
orders.

## Rate blocks for literal integer rows

Use the [paired Euler relations](MULTIVARIATE_LINKED_GAMMA_ANGLE_COMPACTIFICATION.md#euler-operator-relations-for-integer-exponent-rows)
at \(n=N-1\). An increasing row \((a,a+d)\), \(a\ge0\), \(d\ge1\)
integer, contributes positive-slope affine factors \(1+s/r\)
with rates
\[
  \mathcal A_n(a,d)=\left\{\frac{na+\ell}{d}:1\le\ell\le a\right\},
  \qquad
  \mathcal R_N(a,d)=\left\{\frac{Na+\ell}{d}:1\le\ell\le d\right\}.
  \tag{1}
\]
The shared block \(\mathcal A_n(a,d)\) occurs in both \(A,B\), and
\(\mathcal R_N(a,d)\) is the surviving numerator block of \(B/A\).
For a decreasing row, reflect the index \(s\mapsto n-s\) and
interchange \(A,B\), normalizing their constants to one, to get
the same increasing description with its smaller exponent.
Equivalently, a decreasing affine factor with positive zero
\(r>n\) becomes an increasing factor of rate \(r-n\).
This separates the two groups since their zeros have opposite
signs before reflection. Equal-exponent rows contribute no
factors.

Fix one orientation and let \(\mathcal R\) be its residual rate
multiset, with \(D_0=|\mathcal R|\). A row of gap \(d\) has all
the fractional parts \(0,1/d,\ldots,(d-1)/d\) exactly once in
\(\mathcal R_N(a,d)\), independently of \(a\). Define \(H_e\)
to count the occurrences of fractional part \(1/e\) in
\(\mathcal R\) for \(e>1\), and let \(H_1\) count integer
rates. If \(g_d\) is the number of gap-\(d\) rows, then
\[
 H_e=\sum_{m\ge1}g_{em},\qquad
 g_d=H_d-\sum_{\substack{m\ge2\\dm\le D_0}}g_{dm}.
 \tag{2}
\]
This recursion determines the gap multiset, working down from
\(D_0\). Also
\[
 \sum_{r\in\mathcal R_N(a,d)}\lfloor r\rfloor=Na+1,
 \qquad
 \sum a=\frac{\sum_{r\in\mathcal R}\lfloor r\rfloor-H_1}{N}.
 \tag{3}
\]
For the row formula, subtract the sum \((d-1)/2\) of its
fractional parts from its rate sum \(Na+(d+1)/2\).
The right side of (3) is the common-block degree for the
orientation. Thus adding any nonconstant common factor to
an actual pair while fixing its residual quotient cannot
produce another ordinary pair. In particular this rules out
literal realization of the
[common-factor counterexample](MULTIVARIATE_POLYA_FREQUENCY_DECONVOLUTION.md#a-collision-with-the-ordinary-upper-law-and-signed-quotient)
by any ordinary rows.

Equations (1)–(3) give a finite literal realization test. Factor
the supplied normalized rational symbols, require rational
affine roots with positive factors on \([0,n]\), and require
the [signed residual assignment](MULTIVARIATE_POLYA_FREQUENCY_DECONVOLUTION.md#what-survives-after-canceling-the-gamma-factors).
Use (2) in each orientation, rejecting negative multiplicities.
Use (3), rejecting a nonintegral or negative total and a
common block of any other size. For the recovered gap multiset
enumerate nonnegative row bases summing to (3). Every candidate
base is bounded by that sum. Check the two multiset equalities
(1) exactly for the orientation, including multiplicities. If
\(\mathcal R\) is empty, the orientation has no unequal rows
and its common block must be empty. This procedure is necessary
by the row formulas and sufficient by multiplying the recovered
row factors. It permits arbitrary equal-exponent rows as they
leave both symbols unchanged.

The actual coefficient scale is also simple. If the two linked
polynomial identities hold with these exact realized symbols
and some \(c>0\), write \(f_{n,k}=[z^k]F_n\). Then
\[
 (k+1)A(k+1) f_{n,k+1}=c(n-k)B(k) f_{n,k}.
 \tag{4}
\]
All denominators are positive on the required range and
\(f_{n,0}=1\), so every coefficient is determined. The upper
polynomial is \(A(D)F_n+cz B(D)F_n\). Replacing \(c\) by another
positive constant only changes the common argument scale.
Thus an exact match to the full literal blocks determines
ordinary coprimality at that terminal, regardless of a common
positive change of variable.

**Uniqueness for certain gaps.** Suppose for every gap \(d\)
present, every interval of \(N\) consecutive integers contains
an integer coprime to \(d\). Then the residual multiset alone
determines all the rows in the orientation, up to equal rows.
This condition holds, in particular, for \(d\le N\) or if
\(d\) is a prime power. Indeed, in a difference of two row
multisets with equal residual rates, take the largest gap \(d\)
with differing rows, and its smallest base \(a\) whose signed
multiplicity is nonzero. Its first \(\min(d,N)\) numerators
\(Na+1,\ldots,Na+\min(d,N)\) contain a number coprime to \(d\).
The corresponding rate has reduced denominator \(d\), so
smaller gaps cannot contribute. Later bases of gap \(d\) start
after this numerator, and the earlier signed multiplicities as
well as those at larger gaps are zero. The residue multiplicity
cannot therefore vanish, a contradiction.

## Different ordinary common blocks with exactly the same upper law

All constructions below use increasing rows with positive
smaller exponents. At order \(j\), put
\[
 R_j(a,d)=\sum_{\ell=1}^d t^{(ja+\ell)/d}.
\]
This is a finite sum in the group algebra on rational exponents,
where \(t^x t^y=t^{x+y}\). Encoding rate multisets this way gives
the identity
\[
 R_j(a,d)-R_j(a+1,d)
   =(1-t)\sum_{\ell=1}^j t^{(ja+\ell)/d}.                 \tag{5}
\]
It follows from the finite geometric series. The same identity
with a height change from \(na\) to \(Na\) in the numerator
gives \(R_n(a,d)-R_N(a,d)=(1-t)\sum_{r\in\mathcal A_n(a,d)}t^r\).

For literal ordinary rows, \(R_j\) together with the gap multiset
determines the exact law, including its original scale. The
single-row transform under the order-\(j\) tilt is
\[
 \frac{\Gamma(ja+1+ds)}{\Gamma(ja+1)}
    =d^{ds}\prod_{\ell=1}^d
       \frac{\Gamma((ja+\ell)/d+s)}{\Gamma((ja+\ell)/d)} .
 \tag{6}
\]
This is [Gauss's multiplication formula](https://dlmf.nist.gov/5.5.E6).
Different rate multisets give distinct pole multisets by (6):
the complete negative pole rays are encoded by \(R_j/(1-t)\).
The series is locally finite on bounded rate intervals,
and multiplying by \(1-t\) recovers \(R_j\).

Take fixed integers \(1\le a<b\), a terminal \(N\ge2\), and
\[
  P=\{Na+1,\ldots,Na+N\},\qquad Q=\{Nb+1,\ldots,Nb+N\}.
\]
Let \(L\) be any common multiple of the integers in \(P\cup Q\).
Use the following two ordinary profiles, written as (base,gap):
\[
\begin{array}{c|cc}
 &u\in P&v\in Q\\ \hline
 {\rm I}&(b,L/u)&(a+1,L/v)\\
 {\rm II}&(b+1,L/u)&(a,L/v).
\end{array}
\]
Both profiles have \(2N\) fully shared rows and the same gap
multiset. At order \(N\), (5) makes their \(R_N\) difference
equal to \(1-t\) times the difference between the two identical
product multisets \(\{uv:u\in P,v\in Q\}\) and
\(\{vu:v\in Q,u\in P\}\), divided by \(L\) in the exponents.
Hence the entire upper log-ratio law agrees by (6). In
particular \(B/A=M_N(s+1)/(M_N(1)M_N(s))\) agrees.

At \(n=N-1\), write \(P'=\{na+1,\ldots,na+n\}\) and
\(Q'=\{nb+1,\ldots,nb+n\}\). The difference of their **common**
rate multisets is the signed sum on
\(\{uv':u\in P,v'\in Q'\}/L\) minus
\(\{vu':v\in Q,u'\in P'\}/L\), by (5) and the upper equality.
Both common degrees agree, but the difference of the sums of
their rates is
\[
                  -\frac{Nn(b-a)}{2L}\ne0 .                 \tag{7}
\]
For example, the checker uses \(N=15,a=1,b=2\) and the least
common multiple for \(L\). The two lower first coefficients
are distinct in that case, as shown by exact rational arithmetic.
The general lower coefficient distinction for sufficiently large
\(L\) follows from the argument below.

## Matching any finite set of orders

Let \(J\) be any finite set of positive integers, and let
\(j_*\ge1\) be outside \(J\). List \(J\cup\{j_*\}\) in increasing
order as \(j_1,\ldots,j_m\). In the multiplicative monoid ring
on the positive integers write \([u][v]=[uv]\), with distinct
integers a free additive basis. For distinct positive bases
\(a_i\) to be chosen, form the square matrix
\[
                      T_{\ell i}=\sum_{r=1}^{j_\ell}[j_\ell a_i+r].
\]

Choose distinct primes \(p_i\) exceeding \(\sum_\ell j_\ell\)
and \((\max_\ell j_\ell)^2\). For the base \(a_i\), require
\(a_i\equiv-1/j_i\bmod p_i\). For every other base \(a_k\),
choose its residue modulo \(p_i\) to avoid all congruences
\(j_\ell a_k+r\equiv0\bmod p_i\) with \(1\le r\le j_\ell\).
There are at most \(\sum_\ell j_\ell<p_i\) excluded residues,
so all choices exist. The Chinese remainder theorem supplies
distinct positive bases with these residues. In column \(i\),
a factor with marker \(p_i\) can occur only in a row of order
\(j_\ell\) divisible by \(j_i\). Indeed the congruence reduces
to \(j_i r-j_\ell\equiv0\bmod p_i\), and the size bound on the
prime makes it an equality. No other column contains any term
divisible by \(p_i\). A term of the determinant divisible by
every marker must therefore use the diagonal, because in
each column its chosen row order is at least the diagonal one.
It must also take the \(r=1\) term from each diagonal entry.
This produces exactly one term divisible by all markers, with
coefficient \(+1\), so the determinant is nonzero.

Take the cofactor vector of the row of order \(j_*\), writing
its \(i\)-th entry as \(C_i=\sum_u c_{i,u}[u]\). Its pairing
with a row is zero at each \(j\in J\) and is the nonzero
determinant at \(j_*\). Fix a common multiple \(L\) of the
support integers \(u\) of the cofactor vector. For \(c_{i,u}>0\)
put \(c_{i,u}\) copies of \((a_i,L/u)\) into profile I and
\((a_i+1,L/u)\) into profile II. For \(c_{i,u}<0\) put
\(-c_{i,u}\) copies into the opposite profiles. Each replacement
preserves the gap multiset between the two profiles. Map the
monoid ring into finite rational-exponent sums by the additive
map \([x]\mapsto t^{x/L}\). The differences of \(R_j\) are
\(1-t\) times the images of their cofactor row pairings by (5).
This map is injective, so by (6) the physical laws agree
exactly at each order in \(J\) and differ at \(j_*\).

Write \(\sum_x\sigma_x[x]\ne0\) for the cofactor pairing at
\(j_*\), or for the signed product difference at \(n\) in
the explicit two-profile construction. For each integer \(k\ge1\),
the two normalized positive moment coefficients at that order
have ratio
\[
 \frac{M_j^{\rm I}(k)}{M_j^{\rm II}(k)}
      =\prod_x\left(\frac{x}{x+kL}\right)^{\sigma_x}.
 \tag{8}
\]
To see this use the rising products from (6). The \(1-t\)
factor in the signed rate differences pairs the terms
\(x/L+\ell\) and \(x/L+1+\ell\) for \(0\le\ell<k\), which
telescope. The common gap factors cancel. As a rational
function of \(kL\), the right side is nonconstant because the
order at \(-x\) is \(-\sigma_x\). It equals one at finitely
many positive values of \(kL\). Taking \(L\) sufficiently
large therefore makes all the positive-index normalized
coefficients of the target polynomial differ.

The two profiles can even be chosen with the same multiset of
smaller exponents as well as gaps. Combine I at scale \(L\)
with II at scale \(2L\), and compare with II at scale \(L\)
combined with I at scale \(2L\). The base multiset and the
gap multiset agree by construction. The target ratio is
\(H(kL)/H(2kL)\), where \(H\) is the nonconstant rational
function in (8). This quotient is not identically one because
a nonconstant rational function cannot be invariant under
doubling its argument. Thus these target coefficients also
differ for sufficiently large \(L\).

## The ambiguity persists with arbitrarily diffuse tails

In either construction, add \(h d\) to both exponents of every
row of gap \(d\), for the same integer \(h\) in both profiles.
At order \(j\), \(R_j\) is simply translated by \(jh\) in its
rates. Gap multisets remain unchanged and all prescribed matched
laws still agree by (6). At the target order the analogue of
(8) is
\[
              \frac{G(jh)}{G(jh+k)},\qquad
              G(z)=\prod_x(z+x/L)^{\sigma_x}.
\]
The function \(G\) is a nonconstant rational function, and
its nonzero derivative has a fixed nonzero sign on some positive
tail. Thus every positive target coefficient differs for all
sufficiently large integer \(h\). Meanwhile the maximum relative
gap tends to zero, and the total tail curvature is at most
\(\sum d/(h+1)\), which also tends to zero because this gap
multiset is fixed. Appending the two tails to the same fixed
ordinary core preserves the agreements and distinctions,
because all normalized transforms are multiplied by the same
nonvanishing core factors at the positive indices.

These statements describe literal profile information lost by
restricting to marginal laws at selected orders. In particular
the canceled quotient and upper law cannot recover the actual
common affine factors even within ordinary profiles. They do
not exhibit a consecutive factorial collision.

## Exact replay

Run the standard-library checker from the repository root:

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_ordinary_euler_block_reconstruction.py
~~~

It checks the explicit terminal-fifteen trade, including the
common-rate sum and first-moment distinction, and a cofactor
construction preserving both order-three and order-four laws
while changing order two. The proofs above provide the
unrestricted quantifiers.
