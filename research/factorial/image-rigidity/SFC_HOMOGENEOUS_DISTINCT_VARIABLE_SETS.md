# Homogeneous Strong Factorial under common dilation

Let \(a_1,\ldots,a_s\) be nonnegative integer exponent columns in
any finite dimension, \(s\ge2\). Assume

* their total degrees are equal,
* each has exactly \(t\) positive entries, and
* the \(s\) sets of positive coordinates are pairwise distinct.

Write \(D\) for the least positive entry. There is no equality
assumption on the multisets of positive exponents.

**Theorem.** Over every characteristic-zero field the following
statements hold, uniformly in the coefficients. Use the actual number
of nonzero terms as the window length.

1. For all sufficiently large integers \(L\), the support
   \(\{La_j\}\) satisfies Strong Factorial at **every** positive start.
2. Already for the given support, if \(D\ge s+1\), Strong Factorial
   holds at every sufficiently large start.

Both thresholds are effective. In particular any fixed homogeneous
support as above has just a bounded set of possible exceptional
dilations. For instance the columns
\((1,5,0),(0,2,4),(3,0,3)\) have three different positive profiles.
Every sufficiently large common dilation of this triangle works
for every coefficient choice and every order. Each variable occurs
twice. The dilation bound below does not reach this example at \(L=1\).

The [separating row theorem, §3](SFC_SEPARATING_ROW_AMPLIFICATION.md#3-an-intrinsic-zero-pattern-theorem)
uses equal positive profiles so all pure moments have the same weight.
[Montgomery and Vaughan, Appendix K, Theorem K.3](https://personal.science.psu.edu/rcv4/571s25/Vol3.pdf)
give a power sum bound for fixed weights in terms of their partial
sums after ordering the bases by modulus. Here the weights vary
with the moment order. The proof below uses a polynomial chosen
from the bases and bounds all the required forward differences of
the weights. This avoids comparing a first-order Stirling error
directly with a much smaller power sum.

## An estimate for varying weights

Use \(2\le r\le s,\ n\ge1\). Set
\[
 b=(32s)^{-s},\qquad A=(b/4)^s,\qquad
 \epsilon=A/(2^{s+2}s).
\]
Let \(z_j\in\mathbb C\) with \(\max|z_j|=1\), and \(C_j>0\).
Suppose the errors \(e_j\) on the orders \(n,\ldots,n+r-1\)
satisfy
\[
             |\Delta^l e_j(n)|\le\epsilon n^{-l}
                         \qquad(0\le l<r),                       \tag{1}
\]
including \(l=0\). Then
\[
 \max_{0\le q<r}\left|\sum_{j=1}^r C_j z_j^{n+q}(1+e_j(n+q))\right|
             \ \ge\ 2^{-s} A\,(\min C_j)n^{1-r}.                \tag{2}
\]

To prove this, put
\[
 d_{jl}=|z_j-z_l|,\qquad
 W_j=C_j|z_j|^n\prod_{l=1}^r (d_{jl}+|z_j|/n).
\]
Include the factor \(l=j\). Choose \(i\) maximizing \(W_j\).
Then \(W_i\ge(\min C_j)n^{-r}\) by a unit-modulus base and
\(Z=|z_i|>0\). Among the \(s\) disjoint intervals
\([ (32s)^{-h},(32s)^{1-h})\), \(1\le h\le s\), at least one
contains no \(nd_{ij}/Z\), since there are at most \(s-1\) nonzero
distances. Write \(\delta\) for its left endpoint. Put
\[
 U=\{j:d_{ij}<\delta Z/n\},\quad k=|U|,\quad
 P(X)=\prod_{l\notin U}(X-z_l)=\sum_{q=0}^{r-1}p_q X^q .
\]
Thus \(k\ge1\), all omitted points in the product have modulus
at least \(Z/2\), and \(d_{il}\ge32s\delta Z/n\) outside \(U\).
Write \(H=C_i Z^n|P(z_i)|\). For \(l\in U\) the corresponding
factor of the product in \(W_i\) is at most \(2Z/n\).
Outside \(U\), \(d_{il}/(d_{il}+Z/n)\ge b/2\). Consequently
\[
             H\ge A W_i (n/Z)^k\ge A(\min C_j)n^{1-r}.            \tag{3}
\]

Apply the linear combination with coefficients \(p_q\) to the
sums in (2). The part without errors is
\(\sum_{j\in U}C_j z_j^nP(z_j)\). For \(j\in U\),
\[
 \left|\frac{z_j^nP(z_j)}{z_i^nP(z_i)}-1\right|
 \le\exp\left(\delta+\frac{r-k}{32s}\right)-1<1/4 .
\]
Indeed the \(n\) base factors differ from one by at most
\(\delta/n\) and each of the polynomial factors by at most \(1/(32s)\).
Projecting onto the direction of \(z_i^nP(z_i)\) gives modulus
at least \(3H/4\). Positivity of the constant weights matters here.

Newton expansion gives the exact error identity
\[
 \sum_q p_q z_j^q e_j(n+q)=
        \sum_{l=0}^{r-1}\frac{z_j^l P^{(l)}(z_j)}{l!}\Delta^l e_j(n).
\]
By (1) and the product formula for \(P\), its modulus is at most
\(\epsilon\prod_{l\notin U}(d_{jl}+|z_j|/n)\).
For each missing factor \(l\in U\),
\(d_{jl}+|z_j|/n\ge |z_l|/n\ge Z/(2n)\).
After multiplying by \(C_j|z_j|^n\) and summing, the error is at
most \(s\epsilon W_i(2n/Z)^k\le H/4\) by (3).
Thus the linear combination has modulus at least \(H/2\).
Use \(\sum|p_q|\le2^{r-k}\) to obtain (2). This proof includes
repeated and zero bases.

## Pure factorial moments

Pass to the active columns, numbering them \(1,\ldots,r\). A single
monomial is immediate. Take complex coefficients \(u_j\), and let
\(d\) denote the common total degree. Define
\[
 C_j=\prod_{a_{ij}>0}\sqrt{a_{ij}},\qquad
 z_j=u_j\prod_{a_{ij}>0}a_{ij}^{a_{ij}},\qquad
 B_m=(m/e)^{dm}(2\pi m)^{t/2}.
\]
Rescale all coefficients by the same positive constant so that
\(\max|z_j|=1\). With \(H_{j,m}=\prod_i(ma_{ij})!\),
\[
 \frac{u_j^m H_{j,m}}{B_m}=C_j z_j^m(1+e_j(m)),\qquad
 1+e_j(w)=\exp\left(\sum_{a_{ij}>0} R(a_{ij}w)\right).
\]
Here \(R\) is the logarithmic Stirling remainder. For comparison,
[Binet's formula, DLMF 5.9.10](https://dlmf.nist.gov/5.9.E10)
gives an integral representation in the right half-plane.
For the integer arguments here one can construct the analytic
extension needed for differences directly. Put
\[
 R(x)=\sum_{h\ge0}\int_0^1\frac{v(1-v)}{2(x+h+v)^2}\,dv,
                       \qquad \Re x>0.
\]
At positive integers this agrees with
\(\log(x!)-(x+1/2)\log x+x-\tfrac12\log(2\pi)\).
Indeed the latter tends to zero by Stirling's formula and its
value at \(x\) minus the value at \(x+1\) is
\((x+1/2)\log(1+1/x)-1\), exactly the first integral by parts.
The sum converges locally uniformly. For \(u=\Re x\ge1\),
\[
 |R(x)|\le \tfrac1{12}\sum_{h\ge0}(u+h)^{-2}
                \le (u^{-2}+u^{-1})/12\le 1/(4u).
\]
Since \(D\ge s+1\) in the applications, we have \(Dn\ge2\).
On any disk of radius \(n/2\) about a real \(w\ge n\), the exponent
in \(1+e_j\) has modulus at most \(t/(2Dn)\).
If \(t/(Dn)\le1\), then \(|e_j|\le t/(Dn)\) there.
Cauchy's estimate for the \(l\)-th derivative and integration on
the unit \(l\)-cube give
\[
 |\Delta^l e_j(n)|\le l!(2/n)^l\,t/(Dn).
\]
In particular (1) and (2) apply if
\[
                         (2s)^s t/(Dn)\le\epsilon.               \tag{4}
\]
The normalized pure moments vary in order even after the elementary
factors have been taken out. The scaled differences in (1) control
this variation for the whole window.

## Suppression relative to distinct pure moments

For a composition \(k_1+\cdots+k_r=m\) put
\[
 C(k)=\frac{m!}{\prod_j k_j!},\qquad K_i=\sum_{a_{ij}>0} k_j,\qquad
 R(k)=\frac{\prod_i(\sum_j a_{ij}k_j)!}
                  {\prod_j H_{j,m}^{k_j/m}}.
\]
Only mixed compositions, with at least two positive counts, occur
in the following estimates. Under (4) their total absolute
contribution to the moment divided by \(B_m\) is at most
\[
                       2(\max C_j)\sum_k C(k)R(k),               \tag{5}
\]
by the weighted geometric mean of the absolute pure terms.

We use the row inequality from
[the separating row proof, (9)–(11)](SFC_SEPARATING_ROW_AMPLIFICATION.md#31-a-rowwise-factorial-gap-inequality)
with the geometric mean in place of a common endpoint. Explicitly,
\[
 R(k)\le\prod_i\frac{(DK_i)!}{((Dm)!)^{K_i/m}}
              \le \binom m{K_h}^{-D}\quad\text{for every row }h. \tag{6}
\]
For the first bound let \(g\) interpolate \(\log(l!)\) linearly
between integers. Conditional Jensen on the positive entries of a
row bounds the log loss below by
\((K_i/m)g(mx)-g(K_i x)\), with \(x\) their weighted average.
This expression increases for \(x\ge D\) by convexity, giving the
factor at \(D\). A zero count gives factor one. Each factor is at
most one. Since \(\sum_i K_i=tm\), the numerator product outside
row \(h\) is at most \(((Dm)!)^{t-1}(D(m-K_h))!\), by transferring
units from smaller to larger entries up to the cap \(Dm\).
Finally \(\binom{Dm}{DK_h}\ge\binom m{K_h}^D\) by choosing separately
in \(D\) disjoint blocks of size \(m\).

Write \(V=\max_h\binom m{K_h}\). At most \(r-1\) binary rows
distinguish the columns, by refining a partition until all blocks
are singletons. Encoding each word of multiplicities \(k\) by
those binary words gives \(C(k)\le V^{r-1}\).
Also \(V\ge m\) since some row splits the active colors of a
mixed composition. Hence, for \(D\ge s+1\),
\[
 \sum_k C(k)R(k)\le(m+1)^{r-1}m^{r-1-D}
                           \le2^{s-1}m^{2s-2-D}.                \tag{7}
\]

## Uniformity in the starting order after dilation

Let \(\kappa=(\max C_j)/(\min C_j)\) over the original list,
so every sublist has ratio at most \(\kappa\). Sufficient conditions
for all starts are
\[
 D\ge3s-2,\qquad (2s)^s t/D\le\epsilon,\qquad
                   2^{D-3s+3}\ge 2^{2s+1}\kappa/A .             \tag{8}
\]
Indeed at an order \(m\in[n,n+r-1]\) supplied by (2), there is
no mixed term if \(m=1\). Otherwise (5) and (7) are at most
\[
 2^s(\max C_j)\,2^{-(D-3s+3)}n^{1-s}
                 \le 2^{-s-1}A(\min C_j)n^{1-r}.
\]
Thus at least half the lower bound in (2) survives in the
normalized actual moment. Replacing every column by \(La_j\)
multiplies \(D\) by \(L\) and every \(C_j\) by the same \(L^{t/2}\).
Condition (8) holds for every sufficiently large \(L\). The bound
is conservative, and the proof is independent of the dimension.

## Eventual windows with smaller exponents

For the second assertion assume only \(D\ge s+1\), and take \(n\)
large enough for (4) and \(n\ge2s^2\). We improve (7) by splitting
the mixed compositions according to \(u=m-\max k_j\).

If \(1\le u\le s^2\), fix a leading column with count \(m-u\).
Every other column is positive somewhere this one is zero,
by distinctness and the common number of positive entries.
On the rows missing from the leading column, \(K_i\le u\) and
\(\sum K_i\ge u\). The first bound in (6), using
\(l!\ge(l/e)^l\) and \(l!\le l^l\) for \(l\ge1\), gives
\[
 R(k)\le (3s^2/m)^{Du}
\]
once \(m\ge3s^2\), by dropping all other factors. There are at most
\(s^{u+1}\) such compositions for a given \(u\), by choosing a
leader and an ordered list of minority colors, and \(C(k)\le m^u\).
Set \(y=s(3s^2)^D n^{1-D}\). For \(y\le1/2\) their summed
contribution to \(\sum C(k)R(k)\) is at most \(2sy\).

If \(u>s^2\), the two largest counts are both at least \(s+1\).
A row separating them gives
\(V\ge\binom m{s+1}\ge(m/(s+1))^{s+1}\).
Thus \(C(k)R(k)\le V^{s-1-D}\le V^{-2}\).
Summing over at most \((m+1)^{s-1}\) choices contributes at most
\(2^{s-1}(s+1)^{2s+2}n^{-s-3}\).

It suffices to take \(n\ge3s^2\) satisfying (4), \(y\le1/2\) and
\[
 2\kappa\left(2sy+2^{s-1}(s+1)^{2s+2}n^{-s-3}\right)
                          \le 2^{-s-1}A n^{1-s}.
\]
After division by \(n^{1-s}\) the left side decreases to zero
because \(D\ge s+1\). Again (5) leaves at least half of (2).
This gives an effective threshold uniform over coefficient choices,
including vanishing coefficients. Finally a finitely generated
field of characteristic zero embeds in \(\mathbb C\), so any
counterexample over any characteristic-zero field would give one
over \(\mathbb C\).

This argument requires the two common counts and the distinct
variable sets. It gives no general descent from \(La_j\) to \(a_j\).
