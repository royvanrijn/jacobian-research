# Homogeneous factorial windows with small exponent entries

For \(s\) distinct nonnegative integer columns \(a_i\) of common
total degree \(d\) in \(k\) coordinates, put
\[
 u_i=(\sqrt{a_{\nu i}})_\nu,\quad
 L=\min_{i\ne j}\|u_i-u_j\|_2,\quad
 r_i=\#\{\nu:a_{\nu i}>0\},\quad
 C_i=\prod_{\nu:a_{\nu i}>0}2\sqrt{a_{\nu i}} .
\]
A window at \(n\) means the ordinary factorial moments of
\(F=\sum c_i X^{a_i}\ne0\) at \(n,\ldots,n+s'-1\), where \(s'\)
is the actual number of nonzero terms. We work in characteristic
zero, with \(\Lambda(X^a)=\prod_\nu a_\nu!\).

**Theorem 1.** Fix \(k,s\ge2\) and \(\eta>0\). Suppose
\[
                        C_i\ge\eta C_j\quad(r_i>r_j).             \tag{1}
\]
There is a \(T=T(k,s,\eta)\ge1\) such that if \(L\ge T\),
every window at \(n\ge T\) has a nonzero entry for all
coefficient choices. No minimum on the positive entries is needed.

The same conclusion holds at **every** \(n\ge1\) with the
following additional test. In each triple for which the largest
\(C_i\) is at most \(T^{1/4}\) times the smallest, require:

* all three positive-entry counts are equal,
* the three multisets of positive entries below \(T^{1/4}\)
  coincide, including multiplicities.

In particular for fixed dimension and support size **identical
positive lists need only large pairwise square-root distances**
for all orders. This allows all columns to be positive everywhere.
The theorem gives existence of the threshold. In the case of
distinct positive sets the [balanced separation theorem](SFC_BALANCED_COLUMN_SEPARATION.md)
gives an explicit bound independent of dimension for identical lists.

**Theorem 2.** In two variables, for every \(s\ge2\) there is
\(T_s\) such that \(L\ge T_s\) alone implies Strong Factorial at
every positive start, including columns on either axis.
In particular for \(X^{b_i}Y^{d-b_i}\) one can require just
\(|b_i-b_j|\ge 2T_s\sqrt d\) for all pairs.

[Liu and Sun, Theorem 2.6](https://doi.org/10.1017/S0004972719000546)
treat vanishing at every positive order for a homogeneous
bivariate polynomial. The [angular separation theorem](SFC_HOMOGENEOUS_ANGULAR_SEPARATION.md)
gives the bivariate window for a threshold depending on its
start. The [square-root separation theorem](SFC_HOMOGENEOUS_SQUARE_ROOT_SEPARATION.md)
gives a start-independent result in any fixed dimension with
a lower bound on the positive entries. We separate two roles
of that bound. At large orders small boxes suffice, with
a finer estimate outside them. At bounded orders we keep
the small factorials exactly and use positivity when at most
two magnitudes are comparable.

## Unbounded orders

Suppose there were failures with \(L,n\to\infty\), under (1).
As in the square-root proof embed each coefficient field generated
over \(\mathbb Q\) in \(\mathbb C\), delete zero coefficients,
and fix the remaining labels and positive sets along a subsequence.
One label is immediate. We use its normalization
\[
 p_i(y)=\prod_\nu e^{a_{\nu i}-y_\nu^2}
               (y_\nu/u_{\nu i})^{2a_{\nu i}},\qquad
 q_i=c_i\prod_\nu e^{-a_{\nu i}}a_{\nu i}^{a_{\nu i}},
 \qquad f=\sum_i q_i p_i,\quad w(y)=2^k\prod_\nu y_\nu
\]
with zero powers one. Up to nonzero factors the moments are
\(\int f^t w\,dy\) on the positive orthant at integer \(t\).
As there, writing \(\rho_i=k-r_i/2\),
\[
 p_i(y)\le e^{-\|y-u_i\|^2},\qquad
            \int p_i^{t/2} w\,dy\le K C_i t^{-\rho_i} .          \tag{2}
\]
These estimates need only \(u_{\nu i}\ge1\) at positive entries.

Write \(\ell_{ij}=\|u_i-u_j\|\). Use the same eligibility
\(|q_i|\ge |q_j|e^{-\ell_{ij}^2/8}\) for all \(j\).
Use boxes of **fixed small radius** \(R=1/10\) about \(u_i\)
in all coordinates, intersected with the orthant. The local
proof of (2)–(3) of the square-root comparison now applies.
Indeed every active center exceeds \(4R\), and the ratio
\(p_j/p_i\) has modulus at most \(e^{-\ell_{ij}^2/2}\)
on the doubled polydisc in active \(y_\nu\) and inactive
\(Y_\nu=y_\nu^2\) (radius \(2R^2\) in \(Y_\nu\)).
The exponential factors cancel, so evaluate at the moduli,
using \(\sqrt{|Y_\nu|}\) at inactive coordinates. The distance
to \(u_i\) stays bounded and \(p_i\) at this real point is
bounded below by the uniform local Hessian bound and the linear
inactive phase. The pure active Hessian at the center is
\(-4\,\mathrm{Id}\), with uniformly bounded higher derivatives
on this smaller box. The fixed side loss is positive since
\(R>0\). Thus the saddle translation, sector estimate and
difference bounds there give local terms
\[
 z_i^t A_i(t),\quad z_i=q_i\exp(O(e^{-cL^2})),\qquad
 \frac{n^{\rho_i+h}\Delta^h A_i(n)}{C_i}
   =(\pi/2)^{r_i/2}(-1)^h(\rho_i)^{\overline h}+o(1)             \tag{3}
\]
for fixed \(h\) as \(n,L\to\infty\), with the rising factorial.
For ineligible labels set \(z_i=q_i\).

The old outside bound used \(s e^{-R^2/2}<1\), which does
not hold on these boxes. Partition the complement of eligible
boxes at a maximizer \(i\) of \(|q_i|p_i(y)\). If \(i\) is
eligible, we claim a uniform \(c_0>0\) gives
\[
                       |f(y)|\le e^{-c_0}|z_i|p_i(y)^{1/2}.     \tag{4}
\]
Choose fixed \(R_0>R\) so \(s e^{-R_0^2/2}<1/2\).
At distance at least \(R_0\) use \(|f|\le s |q_i|p_i\)
and (2). Closer than \(R_0\), the other summands each have
modulus at most
\[
          |q_i|\exp(\ell_{ij}^2/8-(\ell_{ij}-R_0)^2)
                              \le |q_i|e^{-L^2/2}
\]
for large \(L\). Where \(p_i\le1/(4s^2)\) use maximality
as before. Otherwise divide by \(|q_i|\sqrt{p_i}\) and
use \(p_i\le e^{-R^2}\) off its box. The quotient is at
most \(e^{-R^2/2}+2s^2e^{-L^2/2}\). These bounds prove (4)
since \(|q_i/z_i|\to1\).

For precision, in the unbounded-order filter of the square-root
proof use the maximizing \(p\) of
\[
     W_i=|z_i|^n C_i n^{-\rho_i}
               \prod_{j\ne i}(|z_i-z_j|+|z_i|/n).
\]
Its ineligible-label estimate (4) there is unchanged. It uses
\(|\log(C_i/C_j)|\le2\sqrt k\,\ell_{ij}\), valid down to
entry one. On an eligible part (4) here and (2) give an
integral of \(|f|^n w\) bounded by
\(K e^{-c_0 n}|z_i|^n C_i n^{-\rho_i}\). On all parts
\(|f-z_i|=O(|z_i|)\) by maximality. Thus (5) there makes
the normalized outside integral negligible. That distance
comparison and (3) also discard outside frequencies for
each shift polynomial
\[
       (z-z_p)^h\prod_{j\notin I}(z-z_j),\qquad 0\le h<|I|,
\]
where \(I\) has bounded \(n(z_i/z_p-1)\) after passing to
subsequences.

Inside \(I\) maximality bounds
\((C_i/C_p)n^{(r_i-r_p)/2}\). By (1) a larger count is
impossible and smaller counts have vanishing ratios. On equal
counts take limits \(\omega_i=\lim C_i/C_p\ge0\), with
\(\omega_p=1\). The cluster equations following (5) there
now give vanishing sums of \(\omega_i e^{v_i}\) against
monic polynomials of every degree \(0,\ldots,|I|-1\)
at \(v_i=\lim n(z_i/z_p-1)\). Group equal displacements.
The group containing \(p\) has positive weight, contradicting
the Vandermonde equations. This proves the first assertion.

## Bounded orders and the triple test

For the all-order assertion suppose there were failures along
\(T\to\infty\) with \(L\ge T\), satisfying (1) and the triple
test. It suffices now to treat a fixed positive start. For
each tested order \(t\), the mixed terms are
\(o(\max_i C_i |q_i|^t)\) as in the bounded-order proof of the
square-root theorem. Equivalently, (3) of the balanced separation
proof applies to the ratio to the geometric mean of the pure
factorials, with \(G\ge L^2\). Its proof uses no equality of
the lists for that ratio. There are boundedly many count vectors
and multinomial factors at fixed \(t\).

The exact pure integrals take the form
\[
  \int p_i^t w\,dy
     = C_i t^{-\rho_i}(\pi/2)^{r_i/2}
                 \prod_{\nu:a_{\nu i}>0} E(t a_{\nu i}),\qquad
       E(m)=\frac{m!}{\sqrt{2\pi m}(m/e)^m} .                    \tag{5}
\]
This follows by integrating each coordinate. The extra factors
are bounded above and away from zero and tend to one at
infinity by [Stirling's formula](https://dlmf.nist.gov/5.11.E1).

Pass to subsequences so every pairwise ratio of \(|q_i|\),
\(C_i\) and \(C_i|q_i|^t\) for the finitely many orders has
a limit in the extended nonnegative reals. At each comparable
frequency magnitude scale keep just the labels with largest
\(C_i\) up to bounded ratios. This gives \(g\) groups. A
discarded label is always negligible compared to a retained
label at that frequency scale. The leading groups at \(t\)
are those with \(C_i|q_i|^t\) comparable to the maximum.
If a group leads, every strictly smaller frequency scale
is negligible at every later order. Thus at most \(g-1\)
orders have tied leading groups, since each tie consumes at
least one transition upwards. A group's strictly leading
orders are consecutive by linearity of the log ratios in
\(t\). Some group must lead strictly for at least its own
size in consecutive orders, since otherwise the number of
strict orders would be at most \(s'-g\).

In that group normalize at each order by \(C_p q_p^t\) at
a reference label \(p\). Take nonzero limits of \(q_i/q_p\)
and \(C_i/C_p\) along a subsequence and positive limits of the
other pure factors of (5). For one label cancellation is
impossible. For two, the limiting frequency ratio must have
negative real powers at two consecutive orders, which would
make the ratio itself positive real. For three or more, every
triple in the group satisfies the comparability premise for
large \(T\). Thus the counts agree and the small-entry lists
are identical within the group. The corresponding factors
of (5) are common. The rest tend to one, uniformly at the
finitely many orders since \(k\) is fixed. Dividing by the
common factors leaves consecutive power-sum equations with
positive weights \(\lim C_i/C_p\). They contradict Vandermonde
invertibility on the distinct nonzero limiting ratios after
grouping equal ones. This proves Theorem 1.

## Two variables

Take \(\eta=1\). On an axis \(C_i=2\sqrt d\). For any
interior column \(C_i=4\sqrt{b_i(d-b_i)}\ge4\sqrt{d-1}\),
so (1) holds. Let \(T\) be sufficiently large for Theorem 1.
For clarity we can use **any sufficiently large** \(T\) in
that theorem, by the same sequence-of-failures proof.

In a triple comparable within \(T^{1/4}\), suppose one column
is on an axis or has smaller entry below \(T^{1/4}\). Then
its prefactor is at most \(4\sqrt{d T^{1/4}}\), so every
prefactor in the triple is at most \(4\sqrt d\,T^{3/8}\).
Writing \(b\) for the smaller entry of any interior member
gives \(4\sqrt{bd/2}\le4\sqrt d\,T^{3/8}\), hence
\(b\le2T^{3/4}\). Two members must have the same choice
of smaller coordinate, resolving ties arbitrarily. Their
squared square-root distance is at most \(4T^{3/4}\) by
\((\sqrt x-\sqrt y)^2\le|x-y|\) and equal total degrees.
This contradicts \(L\ge T\). Therefore the whole triple is
interior with empty small-entry lists. The test is automatic.
This proves Theorem 2. Its gap criterion follows from
\(|\sqrt{b_i}-\sqrt{b_j}|\ge |b_i-b_j|/(2\sqrt d)\).

The thresholds are unevaluated. In particular this does not
settle bounded square-root distances, such as supports with
adjacent exponents at large common heights.
