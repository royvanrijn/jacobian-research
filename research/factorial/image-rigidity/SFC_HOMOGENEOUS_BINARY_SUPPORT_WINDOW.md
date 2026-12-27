# A degree-independent window for homogeneous binary supports

Write \(\Lambda(X^uY^v)=u!v!\).
For a homogeneous binary polynomial \(F_i\) of degree \(D_i\),
put \(p_i(t)=F_i(t,1-t)\).

**Theorem.** For positive integers \(s,n,h\) there is a computable
integer \(B(s,n,h)\) with the following property. Take a nonempty
finite list of nonzero homogeneous binary polynomials with complex
coefficients and **at most \(s\) terms in total**. For arbitrary
positive real weights \(c_i\), some order
\[
           m\in\{hn,h(n+1),\ldots,h(n+B(s,n,h)-1)\}
\]
satisfies
\[
       0\ne\sum_i c_i\int_0^1 p_i(t)^m\,dt
            =\sum_i c_i\frac{\Lambda(F_i^m)}{(mD_i+1)!}.          \tag{1}
\]
There is no bound on the degrees, exponent gaps or coefficients.
The equality is the beta integral.

In particular for **one** phase and \(h=1\), every prescribed
positive start \(n\) admits a finite factorial window depending
only on \(s,n\), over any characteristic-zero field by embedding
the coefficient field generated over the rationals into \(\mathbb C\).
The [degree bound](BINARY_HOMOGENEOUS_UNIFORM_WINDOW.md) is uniform
in the start but grows with degree. The bound here is uniform in
degree but may grow with the start. The proof gives a terminating
search. Its output has not been evaluated. The sharp assertion
\(B(s,n,1)=s\) for one phase remains open in general.

The proof uses the [positive sum theorem](SFC_POSITIVE_MOMENT_TAILS.md).
We allow separate positive weights because separated groups of terms
in a single polynomial can have different widths. We first keep
each group's diameter bounded, allow arbitrary ratios of widths and
coefficient sizes, and find a finite list of orders with a uniform
nonzero margin. Only after finding these orders do we choose a
separation large enough to remove the interactions between groups.

## 1. Localization in angle

In a polynomial of degree \(D\ge1\) use the positive peak
normalization and angular coordinates
\[
 \begin{split}
 g_e(t)&=(Dt/e)^e(D(1-t)/(D-e))^{D-e},\\
 \eta(e)&=2\sqrt D\arcsin\sqrt{e/D},\qquad
 E(y)=D\sin^2(y/(2\sqrt D)),\\
 W(e)&=\sqrt{(e+1)(D-e+1)/D}.
 \end{split}
\]
Use continuous endpoint values for \(0^0\).
Here \(e\) is the \(X\)-exponent. Its positive rescaling is
absorbed into the coefficient at every order. On
\(0<y<\pi\sqrt D\), put \(t=E(y)/D\). Then
\(D\,dt=E'(y)\,dy\) with \(E'(y)=\sqrt{E(y)(D-E(y))/D}\).
In particular \(\sqrt{E(y)}\) and \(\sqrt{D-E(y)}\)
are \(1/2\)-Lipschitz and \(|(\log W(E(y)))'|\le1\).

For a cluster of distinct integer exponents
\(e_1<\cdots<e_r\), \(r\le s\), set \(x_j=\eta(e_j)\).
Use the basis of divided differences
\[
        L_j(t)=[x_1,\ldots,x_j]\big(x\mapsto g_{E(x)}(t)\big),
                             \qquad 1\le j\le r .
\]
This triangular change is invertible. For a unit direction
\(\max_j |a_j|=1\), let \(G=\sum_j a_j L_j\).
If \(x_r-x_1\le A\), we have the computable bound
\[
       |G(t)|\le C_{s,A}\exp(-(y-x_1)^2/16).                    \tag{2}
\]

Here are details including high divided differences. For \(0<t<1\)
write \(J=-\log g_e(t)\). Concavity of log applied with
weights \(e/D,1-e/D\) to the square roots of the two ratios
in \(g_e\) gives
\[
 J\ge -2D\log\cos((y-\eta(e))/(2\sqrt D))
       \ge(y-\eta(e))^2/4
\]
by integrating \(\tan u\ge u\) for \(u\ge0\), and by continuity
at the endpoints. Also \(J\) is the sum of two nonnegative
quantities of the form
\(q(v-1-\log v)\) with \((q,v)=(e,Dt/e)\)
and \((D-e,D(1-t)/(D-e))\) for interior \(e\).

For \(1\le E(x)\le D-1\), every positive derivative of \(J\)
in \(x\) up to order \(s\) is bounded by \(C_s(1+J)\).
Indeed, in one coordinate the first derivative with respect
to \(q\) is \(-\log v\), and
\[
                  \sqrt q|\log v|\le 4(1+J).
\]
For \(|u|=|\log v|\le1\) use \(e^u-1-u\ge u^2/6\).
For \(|u|\ge1\) use \(e^u-1-u\ge |u|/4\) by convexity.
Every positive derivative of \(q\) in \(x\) has size at most
\(\sqrt q\), since orders two and above are bounded by one.
For \(l\ge2\) the \(l\)-th derivative in \(q\) has size
\((l-2)!q^{1-l}\) and is multiplied by \(l\) such derivatives
of \(q\). These estimates and the finite chain rule prove the
claim. Consequently the derivatives of \(g_{E(x)}\) through
order \(s\) are bounded by \(C'_s e^{-J/2}\), absorbing powers
of \(1+J\) into half the exponential. All constants here can
be obtained by summing absolute values in the indicated
differentiations and maximizing \(u^k e^{-u/2}\) on \(u\ge0\).

Interior divided differences of order \(j\) average the \(j\)-th
derivative over convex combinations of their nodes with total
mass \(1/j!\), by iteration of the fundamental theorem of calculus.
If a list of length at least two contains an axis, its endpoint
distance is at least two by the square-root Lipschitz estimates.
Use the divided difference recursion until only interior lists
or singletons remain. Axis singletons satisfy the same undifferentiated
bound. Since \((y-x)^2\ge(y-x_1)^2/2-A^2\) throughout the
cluster, these bounds give (2).

## 2. Limits of one bounded cluster

Use the moments
\[
                      P_m=\frac D{W(e_1)}\int_0^1 G(t)^m\,dt .
                                                                    \tag{3}
\]
For a degree-zero polynomial take a single cluster of unit
constant \(G\) and \(P_m=G^m\). We need the following two facts.

* Every sequence of clusters of size at most \(s\) and angular
  span at most \(A\) has a subsequence on which the \(P_m\)
  converge at every fixed positive order. The limits are the
  moments of **one nonzero function** in the positive sum theorem
  multiplied by a fixed positive scalar.
* For any finite list of orders one can compute finite
  enclosures of this family to any precision. Boxes shrinking
  to a limit may include the limiting models below, all of
  which have the same nonvanishing property.

To see this, pass to fixed size and convergent unit directions.
Bounded \(D\) gives finitely many supports, with independent
basis functions by division by \((1-t)^D\) and use of
\(t/(1-t)\). Assume henceforth \(D\to\infty\).

**Interior.** Suppose \(H=\min(e_1,D-e_1)\to\infty\). Pass to
limits of the ordered offsets \(u_j=x_j-x_1\in[0,A]\). For
\(y=x_1+z\) and \(x=x_1+u\), on bounded sets of \(u,z\),
\[
 \frac{E'(y)}{W(e_1)}\longrightarrow1,\qquad
          g_{E(x)}(E(y)/D)\longrightarrow e^{-(z-u)^2/2}.     \tag{4}
\]
The second convergence includes \(u\)-derivatives through order
\(s\). Here is an effective verification. Set \(b=E'(x_1)\)
and \(v(u)=(E(x_1+u)-e_1)/b\). We have
\(\sqrt{H/2}\le b\le\sqrt H\), and on \(|u|\le R\) the
error from \(v(u)=u\), through any fixed number of derivatives,
is at most \((1+R)^2/b\). This follows from the second and
higher derivatives of \(E\). In
\(f(e)=e\log e+(D-e)\log(D-e)\), subtract the affine Taylor
polynomial at \(e_1\) and set \(e=e_1+bv\). The resulting
function \(F(v)\) has \(F''(0)=1\) and derivatives of orders
\(3\le l\le s+3\) bounded by
\(2^l(l-2)!H^{1-l/2}\) on \(|v|\le R+1\) once
\(H\ge4(R+1)^2\). This follows by differentiating \(f\),
as both entries stay at least \(H/2\). Integrate the third
derivative bound for the lower orders. Now
\[
 J= F(v(u))-F(v(z))-F'(v(z))(v(u)-v(z)).
\]
This proves (4) with errors computable by finite product and
chain rules. For the Jacobian use \(|E'(x_1+z)-b|\le|z|\)
and \(W(e_1)^2/b^2=(1+1/e_1)(1+1/(D-e_1))\).

The divided differences therefore converge, including at
coincident offsets by the derivative formula. The limiting
basis is the Newton basis in \(u\) of \(e^{-(z-u)^2/2}\).
It is independent, since repeated nodes give the corresponding
derivatives of orders below their multiplicities. More explicitly
the \(j\)-th Newton functional has a nonzero coefficient at
the highest derivative of the last node occurring in its prefix,
of order \(k-1\) for multiplicity \(k\). That coefficient is
\(1/((k-1)!\prod_{l<j,\ u_l\ne u_j}(u_j-u_l))\) by the
recursion. After removal of \(e^{-z^2/2}\), the derivatives
at one node have distinct increasing polynomial degrees times
\(e^{u z}\). Independence across distinct nodes follows by
taking the largest exponential at \(+\infty\) successively.
Hence the limiting unit direction gives a nonzero function of
type 3. The integrands in (3) after the change of variables
are bounded absolutely by
\[
                   C_{s,A}^m e^{-m z^2/16+|z|}                 \tag{5}
\]
using \(E'(y)\le W(E(y))\). This proves convergence of the
integrals with computable tail bounds.

**Axis.** If the smaller entry at the first node is bounded,
the Lipschitz bounds give a finite list of offsets from one
axis throughout the cluster. Pass to fixed offsets. Reflect
if needed, keeping the original order of the list and changing
the sign of the differences of odd order under reflection.
Write \(e\) for the resulting fixed offsets, with first \(e_*\).
Then \(W(e_*)\to\sqrt{e_*+1}\) and the angular nodes at that
end converge to \(2\sqrt e\), all distinct. At \(t=w/D\) in
the reflected or original coordinate,
\[
                 g_e(w/D)\longrightarrow
                        \exp(-w+e-e\log e)w^e
\]
where \(e\log e=0\) at zero. Thus the limit in (3) is a
positive multiple of the moments of a nonzero type 2 function,
by independence of the distinct monomials. For effective
convergence one can integrate each product before taking the
limit. At offsets with sum \(U\), the beta integral with the
factor \(D\) and powers \(D^U\) is
\[
           D^{U+1}U!\,(mD-U)!/(mD+1)!\ \longrightarrow U!/m^{U+1}.
\]
The remaining single-column factors are
\(\exp(-e\log e)(1-e/D)^{-(D-e)}\), controlled by the log
series, and the node spacings have nonzero limits by the
arcsine series. All errors are effective on a finite list.

**Finite covers.** Given a tolerance and finite orders, first
cut off (5) at a rational radius. Use (4) and the derivative
averages to choose an interior height sufficient for the
tolerance on this interval, using also \(A\) in the choice
of \(R\). Both angular endpoints recede by at least
\(2\sqrt H\) from \(x_1\). The complementary offsets belong
to a computable finite list by the two Lipschitz bounds.
For these use the axis estimates above for large \(D\) and
enumerate all smaller degrees. For finite degrees it suffices
to include all lists from the enumeration of span at most
\(A+1\), retaining every list of span at most \(A\) by evaluating
spans to accuracy \(1/4\) and comparing approximations with
\(A+1/2\). Thus no equality decision for angular distances
is needed.

Unit directions and ordered limiting offsets in \([0,A]\)
are compact parameters. Finite rational boxes of arbitrarily
small mesh covering these parameter sets suffice. One may
parametrize a unit direction by selecting a coordinate of
modulus one and using polar parameters for every coordinate.
Compute enclosures for (3) by the beta formula at finite
degrees, the displayed factorial limits at the axis, and
(4) with derivative averages on the interior. The latter
are ordinary integrals on bounded intervals and simplices
after tail truncation, with computable derivative bounds
from the Gaussian formula, so subdivision gives arbitrary
accuracy. The resulting covers can be made of arbitrarily
small diameter in the requested moments. Each box can be
taken to contain an actual or model point, by using boxes
meeting the compact parameter constraints and including the
full approximation tolerance. These model points themselves
have the same subsequence property as above. For the axis
models the offsets used in the covers may grow as tolerance
shrinks. To see the property in this case, approximate the
\(j\)-th axis model through order \(j\) within \(1/j\) by
a finite-degree cluster. Its span is at most \(A+2\) if the
model span is at most \(A+1\), by taking the degree large.
Retain only axis models of span at most \(A+1\) by the same
approximate comparison, first increasing the axis degree
threshold so finite and limiting spans differ by at most
\(1/8\) and computing limiting spans within \(1/8\).
This preserves all required clusters and gives the asserted
subsequence property for the covers.

## 3. A finite margin for separated groups before mixing

Fix a rational \(A\ge1\). Consider at most \(s\) clusters
from Section 2 of span at most \(A\), with nonzero unit
directions and moments \(P_{im}\). Give them arbitrary scores
\(W_i N_i^m\) with \(W_i,N_i>0\). Put
\[
                  q_{im}=\frac{W_i N_i^m}{\max_j W_j N_j^m}.
\]
There are computable \(b\ge1\) and \(\delta>0\), depending
only on \(s,n,h,A\), such that
\[
              \max_{n\le k<n+b}
                  \left|\sum_i q_{i,hk}P_{i,hk}\right|>\delta .   \tag{6}
\]

Suppose there were failures for arbitrarily long prefixes
with errors tending to zero. Pass to a constant positive number
of clusters, then to the subsequences in Section 2, and take
limits of every pairwise ratio of \(W_i\)'s and of \(N_i\)'s
in the extended nonnegative reals. Take simultaneous limits
of all the \(q_{im}\) on the progression by a diagonal
subsequence. Denote the limits by \(q^*_{im}\).
Some fixed label \(i\) has \(q^*_{im}=1\) at arbitrarily
large orders of the progression. Choose one such order \(m_0\). Compare the
scores of any label \(j\) with those of \(i\).

* If \(N_j/N_i\to\infty\), the ratio of \(j\)'s score to
  \(i\)'s tends to zero at each fixed order, by comparing
  with a later order where \(q^*_{im'}=1\).
* If \(N_j/N_i\to t_j\in(0,\infty)\), then \(W_j/W_i\)
  has a finite limit \(\lambda_j\), by the same comparison.
  The score ratio tends to \(\lambda_j t_j^m\).
* If \(N_j/N_i\to0\), the score ratio tends to zero at every
  order strictly after the chosen order \(m_0\) where
  \(q^*_{i m_0}=1\).

Thus the positivity of \(q^*_{im}\) is assured at least for
\(m>m_0\), which suffices. For all those orders divide the
limiting equation by \(q^*_{im}\). Only labels in the second
case with \(\lambda_j>0\) remain, including \(i\). Absorb
\(t_j\) into the limiting function and its fixed positive
normalization into the weight. This gives a positive sum of
moments vanishing on a tail of multiples of \(h\), impossible
by the positive sum theorem.

Here is a terminating search. At stage \(l\) take \(b=l\)
and \(\delta=2^{-l}\). Enclose the moment lists for those
orders by Section 2 to diameter at most \(\delta\). At each
order guess a maximizing label, give it weight one and cover
each other \(q_{im}\) by
\[
         [0,2^{-l}]\quad\text{or}\quad
              [2^{-(a+1)/l},2^{-a/l}],\qquad 0\le a<l^2.
\]
Retain only simultaneous score boxes admitting positive
\(W_i,N_i\). This is rational linear feasibility in their
base-two logarithms because the maximizing labels were chosen,
with no lower log constraint for a zero lower endpoint.
Eliminate each variable by comparing all its lower and upper
bounds. Use interval arithmetic in (6) enclosing weight
endpoints within \(2^{-l}\). Stop when every combination has
some order with lower modulus bound exceeding \(\delta\).
Otherwise take a sequence of unsuccessful boxes with feasible
scores and the representatives of the moment boxes described
in Section 2. At every fixed order the moment values are
bounded by (5) or the subsequence property, and weight box
diameters tend uniformly to zero. Hence the limiting equations
hold on the full progression, giving the same contradiction.
This proves effectiveness without any bound on the scores.

## 4. Restoring all mixed terms

Partition the terms of each polynomial into consecutive
clusters of angular span at most \(A\). In each cluster expand
the actual phase contribution in the Newton basis and factor
out the maximum coefficient modulus \(N_i>0\), leaving the
unit direction used in Section 1. In a phase with original
weight \(c\) take \(W_i=cW(e_1)/D\) for the cluster. For a
degree-zero phase use \(W_i=c\). Divide the full sum (1) at
each order by its maximum score. The sum of pure cluster
terms is exactly the sum in (6).

In a mixed ordered product of \(m\) cluster functions within
one phase let \(z_j\) be the first-node angles of its factors,
including repetitions. The product of \(N_i\)'s times \(c/D\)
divided by the maximum score is at most
\(\prod_{j=1}^m W(E(z_j))^{-1/m}\), by the geometric mean.
The angular Jacobian divided by the geometric mean of widths
costs at most \(\exp(\sum_j |y-z_j|/m)\).
Suppose distinct clusters of the same phase have gaps at
least \(T\). By (2) the normalized integral is bounded by
\[
 C_{s,A}^m\int_{\mathbb R}
      \exp\left(-\sum_j (y-z_j)^2/16+\sum_j|y-z_j|/m\right)dy
       \le C_{s,A}^m e^{8/m}\,8\sqrt\pi\, e^{-T^2/128}.
\]
Indeed \(|v|/m\le v^2/32+8/m^2\), and the sum of squares is
at least \(T^2/2\) from two separated factors. Use half the
remaining quadratic decay for this bound and one factor
of the other half for integration. There are at most \(s^m\)
ordered products. For the finite orders of (6), choose an
integer \(T>A\) so their total mixed error at each order
is below \(\delta/2\). This proves (1) on such partitions.

Finally start at \(A=1\) with singleton clusters. Find the
orders and \(T\) just described, then replace \(A\) by
\(2A+T\) and repeat for a total of \(s\) stages. These
choices are independent of all input polynomials. At any
stage either the partition qualifies or two adjacent clusters
of one phase have gap below \(T\). Merge those two. The new
span is at most the next \(A\), and the number of clusters
falls. There can be at most \(s-1\) mergers, so one of the
stages applies. Take \(B(s,n,h)\) to be the maximum of the
computed prefix lengths. This proves the theorem.
