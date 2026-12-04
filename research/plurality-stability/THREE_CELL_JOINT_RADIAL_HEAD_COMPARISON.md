# A balanced joint radial head bound near correlation 0.90

For every \(r\in[0.8985,0.9028]\), a balanced planar partition
with circular masses \(p_i(t)\) and mixing statistic
\[
           M=1-\int\sum_i p_i(t)^2\,d\nu(t)\le 2/25
\]
has strictly smaller stability than the simplex. The joint
angular and radial bound below raises this cutoff to
\(M\le259/2000\) on the full band and to \(M\le67/500\)
at \(r=9/10\). Here \(t=|x|^2/2\) and \(d\nu=e^{-t}dt\).
These comparisons also bound the independently aligned arc
envelope at the same profile. A sufficient condition on the
entire band is \(\int(1-\max_i p_i)\,d\nu\le17/250\).
The profiles with larger mixing require other bounds.

## Joint support of the radial head

Let \(L_1(t)=1-t\), \(L_2(t)=1-2t+t^2/2\), the normalized
Laguerre polynomials of orders one and two. The radial subspace
of the planar Gaussian Hermite expansion has levels \(2j\)
with basis \(L_j(t)\). In particular, if \(W_2^{\rm rad}\)
and \(W_4^{\rm rad}\) are the radial energies at the first two
nonconstant levels, then
\[
 W_{2j}^{\rm rad}
       =\sum_i\left|\int p_i(t)L_j(t)\,d\nu\right|^2,\quad j=1,2.
\]
Use \(a=531/1000\) and \(b=71/200\).
Over all measurable simplex-valued profiles with each mass
\(1/3\), the directed bound is
\[
                       a^2W_2^{\rm rad}+b^2W_4^{\rm rad}
                                     \ \le\ 71/1000 .             \tag{JRH1}
\]
Ordinary balance and the common label assignment enter the
same support problem.

Indeed the left side is the squared Frobenius norm of the
matrix with columns \(\int p_i(t)(a L_1(t),b L_2(t))\,d\nu\).
Its columns sum to zero. Write a dual direction in row
coordinates as
\[
 V=
 \begin{pmatrix}
  u\,(1,-1,0)+v\,(1,1,-2)\\
  s\,(1,-1,0)+t\,(1,1,-2)
 \end{pmatrix},
 \qquad
 \|V\|_F^2=2u^2+6v^2+2s^2+6t^2.
\]
In this display the last \(t\) is a direction coordinate
independent of the radial integration variable.
For any three prices \(\lambda_i\) a valid upper support is
\[
     h(V)\ \le\ \sum_i\lambda_i/3+
        \int_0^\infty \max_i\{a V_{1i} L_1(x)+b V_{2i}L_2(x)
                                      -\lambda_i\}\,e^{-x}dx .
 \tag{JRH2}
\]
This follows by pointwise maximization on the simplex,
with the exact ordinary balance used in the price term.
The dual support \(h(V)\) is convex and positively homogeneous.

The eight faces of the four-dimensional coordinate cube cover
all directions by positive scaling. On each face the receipt
contains a binary dissection into boxes. For a box with center
\(C\), verify \(\ h(V_j)\le\sqrt{71/1000}\langle V_j,C\rangle/\|C\|_F\)
on every vertex \(V_j\). The right side is linear in \(V_j\).
Convexity proves the same inequality throughout the box.
Cauchy–Schwarz then bounds \(h(V)/\|V\|_F\) everywhere on the
face. Different vertex prices are allowed, since the argument
interpolates the actual support upper bounds.

The checker evaluates (JRH2) as the upper envelope of three
quadratics. Exact rational coefficients give the discriminants
of the pair differences. Arb enclosures of the positive roots
cover every change in their order. Between these enclosures
one polynomial is largest throughout, so the integral of the
largest polynomial equals the largest of the three exact
polynomial integrals. On each covering interval use an
absolute coefficient bound at the outer endpoint. The infinite
tail uses the polynomial primitive with weight \(e^{-x}\).
The replay also verifies the whole face cover, apart from the
shared boundaries counted by adjacent boxes. The retained
prices are dyadic and the replay does not run an optimizer.

## Complementary angular energy and the margin

For the three indicator functions, their sum of squared norms
is one, and their radial projection has squared norm \(1-M\).
The nonradial part has norm squared \(M\).
The first Hermite energy \(W_1\) satisfies
\[
           W_1\le 2\int\sum_i\frac{\sin^2(\pi p_i(t))}{\pi^2}d\nu(t)
                        \le \frac{8}{\pi^2}M .
\]
For the first inequality use the projection cap of a circular
arc on the first angular moment and Cauchy–Schwarz with
\(\int |x|^2d\gamma_2=2\). For the second,
\(\sin^2(\pi p)\le4p(1-p)\) follows from the sine chord
bound for \(|p-1/2|\le1/2\). The remaining nonradial
spectrum has eigenvalues at most \(r^2\).
The radial spectrum after \(L_1,L_2\) has centered eigenvalues
at most \(r^6\). Thus
\[
  S_r(A)\le
   \frac13+(2/3-M)r^6+(r^2-r^6) W_2^{\rm rad}+
    (r^4-r^6) W_4^{\rm rad}
        +\left(r^2+\frac{8}{\pi^2}(r-r^2)\right)M.
 \tag{JRH3}
\]
For independently aligned arcs the same Parseval identities
hold because each indicator squares to itself and the
circular masses sum to one. The argument does not require the
aligned indicators to be disjoint across labels.

Both radial weights in (JRH3) are decreasing on the stated
rate band and bounded above by \(a^2,b^2\). Use (JRH1)
and the stated mixing cutoff. At fixed \(M\), the resulting
bound increases with \(r\), while the exact simplex stability
also increases. Compare the upper endpoint of each of 43
closed rate slabs with the lower endpoint simplex value, using
the same arccosine formula as in the
[directed purity comparison](check_three_cell_radial_purity_cut.py).
The smallest strict margin exceeds \(0.00075\). At \(9/10\)
with \(M\le9/100\) the margin exceeds \(0.00055\).
Finally, for profile impurity \(q=1-\max_i p_i\), the sum
of the two minority squared masses is at least \(q^2/2\).
Consequently \(M\le 2\int q-(3/2)(\int q)^2\), giving the
stated impurity condition.

    .venv/bin/python -B research/plurality-stability/check_three_cell_joint_radial_head.py

## Semicircle covariance bounds the angular energy

For two fixed radii, let \(k_\kappa=e^{\kappa\cos\theta}/I_0(\kappa)\)
be their conditional angular kernel with respect to circular
probability measure. Define \(G_\kappa(p)\) as the centered
self-pairing of an arc of mass \(p\). If \(D\in[0,1/2]\) is
the geodesic distance of the angular displacement divided by
\(2\pi\), its density is decreasing and
\[
 G_\kappa(p)=p(1-p)-\mathbb E\min(\min(p,1-p),D).
\]
Indeed the overlap of a shorter arc with its translate is
\(p-\min(p,D)\) for \(p\le1/2\). Complementing the indicator
gives the centered variance for \(p>1/2\). Set
\(a_\kappa=G_\kappa(1/2)=1/4-\mathbb ED\).

For \(0\le p\le1/2\), the function \(\min(p,D)/D\) is
nonincreasing. Relative to the law with density \(8D\) on
\([0,1/2]\), the size-weighted law of \(D\), with density
proportional to \(Dk_\kappa(2\pi D)\), has a nonincreasing
density ratio. Two nonincreasing functions have nonnegative
covariance under any probability law, by integrating their
product of pairwise differences. Therefore
\[
 \mathbb E\min(p,D)\ge 4p(1-p)\mathbb ED,\qquad
 G_\kappa(p)\le4a_\kappa p(1-p).                              \tag{JRH4}
\]
The ratio at \(D=0\) is immaterial. The factor \(4p(1-p)\)
is the exact size-weighted expectation of the ratio under the
uniform displacement law. The conclusion for \(p>1/2\) follows
from the complement identity.

At two radii with a label's widths \(p,q\), take the centered
label indicators. The angular pairing is bounded above by
the geometric mean of their two centered self-pairings, by
positivity of the angular Fourier eigenvalues \(I_m/I_0\).
Circular rearrangement bounds each self-pairing by that of
an arc of the same width, before subtracting the constant
mean term. Thus the pairing is at most
\[
         4a_\kappa\sqrt{p(1-p)}\sqrt{q(1-q)}.                \tag{JRH5}
\]
This holds for the actual angular sets of a partition and
for the arc envelope. [Baernstein's circle rearrangement theorem](https://doi.org/10.1080/17476938908814351)

The Fourier coefficients of a semicircle have squared
modulus \(1/(\pi^2m^2)\) for odd \(m\), and zero for even
\(m\ne0\). Hence if \(W_r\) denotes the joint radial density
relative to two independent radii, then
\[
 4 W_r a_\kappa=\frac8{\pi^2}
             \sum_{\substack{m\ge1\\m\ {\rm odd}}}
          \frac{W_r I_m(\kappa)}{m^2 I_0(\kappa)}
\]
as nonnegative kernels. The radial operator of
\(W_r I_m/I_0\) is the planar OU operator on
angular frequency \(m\), after removing the unit phase
\(e^{im\theta}\). Its operator norm is \(r^m\) because
the first Hermite level of that frequency is \(m\).
The integrated angular part in (JRH5), for all labels
together, is consequently at most
\[
 \Lambda(r) M,\qquad
 \Lambda(r)=\frac8{\pi^2}\sum_{\substack{m\ge1\\m\ {\rm odd}}}
                                \frac{r^m}{m^2}.              \tag{JRH6}
\]
Here the sum of the squared radial norms of the functions
\(\sqrt{p_i(1-p_i)}\) is exactly \(M\).
Keeping the same radial head as in (JRH3) gives
\[
 S_r(A)\le\tfrac13+\tfrac23 r^6+\tfrac{71}{1000}
                                  +(\Lambda(r)-r^6)M.        \tag{JRH7}
\]
Only the stated band is used in (JRH7), since the assigned
head weights bound the radial coefficients there. The
angular bound (JRH6) holds on all \(0<r<1\). The replay
compares 43 closed slabs using the lower endpoint simplex
value and the upper endpoint of the positive expression
\((2/3-M)r^6+\Lambda(r)M\) at the declared mixing cutoff.
On the band, \(\Lambda(r)>r^6\). The odd tail starting at
\(m_0\) is at most \(r^{m_0}/[m_0^2(1-r^2)]\), before
multiplication by \(8/\pi^2\). This gives directed upper
bounds with no additional angular quadrature.

## Retain the degree-six radial cap in the same comparison

The [scalar radial head bounds](THREE_CELL_HALF_BINARY_RADIAL_COMPARISON.md)
supply \(W_4^{\rm rad}<153/1000\) and
\(W_6^{\rm rad}<124/1000\) from the degree-count enclosures
of the Laguerre roots and the same ordinary balance used in
(JRH1). To retain these jointly with (JRH1), start the
radial tail at degree eight. Write \(w_4=153/1000\),
\(w_6=124/1000\) and \(\widetilde w_2=(.071-b^2 w_4)/a^2\).
Use
\[
\begin{split}
 &(r^2-r^8)W_2^{\rm rad}+(r^4-r^8)W_4^{\rm rad}\\
 &\quad\le (.071/a^2)(r^2-r^8)
        +\big[(r^4-r^8)-(b^2/a^2)(r^2-r^8)\big]w_4\\
 &\quad=(r^2-r^8)\widetilde w_2+(r^4-r^8)w_4.
\end{split}
\]
The replay checks that the coefficient of \(w_4\) is
positive over every rate slab. This is a joint allocation
of the tilted head budget. It does not impose an individual
cap of \(\widetilde w_2\) on the degree-two energy.
Inserting these quantities and the cap \(w_6\) gives the bound
\[
 \tfrac13+r^2\widetilde w_2+r^4w_4+r^6w_6
       +r^8(2/3-M-\widetilde w_2-w_4-w_6)+\Lambda(r)M .
 \tag{JRH8}
\]
The coefficient of \(M\) after grouping the last two terms
is positive. At the declared mixing cutoff all individual
power coefficients are nonnegative, so the upper-rate
endpoint is valid. The 172-slab replay checks the full band
at \(M=259/2000\) and the singleton \(9/10\) at \(M=67/500\).

    .venv/bin/python -B research/plurality-stability/check_three_cell_joint_radial_head.py

## Score-winner stationarity alone allows fully radial partitions

At each \(0<r<1\), there is an ordinary balanced planar
partition that satisfies the unrestricted priced score-winner
equations and whose mixing statistic is zero.

In the weakly compact set of balanced radial fractional assignments,
maximize \(\sum_i\langle f_i,T_rf_i\rangle\). The OU operator
is compact in fixed dimension, so this maximum exists. If two
labels are positive on a common radial set of positive measure,
they are both bounded below by the same positive constant on a
smaller positive-measure set. Split that set into two equal
radial measures. Transferring a small amount between the labels,
with opposite signs on the two pieces, gives two feasible
assignments \(f+a\) and \(f-a\) with \(a\ne0\). Their average
stability is \(S_r(f)+\langle a,T_ra\rangle>S_r(f)\),
by the strictly positive Hermite eigenvalues. Hence the
maximizer \(f\) is ordinary.

The one-sided variation along \(g-f\) gives
\(\sum_i\langle g_i-f_i,T_rf_i\rangle\le0\) for balanced
radial fractional \(g\). This inequality holds for every balanced
fractional \(g\), because \(T_rf_i\) is radial, and projecting \(g\)
onto the radial variables preserves the pairing and feasibility.
For these fixed scores the maximum linear score integral at a
given mass vector is concave in the masses. A supporting
supergradient \(\beta\) exists at the interior uniform mass vector.
Thus \(f\) also maximizes the unconstrained integral of the
score minus \(\beta_i\) per unit assigned to label \(i\).
Equivalently almost everywhere its label maximizes
\(T_rf_i(x)-\beta_i\) pointwise.

The radial label is constant on almost every circle, giving
\(M=0\). In the band of (JRH3) this entire class fails the
global stability comparison. Any approach deriving a positive
width floor on every exterior circle therefore needs a
hypothesis beyond balance and the winner equations.

An explicit obstruction with smooth interfaces and a nonzero first
Hermite head is given by the three parallel slabs perpendicular to
the first coordinate, with boundaries at \(\pm a\) for
\(a=\Phi^{-1}(2/3)\). Write \(h=\sqrt{1-r^2}\), \(z=rx_1/h\),
and \(b=a/h\). The right and left scores are \(\Phi(z-b)\)
and \(\Phi(-z-b)\). The middle score is one minus their sum.
For \(x_1\ge0\), the right score is at least the left score,
and the right-minus-middle derivative is
\[
 \frac rh \left(2\phi(z-b)-\phi(z+b)\right)>0.
\]
Set the two outer prices equal and set their difference with the
middle price equal to the right-minus-middle score at \(x_1=a\).
The winner inequalities then follow on \(x_1\ge0\) and on the
other half by reflection. The middle circular mass at physical
radius \(R>a\) is \(2\arcsin(a/R)/\pi\), tending to zero.
For \(R<a\) the middle mass is one. The total degree-one energy
of the slab partition is \(2\phi(a)^2>0\). Even smooth active
interfaces with positive normal score derivatives and a nonzero
first Hermite head therefore do not suffice to force a positive
circular width floor.
