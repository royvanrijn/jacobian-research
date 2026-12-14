# Positive radial compression for three balanced cells

One finite list of weighted widths controls the radial contribution and
**all** angular harmonics simultaneously. The list depends on the top
of the band and is fixed across the band. There is no small oscillation
or regularity assumption. The key is to approximate the angular kernel
by a sum with positive radial weights whose individual angular kernels
are increasing in the cosine. This makes conditional averaging of the
widths an upper bound. Truncating individual angular harmonics does
not in general preserve this property.

The target is a sufficient inequality in 15,656 triples through .92 or
31,118 through .95. Its global sign remains open. The
[previous sufficient mesh](THREE_CELL_PANEL_MOMENT_TRANSFER.md#an-explicit-sufficient-target-for-the-entire-band)
uses over 442 million panels. These are different finite objectives.
A triple here is an average with overlapping weights, so it need
not be independently realizable with other triples.

## PRC1. The finite comparison

Keep the notation of [PMT1–PMT3](THREE_CELL_PANEL_MOMENT_TRANSFER.md).
Use \(y=\sqrt t,\ d\nu=2y e^{-y^2}dy,\ h=\min(1,y)\). The measurable
width triple \(p\) lies in the probability simplex, \(\int p\,d\nu=b\)
with \(b=(1,1,1)/3\), \(z=p-b\) and \(E=\int h|z|^2d\nu\).
Let \(X_r\) be the gain of the independently centered arcs over the
tripod, and \(Q_r\) the squared Gaussian noise norm of the radial
function \(z\). Write
\[
        Y_r=X_r+.006Q_r,\qquad X_r\le Q_r-.5E.                   \tag{1}
\]
The inequality is [PMT2 (4)](THREE_CELL_PANEL_MOMENT_TRANSFER.md#removing-the-unknown-energy-from-the-hypothesis).
For angular kernels use the same centers for the arcs, as in
[JWP1](THREE_CELL_JOINT_WIDTH_PRICES.md#the-priced-kernel). The
opposite-center expansion in [Heilman, §8](sources/heilman-2608.00333v1.pdf#page=22)
uses a different sign convention. The positive part of Theorem 1.2
there goes through \(2/5\).

Let \(W_i(y)\ge0\) be the weights specified below, including a slack
index, with \(\sum_iW_i=1\). Define
\[
 m_i=\int W_i\,d\nu,\qquad q_i=\frac{\int W_i p\,d\nu}{m_i}.
\]
Thus \(\sum_i m_i q_i=b\). For any angular kernel \(K(c)\), use
uniform angular probability on both factors to define
\[
 A_K(u,v)=\int_{|\theta|\le\pi u}\int_{|\psi|\le\pi v}
 K(\cos(\theta-\psi))\frac{d\psi\,d\theta}{(2\pi)^2},\qquad
 \bar K=\int_{-\pi}^{\pi}K(\cos\theta)\frac{d\theta}{2\pi}.
\]
For triples \(q,s\) put
\[
 H_K(q,s)=\sum_{\ell=1}^3
 \left[A_K(q_\ell,s_\ell)-A_K(1/3,1/3)\right]
       +.006\bar K(q-b)\cdot(s-b).
\]
Use the angular kernels \(K_{ij,r}\) below to form
\[
             B_r(q)=\sum_{ij}m_i m_j H_{K_{ij,r}}(q_i,q_j).
\]
All terms use exactly the same \(q_i\), even on self-pairs.

| Band \([r_*,d]\) | Number of triples | Knots \(r_j=r_*+j/8000\) |
| --- | ---: | --- |
| \([.9025,.92]\) | 15,656 | \(0\le j\le140\) |
| \([.9025,.95]\) | 31,118 | \(0\le j\le380\) |

For every \(E>0\), on the whole indicated band,
\[
 Y_r(p)\le\max_j B_{r_j}(q)+.00087E.                               \tag{2}
\]
In particular a sufficient finite inequality is
\[
             B_{r_j}(q)\le .001\,\mathcal E(q)                    \tag{3}
\]
for every knot and realizable balanced tuple, where \(\mathcal E\)
is the least energy of a profile giving the tuple. PRC2 gives
a dual formula and simpler lower bounds. For any profile passing
(3), equations (1)–(2) give
\(1.006X_r+.003 E\le Y_r\le.00187E\), hence \(X_r<-.001E\).
A competitive profile must instead have
\(B_{r_j}(q)\ge.00213E\) at some knot. For just
[SH2 row 16](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees)
one only needs (3) at .92 under \(D>1.68\cdot10^{-7}\), by the
same endpoint calculation as PMT2. At a knot the interpolation
loss in (2) is unnecessary.

### Radial weights

Write \(g_r=1-r^2,\ k_r=r/g_r,\ \gamma_r=r^2/g_r\).
Use \(a=10^{-14}, H=1/2\) and the constants in the following table.

| \(d\) | \(T\) | \(R\) | \(\beta\) if \(x<R\) | \(\beta\) otherwise |
| --- | ---: | ---: | ---: | ---: |
| .92 | 26 | 7 | 212 | 85 |
| .95 | 35 | 8 | 359 | 156 |

Partition \([a,T]\) at the ordered union of the endpoints,
\(2^{-j}\) for \(2\le j\le46\), all positive half-integers
\(i/2\le T\) with integer \(i\), and \(\sqrt{\log(48/j)}\)
for \(1\le j\le47\). The latter cuts allow a direct comparison
with the 48-shell example. Endpoints of measure zero may be
assigned to either neighbor. In a block with left endpoint \(x\)
and length \(l\le H\), write \(u=y-x\) and define
\[
 D_x(u)=e^{\beta_x u+\gamma_d u^2}=\sum_{i\ge0}d_{xi}u^i,\qquad
 W_{xi}(y)=\mathbf1_{\rm block}(y)\frac{d_{xi}u^i}{D_x(u)}
 \quad(0\le i<N_x).
\]
The other weight is one minus the sum of all retained weights.
Below, indices include their blocks even when omitted in notation.

Set
\[
 L_x=(\beta_x+2k_d(R+(1-r_*)T))l
          +2k_d lH+2(\gamma_d-\gamma_{r_*})l^2.
\]
Put \(J_x=(\gamma_d-\gamma_{r_*})l^2\).
Use the least integer \(N_x>L_x\) with
\[
 \log 2+4k_d lH+N_x(1+\log(L_x/N_x))-L_x+J_x(N_x/L_x-1)^2<-51.                    \tag{4}
\]
The [directed check](check_three_cell_positive_radial_compression.py)
counts the blocks and verifies
\[
 \beta_x>2k_dR,\qquad
 x<R\ \Longrightarrow\ \beta_x>2k_d R+2\sqrt{2k_d N_x}.           \tag{5}
\]
There are 144 and 162 blocks, each retaining at most 324 and 511
orders respectively. The table counts include the single slack
index.

### Angular kernels and positivity

For a pair of blocks write the radii as \(y=x+u,\ v=w+s\).
The planar Mehler kernel relative to Gaussian measure is
\[
 M_r(y,v,c)=g_r^{-1}
    \exp[-\gamma_r(y^2+v^2)+2k_r cyv],\qquad -1\le c\le1 .
\]
Call a cosine active if \(x^2+w^2-2cxw\le R^2\).
If no cosine is active set all these pair kernels to zero.
Otherwise on the active interval set
\[
 K_{xi,wj,r}(c)=
 \frac{[u^i s^j]D_x(u)D_w(s)M_r(x+u,w+s,c)}{d_{xi}d_{wj}}.        \tag{6}
\]
Extend each by its left endpoint value below the active interval.
Every pair involving the slack index has zero kernel.

These kernels are nonnegative and nondecreasing. To see the first
point factor the numerator series before coefficient extraction as
\[
 M_r(x,w,c)e^{(\gamma_d-\gamma_r)(u^2+s^2)}
             e^{A u+B s+2k_r c us},\quad
 A=\beta_x+2k_r(cw-rx),\quad B=\beta_w+2k_r(cx-rw).
\]
Since \(|cw-x|,|cx-w|\le R\), (5) gives \(A,B>0\).
For \(c\ge0\) all coefficients are nonnegative. For \(c<0\)
both block origins are below \(R\), since \(x,w>0\).
They have the same \(\beta\), so with \(m=\max(N_x,N_w)\)
and \(C=-2k_r c\), we have \(AB>4Cm\). Write
\(P_{ij}=i!j![u^is^j]e^{Au+Bs-Cus}\). Then
\[
 P_{ij}=A P_{i-1,j}-CjP_{i-1,j-1}
       =B P_{i,j-1}-CiP_{i-1,j-1}.
\]
Induct on \(i+j\) from the axes \(A^i,B^j\).
The second-direction bound at \((i-1,j)\) gives
\(P_{ij}\ge(A-2Cj/B)P_{i-1,j}\ge A P_{i-1,j}/2>0\).
The transposed bound follows in the same induction. This proves
positivity through the retained rectangle. Finally the derivative
in \(c\) multiplies the generating series by
\(2k_r(x+u)(w+s)\). It only uses nonnegative coefficients at
the same or lower indices. Freezing preserves monotonicity.

### Conditional averaging

Let \(\widehat M=\sum W_i(y)W_j(v)K_{ij,r}\).
For nondecreasing \(K\) the function \(A_K\) is concave in
each width separately. Its second derivative in the first
width is
\[
 [K(\cos(\pi(u+v)))-K(\cos(\pi(u-v)))]/2\le0
\]
since \(\sin(\pi u)\sin(\pi v)\ge0\). The radial price is
separately affine. For the weighted pair \((i,j)\) the two
radii are independent under \(W_i d\nu/m_i\) and \(W_j d\nu/m_j\),
including when \(i=j\). Apply Jensen first in one width and then
the other. This gives
\[
 \iint H_{\widehat M(y,v,\cdot)}(p(y),p(v))\,d\nu(y)d\nu(v)
                  \le B_r(q).                                    \tag{7}
\]
This direction is important. Taking different conditional means
for different harmonics would lose the concavity argument.

### The error in the angular kernel

For an active cosine, bound the absolute series tail in (6) by
replacing the mixed coefficient \(2k_rc\) by its absolute value.
Relative to the original exponential this costs at most
\(e^{4k_d lH}\) when bounding the omitted first index.
After division by the majorant's value at \(u,s\), its nonnegative
terms form a probability law. The first index is a sum of independent
Poisson variables of means \(Au,\ 2k_r|c|us\) and twice a Poisson
variable of mean \((\gamma_d-\gamma_r)u^2\).

At \(t_0=N_x/L_x>1\) the log generating function of this index
is bounded by \(L_x(t_0-1)+J_x(t_0-1)^2\), using
\(t_0^2-1=2(t_0-1)+(t_0-1)^2\). Thus (4) and Markov's inequality
bound the relative first-index error by \(e^{-51}/2\). The same
holds for the other index, so the relative error is at most
\(e^{-51}\). In particular it costs at most \(e^{-51}M_r(y,v,1)\)
in absolute value.

For inactive cosines the actual Euclidean distance of the points at
radii \(y,v\) in these scaled coordinates is at least \(R-2H\).
This holds also at the boundary used to freeze a pair kernel.
After multiplying either radius by \(r\), the distance is at least
\(F=R-2H-(1-r_*)T>0\). Completing the square in either direction
gives
\[
 M_r(y,v,c)\le e^{\min(y^2,v^2)}g_d^{-1}e^{-F^2/g_{r_*}} .
\]
The frozen kernel differs from the true boundary value by at most
the active error. For a completely inactive pair it is zero.
By the angular row of [DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md),
uniformly in \(y\in[a,T]\),
\[
 \int_a^T \sup_c|M_r-\widehat M|\,d\nu(v)
 \le e^{-51}(1+2\sqrt\pi\,dT/\sqrt{g_d})
       +2T^2g_d^{-1}e^{-F^2/g_{r_*}}=:\epsilon .
\]
Here \(\int_a^T e^{\min(y^2,v^2)}d\nu(v)\le T^2\).
The replay checks \(\epsilon<10^{-16}\) and
\(2.006\epsilon/a<.00001\).

For an error kernel of sup norm \(e\), its bilinear contribution
on changed arcs is bounded by \(e|z(y)||z(v)|\) because the
angular mass changed in a label is its absolute width change.
The two pure terms against the tripod each cost at most
\(e|z|^2/2\) by the second derivative formula and cancellation
of the linear terms. Add \(.006e|z(y)||z(v)|\) for the radial
term. By symmetry and \(h\ge a\) on the compact interval the
total absolute cost is at most \(.00001E\).

### Tails and rates

Set \(p^\circ=p\) on \([a,T]\) and \(b\) outside. For a given
rate use the diagonal trace estimate of [PMT2](THREE_CELL_PANEL_MOMENT_TRANSFER.md#ray-norms-and-the-missing-angular-cost).
With \(\alpha=(1-d)/(1+d)\) set
\[
 C=\frac{\sqrt{\pi/\alpha}+1/\alpha}{g_d},\qquad
 C_e=\frac{2a+e^{-\alpha T^2}/\alpha}{g_d}.
\]
The trace outside the interval is at most \(C_e\). The changed
indicators relative to the tripod have noise norm at most
\(\sqrt{CE}\), and the omitted part at most \(\sqrt{C_e E}\).
These bounds hold also after radial averaging. In the gain the
linear pairing with the tripod is nonpositive on every radius by
concavity and the label sum. Thus
\[
 Y_r(p)\le Y_r(p^\circ)+2.012\sqrt{C C_e}\, E
             < Y_r(p^\circ)+.0003 E
\]
when \(E>0\). For \(p^\circ\), omitting all pairs with at least
one radius outside the interval only drops nonpositive terms, by
the same concavity. Apply the compact kernel comparison and (7)
at the knots.

Finally interpolate **the true gain of the clipped profile**.
Both quadratic terms in the changed indicators and in the radial
part are convex in rate by their Gaussian Hermite expansions.
The proof of [PMT1](THREE_CELL_PANEL_MOMENT_TRANSFER.md#one-curvature-bound-for-all-triples)
uses only the label sum for the cross term. Its bound on the
negative second derivative here is
\[
 (13.5d+10/r_*)g_d^{-5/2}\int_a^T y|z|^2d\nu
 \le (13.5d+10/r_*)g_d^{-5/2}T E .
\]
Multiply by \(1/(8\cdot8000^2)\) for a chord loss below
\(.00056E\). This proves (2). The individual compressed kernels
need no rate differentiability.

## PRC2. One realizable list and one energy

The weights are independent of the rate. Both the domain and
its minimal energy can be kept exactly in a convex dual.
For a family of three-vectors \(v_i\), write \(V(y)=\sum W_i(y)v_i\).
The following support inequalities characterize the realizable
tuples among those with \(\sum m_i q_i=b\):
\[
            \sum_i m_i v_i\cdot q_i\le
                \int \max_\ell V_\ell(y)\,d\nu
             \qquad\text{for all }v.                              \tag{8}
\]
Indeed the simplex-valued functions form a closed bounded convex
set in \(L^2(\nu)^3\), hence a weakly compact set. Its image under
the finite list of integrals is compact and convex. Its support
function is the right side by taking the smallest maximizing label
at each radius. Separation proves the assertion. Balance then
holds automatically. In particular (8) may also be multiplied by
a nonnegative function of any one observed node before averaging
a relaxation over tuples. This gives conditioned constraints in
the spirit of [CB1](THREE_CELL_CONDITIONED_PAIR_WIDTHS.md).

For the energy use
\[
 \mathcal E(q)=\sup_v\left\{
    \sum_i m_i v_i\cdot q_i
     -\int\max_{s\in\Delta_3}\big[V(y)\cdot s-h(y)|s-b|^2\big]d\nu
                    \right\},                                    \tag{9}
\]
where \(\Delta_3\) denotes the probability simplex in three
coordinates. The minimum energy on each nonempty fiber is
attained by weak compactness and weak lower semicontinuity of the
weighted quadratic. Extended by infinity off the image, the value
function is convex and lower semicontinuous by the same argument.
Its convex conjugate is the integral in (9), since for \(y>0\)
the pointwise maximizer is the Euclidean projection of
\(b+V(y)/(2h(y))\) onto the simplex, a measurable choice. Taking
the conjugate again proves (9) in the finite-dimensional image
coordinates \(m_i q_i\). No attainment of the dual is required.

For example, without optimizing over \(v\), a sufficient right
side in (3) uses
\[
 \mathcal E(q)\ \ge\
 \sum_{\ell=1}^3 c_\ell^\mathsf T G^{-1}c_\ell,\qquad
 c_{i\ell}=m_i(q_{i\ell}-1/3),\quad
 G_{ij}=\int W_iW_j\,d\nu/h .
\]
Project each \(z_\ell\) onto the span of \(W_i/h\) in
\(L^2(h\,d\nu)\). The slack weight is the only one nonzero on
the omitted tails, and the remaining weights are independent
polynomial multiples of one positive function on each block.
This also gives the invertibility of \(G\). A still simpler
lower bound is \(\sum_i m_i^2|q_i-b|^2/\int W_i d\nu/h\) by
weighted Cauchy–Schwarz and the partition of unity.

### Exact realization by finitely many cuts

One can dispense with the quantifier over support directions
for describing the domain. Every realizable tuple has a
representative taking only vertices of the simplex on each
compact block with at most \(3(N_x+1)\) interior cuts in that
block. The representative may be constant with the same triple
on the two omitted tails. This represents the measurements
alone. Its energy need not be the minimum in (9).

To prove this, work first in the relative interior of the image
of all simplex-valued functions, before imposing balance. Maximize
the extra linear functional given on each compact block by
\(\sum_{\ell=1}^3 \ell\,u^{N_x}p_\ell/D_x(u)\), integrated against
\(\nu\), with zero contribution from the tails. A maximizer exists
by compactness. Its optimal value as a function of the prescribed
measurements is concave, finite and has a supporting affine
majorant at the chosen point. Subtract the slope of that majorant
times the measurements. The maximizer now maximizes this modified
functional without constraints except the simplex at each point.
For any two different labels the difference of the modified scores,
multiplied by \(D_x\), is
\[
      cD_x(u)+P(u),
\]
where \(P\) has degree \(N_x\) with nonzero leading coefficient
from the added functional. This uses the identity for the slack
weight. When \(c\ne0\) the derivative of order \(N_x+1\) has
constant strict sign inside the block by positivity of the
coefficients of \(D_x\). When \(c=0\) use the ordinary polynomial
bound. Rolle's theorem gives at most \(N_x+1\) crossings per label
pair. Away from the crossings the pointwise maximizer is unique.
Only the average of the two tails together matters there. For
boundary measurements take a limit from the relative interior.
The ordered cut lists, with repetitions allowed, belong to compact
sets and the label lists have finitely many choices. The integrals
are continuous in the cut positions. The limit therefore realizes
the prescribed tuple, including its balance if imposed.

## PRC3. A check against the 48-shell obstruction

For the [48-shell data](three_cell_aligned_pair_midpoint_obstruction.json)
the [DO5 upper comparison](THREE_CELL_DISK_ORIENTATION.md#limitation-of-the-comparison)
exceeds .0079 at .92. Write \(p^*\) for these widths, \(q^*\) for
the corresponding measurements. On both bands the new comparison
gives
\[
             B_r(q^*)<-.0069,\qquad B_{.92}(q^*)<-.0102.          \tag{10}
\]
Thus it also works for arbitrary measurable profiles in the
following neighborhood of measured widths. For every knot require
\[
 \sum_i m_i\left(\sum_j m_j\bar K_{ij,r}\right)
                 \|q_i-q_i^*\|_1\le.003.                          \tag{11}
\]
Indeed a change in one scalar argument of \(A_K\) costs at most
\(\bar K\) times the absolute change by nonnegativity. The radial
term costs at most another \(.006\bar K\) per unit change.
Telescope both arguments to get a total increase at most
\(2.012\cdot.003\). In particular a uniform node error below
.003 in triple \(L^1\) suffices as well, since the total row mass
is at most \(1+\epsilon\). Condition (3) follows. This tests
signed averages within shells and permits oscillation inside them.

Here is a short way of checking (10) without storing the kernel
table. Each retained weight is supported within one shell, so (7)
is an equality for \(p^*\). Pairs outside the compact square
change the original value by at most
\(2.012(a^2+e^{-T^2})\) in absolute value, by the Gaussian
marginals and the bounded overlap and radial products.
The compact kernel error is at most \(.00001(2/3)\).
For the true \(Y_r\) the checker sums the
[polar series](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)
through order 400 at \(r=.9025+j/400\), \(0\le j\le19\).
The zero harmonic uses the centered radial product multiplied by
1.006. Positive frequencies use the exact weighted sine squares
minus the tripod squares. A discarded cosine power costs at most
3 before its polar weight, since the angular power has magnitude
at most one and both total overlap integrals are at most one.
Use \(b_n\le(n+1)r^n\) as in JWP1. The resulting directed upper
bounds are below \(-.0077\) at all twenty rates and below
\(-.0103\) at .92.

For the intervening rates the only nonconvex term needed is the
negative tripod stability. Its negative curvature allowance is
at most \(2/(1-.95)^2\) since
\(\binom n2(1-r)^2r^{n-2}\le1\) and its Hermite weights sum
to one. The chord cost is at most .000625, giving \(Y_r<-.007\).
This proves (10).

## A conditional price for full triples

Consider a fixed knot. The following sufficient test can also
be used directly with the uncompressed radial kernel, replacing
sums by integrals when all prices are integrable. In this section
\(x,y\) denote **centered width triples** rather than radii. Write
\[
 \begin{split}
 C_{ij}(x,y)&=H_{K_{ij,r}}(b+x,b+y)
       -H_{K_{ij,r}}(b+x,b)-H_{K_{ij,r}}(b,b+y),\\
 D_i(x)&=-2\sum_j m_j H_{K_{ij,r}}(b+x,b).
 \end{split}
\]
Then \(B_r=\sum_{ij}m_i m_j C_{ij}(x_i,x_j)-\sum_i m_iD_i(x_i)\).
Choose vector prices \(\lambda_i(x)\) and directed scalar
charges \(a_{ij}(x)\). It suffices to have
\[
 \begin{split}
 2C_{ij}(x,y)&\le a_{ij}(x)+a_{ji}(y)
       +\lambda_i(x)\cdot y+\lambda_j(y)\cdot x,\\
 \sum_j m_j a_{ij}(x)&\le D_i(x)-\eta h_i|x|^2
 \end{split}                                                     \tag{12}
\]
for all pairs, including the self pairs, with any chosen \(h_i\ge0\).
Multiply the first line by \(m_i m_j/2\) and sum. All the balance
terms vanish by \(\sum m_i x_i=0\). Thus
\(B_r\le-\eta\sum_i m_i h_i|x_i|^2\). Even \(\eta=0\) suffices
for (3). For a diagonal pair it is enough to check \(y=x\).
If using separate left and right charges on the diagonal, average
them in the second line.

A scalar implementation applies the first line separately to
the three coordinates, with each price depending on just the
corresponding width. It still sums the second line over a genuine
triple. A stronger implementation sorts each triple and uses
one vector price for the whole triple, with the charge depending
on that same triple. Check all six relative permutations in the
first line, permuting the vector prices with their triples. In a
realization assign each triple a fixed ordering, breaking ties
consistently at that node. This ensures that one and the same
unsorted vector price is used in every balance term. The ordinary
two-label product at one frequency cannot be assigned a different
permutation from the higher-frequency products.

### Numerical diagnostic at .92

The [floating comparison](scan_three_cell_conditional_triple_prices.py)
uses the same objective \(X+.006Q\) and tests the two price
families on **small quadrature grids**. It does not evaluate the
15,656-node problem. Use Gauss–Legendre nodes on \(0\le y\le3\)
with weights multiplied by \(2y e^{-y^2}\), without renormalizing,
\(h_i=\min(1,y_i)\), angular frequencies through 80 and all
triples in multiples of \(1/k\). Use the Mehler angular Fourier
coefficients from the scaled modified Bessel function. The
subtracted linear terms cancel on each triple. Price even self
pairs against all pairs of states, impose nonnegative charges,
and take the zero state to have zero charge and price. The
one-zero inequalities then follow from nonnegativity. In the
scalar model this convention applies also to individual centered
coordinates. The solver maximizes \(\eta\).

| Radial nodes | \(k\) | Scalar margin | Full triple margin |
| ---: | ---: | ---: | ---: |
| 12 | 9 | .09636 | .11632 |
| 12 | 12 | .08020 | .10678 |
| 20 | 12 | .07978 | not run |
| 20 | 18 | .07295 | not run |

Both families give favorable numerical margins on the shared grids.
The additional margin for full triples must be weighed against
the larger number of states. Neither the quadrature errors nor
the interpolation to real widths are controlled by this experiment.
There is no certified LP optimum or continuum sign inference.
The replay uses NumPy 1.26.4, SciPy 1.14.1 and Clarabel 0.11.1
with solver tolerances \(10^{-7}\).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scan_three_cell_conditional_triple_prices.py
~~~

## Replay and remaining problem

Run with assertions enabled from this directory using Python 3.12
and python-flint 0.9.0.

~~~sh
python3 check_three_cell_positive_radial_compression.py
~~~

The checker verifies the truncation choices, positivity conditions,
error constants and the shell comparison. It does not optimize the
finite objective (3). The remaining task is to bound that objective
on the realizable tuples, for example by combining the conditional
balance prices of JWP1 with (8)–(9). A sufficient first target is
the .92 knot for row 16. The unrestricted interval is unchanged.
