# Connected ordinary width hulls on the low D900 ray

Use the physical D900 label frame and the eleven balanced width laws
defined by the adjacent rational input. Their widths are affine in
survival \(y=e^{-t}\) on each listed interval, \(t=|x|^2/2\).
The input groups the laws into three convex hulls. The main hull
contains the original AL17 reference, both fitted profiles, and six
other balanced width laws. Each of the two remaining hulls shares
vertices with the main hull and adds a different extreme direction.

For every \(r\in[.892,.925]\), every ordinary three-label
partition whose widths are in one of these hulls satisfies
\[
 S_r(T)-S_r(A)>
 \begin{cases}
 .00812&\text{main hull},\\
 .00618&\text{hull toward the second head }(.1600,.0300),\\
 .00189&\text{hull toward the second head }(.0300,.1300).
 \end{cases}
\]
The three estimates concern the entire width mixtures and every
angular realization. The eleven physical probe heads are within the
low-positive-ray inequalities of the existing scope statement.
The directed determinant of a four-dimensional simplex in the
physical projection of the main hull is above \(9.86\cdot10^{-7}\).
The exact squared radial \(L^2\) distance of the first fitted law
from the AL17 reference is greater than \(.00095\), outside the
original squared radius \(1/40000\).

## The radial Dirichlet bound on negative curvature

Let \(U_r\) denote the independent aligned-arc energy. On any segment
\(q+\lambda h\) of ordinary width laws, (TA2) gives
\[
 \frac{d^2}{d\lambda^2}U_r(q+\lambda h)
 \ge -\frac12\sum_i\iint
    G_r(t,s)(h_i(t)-h_i(s))^2\,dt\,ds ,
 \qquad
 G_r(t,s)=\frac{e^{-(t+s)/d_r+2r\sqrt{ts}/d_r}}{d_r}.
\]
It suffices to discard the positive width-sum term and to bound the
cosine in the negative width-difference term by one.
For \(l=.892,u=.925\), the common kernel upper is
\[
 \overline G(t,s)=\frac1{d_u}
     \exp\left(-\frac{t+s}{1+u}-\frac l{d_l}(\sqrt t-\sqrt s)^2\right).
\]
This follows from \(G_r=d_r^{-1}\exp(-(t+s)/(1+r)
 -(r/d_r)(\sqrt t-\sqrt s)^2)\).
Set
\[
 Q(h)=\frac14\sum_i\iint
       \overline G(t,s)(h_i(t)-h_i(s))^2\,dt\,ds .
\]
Then \(U_r+Q\) is convex on the width segment. For a finite mixture
\(q=\sum_j a_jq_j\), any common reference \(\bar q\) gives
\[
 U_r(q)\le
 \sum_j a_j\bigl(U_r(q_j)+Q(q_j-\bar q)\bigr)-Q(q-\bar q).
\]
The reference is fixed by the rational input for each hull.
A single bound on each anchor augmented by its \(Q\) cost therefore
covers the entire hull and retains the radial difference term.

## Finite exact replay and width neighborhoods

Let \(c=l/d_l\), \(b=c+1/(1+u)\). Expanding
\(\overline G(t,s)=d_u^{-1}e^{-b(t+s)}\exp(2c\sqrt{ts})\)
gives the exact positive series
\[
 Q(h)=\frac1{2d_u}\sum_{n\ge0}
 \frac{(2c)^n\Gamma(1+n/2)^2}{n!\,b^{n+2}}
       \sum_i\operatorname{Var}_{\operatorname{Gamma}(1+n/2,b)}(h_i),
\]
with \(b\) a rate parameter. On each common survival panel,
\(h\) is affine. The required first and second moments are
therefore incomplete Gamma differences at the rates \(b,b+1,b+2\).
The omitted tail beyond \(n=190\) is bounded by the geometric
series with ratio \(c/b\), factor \(n+1\), and variance at most
two. The factor \(n+1\) bounds
\(2^n\Gamma(1+n/2)^2/n!\) by the maximum binomial coefficient
bound, with the log-convex Gamma interpolation for odd \(n\).

The aligned anchor energies use step means over each affine
subpanel. These have the same Gaussian balance. The integrated
width difference is exactly the panel length times one quarter
of the endpoint width variation, summed across labels. The
absolute aligned comparison cost is bounded by that integral,
because the same-label arcs are nested and the summed pair of
scores after centering by one lies in \([-1,1]\). At each rate
node the polar series is retained through degree 136, and the
positive remainder is at most \((1+r)r^{137}\).
Use \(r=.892,.9085,.925\) and simplex curvature below 11
to bound the gain on the two slabs, since \(U_r''\ge0\).
The physical probes are enclosed by integrating each affine
survival field against \(L_n(t)\) with weights \(e^{-t},e^{-2t}\),
using
\(L_n(t/2)=2^{-n}\sum_{j=0}^n\binom nj L_j(t)\) for the latter.

An ordinary balanced profile within the displayed \(L^1\) width
radius of any law in the corresponding hull has the accompanying
strict deficit. A balanced self-score winner satisfying the recipient
presence condition of (WT1) has the displayed larger weighted
neighborhood and deficit.

| Hull | \(L^1\) radius | Ordinary deficit exceeds | Weighted squared radius | Winner deficit exceeds |
| --- | ---: | ---: | ---: | ---: |
| Main | \(.007\) | \(.00112\) | \(.00033\) | \(.00275\) |
| Direction \((.1600,.0300)\) | \(.005\) | \(.00118\) | \(.00025\) | \(.00210\) |
| Direction \((.0300,.1300)\) | \(.001\) | \(.00089\) | \(.000075\) | \(.00067\) |

The ordinary radius is \(\int\sum_i|p_i-q_i|\,d\nu\), without
a factor of one half. The weighted squared radius is
\(\int\sqrt{2t}\,|p-q|^2\,d\nu\), using Euclidean squared norm
on the three labels. In (WT1) the transfer mass is
\(\Delta=\tfrac12\sum_i|p_i-q_i|\); for a centered three-vector
\(\Delta^2\le\tfrac23|p-q|^2\). Thus the debit per unit of the
listed weighted squared radius is at most
\((16\pi/3)u/\sqrt{2\pi(1-u^2)}\).
This residual is a single quadratic width statistic with cross
coefficients against the same rational anchor laws.

## Score deficiency on circles with a missing recipient

Let \(f\) be a balanced self-score winner and write
\(V_i=T_rf_i-\beta_i\) for its adjusted scores.
On the radius-\(\sqrt{2t}\) circle define the nonnegative
deficiency
\[
   \delta_i(t)=\min_{|x|=\sqrt{2t}}
                      \bigl(\max_j V_j(x)-V_i(x)\bigr).
\]
A positive deficiency implies \(p_i(t)=0\).
For a target law \(q\) in one of the hulls, the width transplant
estimate (WT1) holds with the extra debit
\[
                 2\int\sum_i q_i(t)\delta_i(t)\,d\nu(t).
                                                               \tag{WH1}
\]
To prove this allow the \(\Delta(t)/2\)-neighborhood in turns
of each label's deficiency-minimizer set. These are nonempty
closed sets with measurable neighborhoods. A label with
positive original measure has deficiency zero and its
minimizer set contains the points originally assigned that
label, up to null sets. The union bound and the minimum-change
allocation from (WT1) therefore still apply. The score gap on
a transfer to label \(i\) is at most
\(\delta_i(t)+2\pi L_r\sqrt{2t}\Delta(t)\) by comparison
with its nearest deficiency minimizer. The new label receives
mass \(q_i(t)\) from other labels whenever \(\delta_i(t)>0\).
Insert these costs in the same energy expansion as in (WT1).

For a balanced score winner each label wins somewhere, and
its price relative to each other label is at most one by the
score bounds \(0\le T_rf_i\le1\). Hence \(0\le\delta_i\le2\).
A sufficient version of the additional debit in (WH1) is
\[
         4\int\sum_{i:\,\delta_i(t)>0} q_i(t)\,d\nu(t).
\]
For example, the main weighted neighborhood at radius
\(.00033\) retains deficit above \(.00175\) when the integral
in this sufficient bound, before the factor four,
is at most \(.00025\). The weighted branch neighborhoods
retain deficits above \(.00170\) and \(.00047\) with analogous
integral budgets \(.00010\) and \(.00005\), respectively.
The sharper debit (WH1) uses the actual adjusted scores.

For the weighted-width test the common residual can be evaluated
without choosing a different fitted law for each probe.
Write \(R=\int\sqrt{2t}|p|^2\,d\nu\),
\(c_i=\int\sqrt{2t}\,p\cdot q_i\,d\nu\)
and \(G_{ij}=\int\sqrt{2t}\,q_i\cdot q_j\,d\nu\)
for the anchors in the chosen hull. The squared distance to
that whole hull is
\[
 \min_{a\in\Delta}\bigl(R-2a\cdot c+a^{\mathsf T}Ga\bigr).
\]
It is one convex quadratic optimization in the common
mixture weights. With (WH1), the deficiency debit is linear
in those same weights.

The remaining continuation domain includes width laws outside
these regions even when their four physical heads lie inside
the projected hulls.

[Exact rational width hulls](three_cell_d900_width_hulls_0920.json)
· [Directed checker](check_three_cell_d900_width_hulls_0920.py)
· [Aligned curvature (TA2)](THREE_CELL_ASYMMETRIC_995_FAMILY.md#the-quadratic-cost-of-breaking-the-spectator-symmetry)
· [Winner transfer (WT1)](THREE_CELL_WINNER_WIDTH_TRANSPORT.md)
· [Inherited low ray scope and AL17](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#scope-of-the-920-continuation-comparison).

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_width_hulls_0920.py
~~~
