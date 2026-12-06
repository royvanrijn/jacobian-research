# Angular impurity with shared latent label geometry

The common receiving law in the [latent angular comparison](THREE_CELL_LATENT_TRIPLE_ANGULAR.md)
retains the same three-cell assignment for all pairs. The estimates below
use this constraint to bound the angular loss between width groups,
including the quarter-width exception regime.

## Impurity identifies a shared two-type incompatibility

At a fixed latent radius use two disjoint receiving groups,
with relative weights \(\lambda,1-\lambda\) on their union.
The conditional blur kernels may differ by receiving radius.
Assume they are supported in \([-h,h]\), symmetric and decreasing.
Normalize each receiving group. Let \(u_i^-,u_i^+\) denote the
conditional angle score fields of the actual partition in the two
groups. Each three-vector is pointwise simplex-valued. Let
\(V_i^-,V_i^+\) denote the corresponding scores with the widths
held fixed and the three arcs centered separately. Put
\(f(z)=z(1-z)\). Define \(d(V)=\int f(V)\) and
\[
 D(U,V)=\int U(1-U)-\int V(1-V).
\]
Every such \(D\ge0\) because \(U\) is weakly majorized by \(V\) and
has the same mean. The majorization follows by applying circular
Riesz rearrangement to the test set for each radius, then averaging
over that group, as in (LT1). This works with arbitrary angular
fragmentation and no regularity of width profiles.

Use the actual variables
\[
  a=u^-_1,\quad b=u^+_2,\quad u=u^-_3,\quad v=u^+_3,
  \qquad Y_1=u^+_1=1-v-b,\quad Y_2=u^-_2=1-u-a .
\]
Subscripts on \(V\) will also denote the corresponding variables,
for example \(V_a=V_1^-\).
For label 1 assume every plus width exceeds every minus width
by at least \(4h\), and assume the reverse for label 2.
Then the ideal cross agreement on either moving label equals
the smaller width's mean. Indeed the support of the small score
is contained in the plateau at value one of the larger score,
for every pair of radii, since both edge blur lengths are at most
\(h\). Put
\[
 \begin{split}
 C&=\int [a(1-Y_1)+b(1-Y_2)]=\int(av+bu+2ab),\
 W&= D(u,V_u)+D(v,V_v),\qquad
 V=\int (u-v)^2,\qquad V_0=\int (V_u-V_v)^2,\qquad\
 A_3&=\tfrac12(W+V-V_0).
 \end{split}
\]
Here \(C\) is the exact sum of moving-label cross losses,
and \(A_3\) the exact cross loss of the remaining label, by
polarization. Both are nonnegative by rearrangement applied to the
same two groups. Let \(S\) be the sum of all six self deficits
in the two groups. The exact weighted conditional angular gap
on their union is
\[
 \lambda^2 D_-+(1-\lambda)^2 D_+
                         +2\lambda(1-\lambda)(C+A_3),
 \qquad D_-+D_+=S,                                        \tag{IP1}
\]
where \(D_\pm\) are the within-group sums of the three self deficits.

Set
\[
 \psi(z)=\tfrac94 z(1-\tfrac83z)_+^2,\qquad
 K_0=d(V_u)+d(V_v)+d(V_a)+d(V_b)-d(V_{Y_1})-d(V_{Y_2}).
\]
For \(0\le z\le1/8\) one has \(\psi(z)\ge z\).
The weak second derivative satisfies \(|\psi''|\le24\) on
\([0,1]\). Thus \(12 z^2-\psi(z)\) and \(12 z^2+\psi(z)\)
are convex, so any scalar \(U\) majorized by \(V^\star\) gives
\[
              \int\psi(U)\le\int\psi(V^\star)+12D(U,V^\star).
\]
The following bound holds for every ordinary angular realization:
\[
 \boxed{
 \text{gap in (IP1)}
 \ \ge\ m\left[
    \frac{225}{8192}
     \left(K_0-2\int(\psi(V_u)+\psi(V_v))\right)
                    -\frac{V_0}{2}\right]_+,\qquad
 m=\min(\lambda^2,(1-\lambda)^2,2\lambda(1-\lambda)).
 }                                                               \tag{IP2}
\]

To prove it, the two simplex equations and
\(f(1-u-a)=f(u)+f(a)-2ua\) give
\[
        S\ge K_0-2\int (ua+vb).
\]
On \(u\le1/8\) we have \(ua\le\psi(u)\). On \(u>1/8\)
and \(v\ge u/16\) use \(ua\le16av\). The remaining case costs
\(ua\le(2048/225)(u-v)^2\): indeed
\((u-v)^2>(15/16)^2u^2>(225/2048)u\).
Use the symmetric splits for \(vb\). The two cases paying squared
differences are disjoint, so
\[
 \int(ua+vb)
   \le 16 C+(2048/225)V+
      \int(\psi(V_u)+\psi(V_v))+12 W .
\]
Combine the last two estimates, put \(\beta=4096/225\) and use
\(V+W=2A_3+V_0\) and \(W\le S\). It follows that
\[
 K_0-2\int(\psi(V_u)+\psi(V_v))-\beta V_0
     \le (25-\beta) S+32 C+2\beta A_3
     \le 2\beta (S+C+A_3).
\]
Multiplying by the minimum weight in (IP1) proves (IP2).
This bound uses the individual grouped scalar convex order and the
same three-label identities, even when the mean score laws over
the two groups alone admit the opposite-transfer saturation in
[the grouped categorical test](THREE_CELL_LATENT_TRIPLE_ANGULAR.md).

### A uniform noise-scale bound without exact angular geometry

For two exact opposite width types from (TWA2), take the common
uniform angular box of width \(L\) with \(L\le A\le1/3-L\).
All reference scalar scores have the same transition impurity
\(L/3\), because the two ramps have uniform score law of total
density \(2L\) on \((0,1)\). The remaining label has identical
reference scores in the two groups. Therefore \(K_0=2L/3\),
\(V_0=0\) and \(\int\psi(V_u)=\int\psi(V_v)=27L/512\).
Substitution in (IP2) gives
\[
                     \text{gap}\ \ge\ mL/80.               \tag{IP3}
\]
No Lipschitz estimate for the actual angle scores is required.
The same proof supplies a robust bound for groups of arbitrary
varying widths. Use the exact reference impurity in \(K_0\)
and the exact \(V_0\), retaining the width separation. In
particular its margin is continuous under \(L^1\) width variation.

To transport the exact two-type comparison to a Gaussian latent
kernel, one may extract a common mixture of uniform box lengths
in \([L,(1+\epsilon)L]\), using the positive layer-cake method
after (TWA5). Require all widths and complementary widths at least
\((1+\epsilon)L\) and \(A\ge(1+\epsilon)L\).
The transition CDF \(F\) of the common blur satisfies
\(F(t)=1/2+ct\) for \(|t|\le L/2\), with
\(1/((1+\epsilon)L)\le c\le1/L\).
Thus the common reference impurity is at least \(L/3\), by
integrating \(f(F)\) on these two central ramps. On the central
ramps the score density is at most \(2(1+\epsilon)L\), so
each \(\int\psi(V_u)\) costs at most
\((1+\epsilon)27L/512\) there. On the lower wings the score is
at most \(\epsilon/2\), and their combined angular length is at
most \(\epsilon L\). Since \(\psi(z)\le9z/4\), their cost is at
most \(9\epsilon^2 L/8\). The upper wings lie outside the support
of \(\psi\) for \(\epsilon\le1/10\). The two label-3 profiles
remain equal and all six reference impurities equal by the width
guard. Hence for \(\epsilon\le1/10\)
\[
 \text{gap}\ \ge
 m\,\frac{225}{8192}\left(\frac23-\frac{27(1+\epsilon)}{128}
                                         -\frac92\epsilon^2\right)L
 \ \ge\ mL/100 .
\]
The extracted group mass squared multiplies this bound before
integrating over the latent radius. One can instead substitute the
actual normalized clipped kernels and reference scores in (IP2),
without requiring a common box mixture or paying its smaller mass.
All such bounds concern a common actual assignment. They pay
angular deficit relative to the independently aligned envelope.


## Two increasing spectator widths

Use any two disjoint latent groups \(H,J\), with exact masses \(m_H,m_J\)
before normalization. Their scores and references are \(U_{H i},V_{H i}\)
and \(U_{J i},V_{J i}\) as above. Write
\[
 K_H=d(V_{H2})+d(V_{H3})-d(V_{H1}),\qquad
 \Xi_{HJ}=\int\!\left[V_{H2}(1-V_{J2})+V_{H3}(1-V_{J3})\right].
\]
The term \(\Xi_{HJ}\) is the exact reference correction even without
support separation. For \(b=U_{H2}\), \(c=U_{H3}\),
the actual two-label mismatch
\[
 C=\int[b(1-U_{J2})+c(1-U_{J3})]
\]
is at least \(\int\min(b,c)\ge\int bc\), since \(U_{J2}+U_{J3}\le1\).
Thus the three label equations and \(f(1-b-c)=f(b)+f(c)-2bc\) give
\[
 A_{HH}+2A_{HJ}\ge [K_H-2\Xi_{HJ}]_+ .                       \tag{IP4}
\]
Indeed \(A_{HH}=D(U_{H1},V_{H1})+D(U_{H2},V_{H2})+D(U_{H3},V_{H3})
\ge K_H-2\int bc\), and the cross deficits of labels 2 and 3 sum to
\(C-\Xi_{HJ}\), with the omitted label deficit nonnegative. Hence
\[
   \text{retained gap}\ge m_H\min(m_H,m_J)[K_H-2\Xi_{HJ}]_+ .
                                                                    \tag{IP5}
\]
This is a row in the same pair allocation as (LTB). If all receiving kernels
are supported in \([-h,h]\), then \(\Xi_{HJ}=0\) whenever every label 2 and
label 3 width in \(J\) is at least \(4h\) larger than the corresponding
width of every slice in \(H\). Centered blurred smaller arcs are then
supported in the flat unit part of the larger field.

The corresponding generic correction in (IP2) is also explicit.
If exact nesting fails, set
\[
 \Xi=\int[V_a(1-V_{Y_1})+V_b(1-V_{Y_2})].
\]
The quantity \(C\) in the proof is then the sum of the two moving-label
cross deficits plus \(\Xi\). Equation (IP1) and the last inequality in
the proof yield (IP2) with the additional term
\(-225\Xi/256\) inside its square bracket. This uses exactly the group
reference and bounds any loss of nestedness.

## Stable width domains

Let the common extracted blur be any mixture of angular boxes of
lengths in \([L,(1+\varepsilon)L]\), with \(0\le\varepsilon\le1/10\).
Require the widths and complementary widths in the reference centers
and all selected receiving radii to be at least \((1+\varepsilon)L\).
The centered field for a single prescribed width \(w\) is denoted
\(V(w)\). On these widths its nonconstant distribution on \((0,1)\)
is independent of \(w\), since the two blurred arcs edges have the same
ramps with separated unit and zero plateaus. Its impurity \(d_*\) is
therefore at least \(L/3\), and the scalar integral
\[
 \psi_*=\int\psi(V(w))
 \le \frac{27(1+\varepsilon)}{512}L+\frac98\varepsilon^2 L .
\]
Equivalently, if \(F\) is the one-edge ramp then
\(\int_0^1\psi(z)\,dz=27/1024\), the slope on the central interval
\([-L/2,L/2]\) is between \(1/((1+\varepsilon)L)\) and \(1/L\),
and the lower partial wings have total length at most \(\varepsilon L\)
and height at most \(\varepsilon/2\). The upper partial wings lie outside
the support of \(\psi\).

Suppose all widths of a given label in a group are within \(\eta L\)
of its fixed center width \(w_0\). For any two widths in this range
\[
 \|V(w)-V(w_0)\|_\infty\le\eta,\qquad
 \|V(w)-V(w_0)\|_1\le\eta L .
\]
The two inequalities follow by convolving the signed difference of
centered nested arcs with a probability density bounded by \(1/L\).
Let \(\bar V=\mathbb E V(w)\) over the group. It follows that
\(\int\operatorname{Var}(V(w))\le\eta^2 L\), by using \(V(w_0)\)
as a deterministic competitor in the variance minimization.
Thus
\[
 d_*\le d(\bar V)\le d_*+\eta^2 L,\qquad
 \int\psi(\bar V)\le\psi_*+12\eta^2 L.                          \tag{IP6}
\]
The impurity identity is exact before using the variance bound.
The second inequality follows by Jensen for
\(\psi(z)+12z^2\), using \(|\psi''|\le24\).

For opposite transfers as in (IP2), choose type centers with the usual
opposite label-1 and label-2 differences at least
\(2(1+\varepsilon+\eta)L\), and with identical label-3 center width.
This ensures \(\Xi=0\) throughout the two width neighborhoods. The real
label-3 widths and their group means vary independently. In (IP2),
\[
 K_0\ge (2/3-2\eta^2)L,\qquad
 V_0\le \|V_u-V_v\|_\infty\|V_u-V_v\|_1\le4\eta^2L.
\]
There is no requirement that the two type center changes be symmetric.
If the two third-label center widths differ by at most \(\zeta L\),
replace \(4\eta^2L\) by \((2\eta+\zeta)^2L\). The comparison secures
the following uniform margin:
\[
  \min(m_-^2,m_+^2,2m_-m_+)\,L\,
 \left[
  \frac{225}{8192}\left(\frac23-\frac{27(1+\varepsilon)}{128}
                            -\frac92\varepsilon^2-50\eta^2\right)
                    -\frac{(2\eta+\zeta)^2}{2}
 \right]_+ .                                                   \tag{IP7}
\]
For \(\eta=1/20\) and \(\zeta=0\), the square bracket exceeds \(1/250\)
for a common box and \(1/500\) throughout \(0\le\varepsilon\le1/10\).
Endpoints and sufficient strictness follow by rational arithmetic.

For (IP5), suppose the three \(H\) widths are within \(\eta L\) of
any fixed \(H\) center in the same interior domain. If the two \(J\)
spectator widths have the stated nesting separately relative to the
entire \(H\) width domain, (IP6) gives
\[
       \text{retained gap}\ge
 m_H\min(m_H,m_J)(1/3-\eta^2)L .                               \tag{IP8}
\]
The \(J\) widths have no oscillation restriction. The difference between
their two spectator widths may be arbitrary. On the common box, taking
exact \(H\) widths reduces (IP8) to the same constant as the repeated
triangle (LTD). Equation (IP5) is available with the exact reference
when the two spectator gaps or the blur widths are not uniform.

## Application to the signed quarter-width estimate

At every positive latent radius \(s\) and receiving radius \(R\), the
Gaussian angular kernel is \(k_R\), a symmetric decreasing smooth density
with strictly negative derivative at each angular distance in \((0,1/2)\).
Use its layer-cake representation by normalized boxes
\(k_R(\theta)=k_R(1/2)+\int 1_{\{|\theta|\le\ell/2\}}
\, c_R(\ell)d\ell/\ell\), where \(c_R(\ell)=-\ell k_R'(\ell/2)/2\).
For a compact receiving interval away from zero, the minimum of
\(c_R(\ell)\) over that interval is strictly positive on any compact
box-length interval in \((0,1)\). This minimum, integrated over lengths
\([L,(1+\varepsilon)L]\) with \(\varepsilon>0\), extracts a positive
common blur. Rearrangement keeps the pair remainder nonnegative.
Normalize the common measure on lengths and include its total mass
in \(m_H,m_J\) or \(m_-,m_+\). The groups can be arbitrary measurable
positive-mass subsets of the receiving interval. The exact varying
kernels in (IP2) and (IP5) offer another option with no common blur
layer allocation. Integrate the resulting verified reserve in
\(s e^{-s^2/2}\,ds\) as in (LTB).

For example choose the two type centers
\[
 p^-=(1/16,29/48,1/3),\qquad p^+=(29/48,1/16,1/3).
\]
On \(0<L\le1/20\), \(\varepsilon\le1/10\), \(\eta=1/20\), their
width neighborhoods satisfy (IP7) with these constants. Both groups
lie in the nearly binary regime \(B\) of (QX1), and outside the
quarter-floor set \(G\). For any appearance of these two width groups
in the same positive latent radial range, their reserve adds to the
signed comparison in (QX6) without disturbing its quadratic pairing
or its ordinary balance correction. The same applies to their
permutations. For regular \(H\) with all three widths at most \(3/8\)
and a nearly binary \(J\) whose active widths are at least \(23/50\),
(IP8) has nesting whenever \(2(1+\varepsilon)L\le 23/50-3/8\).
Here one also assumes the stated small width oscillation in \(H\).

More generally, let \(\mathcal U\) be the radial pair set used by a new
reserve \(\mathcal R\), with both orders of each cross pair. For (IP4)
the pair set comprises \(H^2\) and the two orders of \(H\times J\).
For (IP2) it comprises the square of the union. One can use fixed
radial sets containing the corresponding groups at every latent radius.
The prior actual-angular correction in (QX6) occupies only
\(D(t,s)|z(t)-z(s)|^2\) on \(G^2\). Its existing retained expense
on \(\mathcal U\) is
\[
 P_{\mathcal U}=\iint_{\mathcal U\cap G^2}D(t,s)
                   |z(t)-z(s)|^2\,d\nu(t)d\nu(s).
\]
Since the full angular loss on \(\mathcal U\) pays either the new
reserve or the existing expense, and the original expense outside
\(\mathcal U\) is retained, the net addition to the lower bound is
\([\mathcal R-P_{\mathcal U}]_+\). This leaves all aligned reserve rows,
including QX7–QX8, unaffected. For small regular width oscillation
\(P_{\mathcal U}\) is quadratic in that oscillation. If one also
uses QX4 or other actual-angular lower bounds, include any payment
for the same pairs in \(P_{\mathcal U}\) or share them through a
budget allocation. In particular with the notation of (QX6),
\[
 S_r(T)-S_r(A)\ge
 (\delta-\eta_{\rm row})X^2-2mXY+(1-k)Y^2+
                         [\mathcal R-P_{\mathcal U}]_+.
                                                                    \tag{IP9}
\]
When one endpoint is exactly pure, all its angular pair deficits
vanish identically regardless of the other endpoint. At a nearly pure
endpoint with impurity \(e=1-\max_i q_i\), the loss versus aligned
arcs is at most \(2e\), by evaluating each against the pure endpoint
and using scores bounded by one. The loss is also at most \(4e\beta_1(a)\)
by the centered-kernel bound in the proof of QX7. Thus no uniform
strict actual-angular penalty can close the full dominant-width regime.
It must be carried by a width-dependent aligned reserve or by a
constraint relating these radii to other receiving groups. Likewise
these impurity estimates do not establish that every candidate has
the required local coexistence, and the positive reserve must still
pay the remaining signed exception deficit for an unconditional
result.


## Width binning removes the oscillation restriction

Let \(K\) be a common symmetric decreasing extracted blur supported in
\([-h,h]\), with density at most \(M\), and put
\(d_*=\mathbb E|\Theta-\Theta'|\) for independent shifts from \(K\).
Both statements below use widths and complementary widths in \(H\)
of at least \(2h\). For any centered arc of a guarded width \(w\),
the two-point overlap equals \(w-|\Theta-\Theta'|\), so
\(d(V(w))=d_*\) for every such width. The elementary distribution
function formula
\[
  \mathbb E|\Theta-\Theta'|=2\int F(1-F)
     \ \ge\ \frac{2}{M}\int F(1-F)F'
     =\frac1{3M}
\]
also gives a lower bound from just the density cap. No common box
mixture is needed for this part.

Assume that the two spectator widths in \(J\) exceed the respective
widths in \(H\) by at least \(4h\), with no other oscillation
restriction. Split \(H\) by the shrinking label width \(p_1\) into
\(N\) bins of diameter at most \(2\sqrt{d_*/(3M)}\), where
\(N=\max(1,\lceil(b-a)/(2\sqrt{d_*/(3M)})\rceil)\) if it ranges
in \([a,b]\). For each bin use the midpoint of its \(p_1\) interval
as the reference width. The two unused width coordinates may
vary independently subject to label closure. The impurity identity
\(d(\bar V)=d_*+\int\operatorname{Var}V(w)\) and the \(L^1\) and
\(L^\infty\) shift estimates in (IP6), with \(M\) replacing \(1/L\),
give \(d(V_{H1})\le d_*+d_*/3\) in each bin. Hence its (IP4)
margin is at least \(2d_*/3\). The bins use disjoint pair
budgets: each uses only its own self pairs and its cross pairs
with \(J\). Let \(m_j\) be a bin's mass and \(m_H=\sum_jm_j\).
\[
 \begin{split}
 \text{retained gap}
 &\ge\frac{2d_*}{3}\sum_jm_j\min(m_j,m_J)\
 &\ge\frac{2d_*}{3}\frac{m_H^2m_J}{m_H+N m_J}.                 \tag{IP10}
 \end{split}
\]
The second inequality follows from
\(\min(x,y)\ge xy/(x+y)\) and Cauchy--Schwarz. For a common
box mixture of minimum length \(L\) one may instead use
\(d_*\ge L/3\), \(M\le1/L\), bin size \(2L/3\), and final scalar
coefficient \(2L/9\).

To cover a wide dominant-width region in [(QX6)](THREE_CELL_QUARTER_WIDTH_SWITCHES.md#a-signed-comparison-across-an-arbitrary-exception-set), take \(H\)
where label 1 has width at least \(4/5\) and both other widths
are at least \(2h\). The latter widths can otherwise range
independently below \(1/5\), subject to balance and label closure.
Regular \(J\) with all widths at least \(1/4\) has the requisite
two spectator gaps whenever \(h\le1/80\). One can also use
nearly binary \(J\) where label 1 is its small label and widths
2 and 3 are at least \(12/25\). All pairs in this application
meet the exceptional set \(E\), so every verified (IP10)
reserve can be added in (IP9) with \(P_{\mathcal U}=0\).
An analogous regular-to-binary application takes \(H\) with
widths in \([1/4,3/8]\), and \(J\) with both active widths
at least \(23/50\), using \(4h\le23/50-3/8\). Charge the shared
regular-pair budget as in (IP9).
The guard near exactly pure widths is necessary for an
actual-angular comparison, as the pure endpoint calculation
above shows.


## A fourth-degree condition on the common score law

The scalar penalty can be represented by an ordinary polynomial
when the angular model retains moments only up to degree four. Put
\[
 P(z)=\frac{4608}{2527}\,z(1-z)(1-5z/3)^2 .
\]
This is nonnegative on \([0,1]\). For \(z\le1/8\) the last two factors
have product at least \(2527/4608\), giving \(P(z)\ge z\).
The split used in (IP2) gives the pointwise condition
\[
 P(u)+16av+(2048/225)(u-v)^2-ua\ge0
\]
on the same two probability simplices, and gives its companion with
\((u,a)\) and \((v,b)\) interchanged. The absolute second derivative of
\(P\) is at most \(16\), by the quadratic formula for \(P''\) on
\([0,1]\). Thus \(\int P(U)\le\int P(V^\star)+8D(U,V^\star)\) by scalar
convex order. The proof of (IP2) gives the same inequality with \(P\)
in place of \(\psi\), retaining \(V_0\) and the exact nesting correction.
For a common uniform box, \(\int P(V(w))=2L(4608/2527)/36\) on the
guarded widths. This form is weaker than the continuous penalty
there. It identifies an available inequality on the joint score
moments without requiring reconstruction of a circular coloring.
