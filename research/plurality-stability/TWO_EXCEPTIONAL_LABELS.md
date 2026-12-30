# The two exceptional labels under symmetry of the ordinary labels

Let \(S_r(f)=\sum_i\langle f_i,T_r f_i\rangle\) for standard Gaussian
measure and the Ornstein–Uhlenbeck operator of correlation \(r\). For a
scalar function use the same notation with one summand. All partitions
below are measurable. A balanced partition has masses \(1/m\).
We use the transition locations and ordinary and exceptional label
classification of [ZeHua Lu, *Symmetry Breaking and Phase Transitions
in Gaussian Noise Stability*, arXiv:2612.31389v1](https://arxiv.org/pdf/2612.31389v1).
In §24.3 a cell is exceptional if its scalar stability is at most
\((1-r^{1/8})J_r(1/m)\), where \(J_r(p)\) denotes the stability
of a Gaussian halfspace of mass \(p\). We use the preprint's stated
estimates as inputs. No independent verification of the full
transition analysis is claimed.

**TE1.** Suppose \(m\) is sufficiently large, \(r_1(m)<r<r_2(m)\) and
\(f\) is an unrestricted balanced maximizer over finite dimensions.
Assume a group acts orthogonally on the input, permutes the labels
equivariantly, and acts transitively on the unordered pairs of the
\(k=m-2\) ordinary labels. The group may interchange the two exceptional
labels. Then \(f\) belongs to a single specified equivalence class,
up to isometry, unused coordinates, relabeling and null sets.

Use independent standard normals \(X_1,\ldots,X_k,z\). Let
\(I=\arg\max_i X_i\), and use
the consecutive gaps of the descending order statistics of \(X\).
The class is given by the following rule \(P\).

* On a set \(D\) of mass \(2/m\), choose the exceptional label with
  sign \(\operatorname{sgn} z\). Elsewhere choose \(I\).
* \(D\) is decreasing in each ordinary gap and increasing in \(|z|\).
  It is the unique fixed point in the class specified below of the
  priced score update (1). Thus \(P\) uses only the ordinary zero-sum
  space and one orthogonal coordinate.

This is a partial answer to [Question 40.3](https://arxiv.org/pdf/2612.31389v1#page=206).
The symmetry in TE1 is an additional hypothesis. The result gives at
most one class under that hypothesis. It leaves open whether every
unrestricted maximizer has this symmetry, or even whether one does.
Lu's Theorem 32.6 gives approximate decisions without requiring the
ordinary and exceptional frames to be orthogonal. The fixed-correlation
[transitive theorem](TRANSITIVE_SIMPLEX.md) concerns transitivity on
all labels. Here \(r\to0\) and there are two different kinds of labels.

The key extra estimate is (6). The margin between the two exceptional
labels can vanish where the ordinary and exceptional groups also tie.
We measure an internal sign error against its own margin, including
the conditional probability of hitting \(D\). After orienting the
sign axis by the signed centroid, the remaining high degrees can be
bounded at a small **fixed** auxiliary correlation. This avoids a
loss growing like a power of \(m^r\) on the rare event.

## A reference rule in the transition window

In the construction and comparison take
\(r\log\log k\to\log 2\). Put
\[
 e=2/(k+2),\quad L=\log k,\quad d=\bar\Phi^{-1}(1/k),\quad
 J=\Pr(N>d,N'>d),\quad s=kJ,\quad \sigma=\sqrt{1-r^2},
\]
where the standard normal pair has correlation \(r\). By Lu (23.5),
\(s=k^{-1+o(1)}\) and \(e/s=k^{-(2+o(1))r}\).
Write \(M=\max X_i\), \(B_p=\{M\le y_p\}\) with
\(\Phi(y_p)^k=p\), \(B=B_e\), and \(\delta=k^{-r/2}\).
Tests involving these raw coordinates use an independent common mean
if the input only contains their zero-sum projection.

For an event \(D\) as above put \(D_\pm=D\cap\{\pm z>0\}\),
\(P_i=1_{D^c,I=i}\), \(P_\pm=1_{D_\pm}\),
\(h_j=T_rP_j\) and \(H=T_r1_{\{I=i\}}\) evaluated at \(i=I\).
The update is
\[
 G_D=h_I-\max(h_+,h_-),\qquad
 \mathcal T D=\{G_D\le\lambda_D\},\qquad
 \Pr(\mathcal T D)=e.                                                \tag{1}
\]
Consider the class of events with the stated gap and absolute-value
monotonicities, depending only on those variables, with mass \(e\),
and satisfying
\[
 \Pr(B_{e(1-\delta)}\setminus D)+
 \Pr(D\setminus B_{e(1+\delta)})\le k^{-100}.                       \tag{2}
\]
It contains a threshold on \(M-\bar X\) at its mass-\(e\) quantile.
Indeed \(|\bar X|\le C\sqrt{L/k}\) except on probability \(k^{-200}\)
for large fixed \(C\). In this range of quantiles the log derivative
of \(\Phi(y)^k\) is comparable to \(Ld\), by Mills' bounds. This
both locates the centered quantile within \(2C\sqrt{L/k}\) of \(y_e\)
and gives (2), since \(Ld\sqrt{L/k}=o(\delta)\).
The threshold is decreasing in each gap because the centered
maximum equals \(\sum_{j=1}^{k-1}(1-j/k)(X_{(j)}-X_{(j+1)})\)
in descending order. The class is compact in measure at each fixed \(k\)
by monotonicity. On each bounded rectangle take a diagonal subsequence
on rational interior points after reversing the increasing coordinate.
The two monotone extensions coincide off a Lebesgue null set, by
slicing along the all-ones direction. The variables have a density,
and the probability constraints are closed.

The highest ordinary score is \(h_I\) by exchanging the two competing
coordinates of the noisy sample. The best exceptional score is
\(h_{\operatorname{sgn}z}\) by reflection. These comparisons are
strict off ties by the strict density inequalities on positive-measure
sets. Each \(h_i-h_\pm\) is analytic and nonconstant by injectivity
of Gaussian smoothing, so \(G_D\) has null levels. Its continuous
image is an interval, giving a unique price.

On fixing the noisy sign coordinate, the gap argument of Lu,
Lemma 26.3 (pp. 105–106), gives monotone increase of \(h_I\) and decrease of each
\(h_\pm\) as ordinary gaps increase. More explicitly, on each sorted
chamber the inward normal of the ordinary region has nonnegative
prefix sums and zero total sum in rank order. Averaging over assignments
of ranks with Gaussian weights makes the probability of membership
in any input prefix nonincreasing down the ranks, by pair exchange.
For \(P_I\) condition also on rank one being assigned to \(I\), and
include the nonnegative wall derivative at a top tie. Summation by
parts gives the claim, with reversed sign for an exceptional slice.
The distributional argument applies by monotone slicing in the gaps,
as in that lemma. Increasing \(|z|\) decreases \(h_I\) by stochastic
ordering of the absolute noisy normal. For \(z\ge0\), \(h_+\)
increases since each positive exceptional slice in the noisy sign
variable is an upper ray. Reflection gives the other half. Thus
\(\mathcal T D\) has the required monotonicities.

We check its location. For \(p\) between \(e/2\) and \(2e\), at
each prescribed threshold and uniformly for \(0\le b\le b_0\)
for a sufficiently small fixed \(b_0>0\),
\[
 T_b1_{B_p}=(1+o(1))p
 \quad\text{outside probability }k^{-150}.                       \tag{3}
\]
The exceptional probability bound is for each such \(p,b\). Indeed
clip the \(X_i\) at \(30d\) in absolute value. Each conditional upper
tail at \(y_p\) is then at most \(k^{-0.9}\) if \(b_0\) is small
enough. Their sum has mean \(k\bar\Phi(y_p)+o(1)\), and deviates by
at most \(k^{-1/4}\) outside the stated probability by bounded
differences. The sum of squares is \(o(1)\). Multiply the complementary
probabilities and remove clipping. In particular (2) implies
\(T_r1_D\le 3e\) outside probability \(O(k^{-150})\).
Indeed Gaussian hypercontractivity gives
\(\|T_r1_F\|_4\le\Pr(F)^{1/(1+3r^2)}\) for
\(F=D\setminus B_{e(1+\delta)}\), so \(\Pr(T_r1_F>e)=O(k^{-150})\).

By Lu, Lemma 25.1 (pp. 95–96), with
\(h(x)=\int\phi_\sigma(y-rx)\Phi(y)^{k-1}dy\),
\(H=h(M)(1+O(rk^{-1/4}))\) outside probability \(k^{-150}\).
Here \(\phi_\sigma\) is the centered normal density of variance
\(\sigma^2\). On the above quantile interval \(h(y_p)\asymp s\)
and \(d h(y_p)/d\log p\asymp sr/L\). The choice \(d=\bar\Phi^{-1}(1/k)\)
instead of the lemma's \(1/(k+1)\) quantile changes the scales by
\(1+o(1)\). Since \(H-2T_r1_D\le G_D\le H\), the price lies between
\(h(y_{e(1-\delta/2)})\) and \(h(y_{e(1+\delta/2)})\). Indeed bracket
the two level probabilities using \(e(1\pm\delta/4)\) and
\(e+srk^{-1/4}=o(sr\delta/L)\). The outer thresholds in (2) then
give (2) for the update, with total error \(O(k^{-150})\).

Maximize \(S_r(P)\) over this compact class. The update strictly
improves the linear pairing with the old scores unless the event
was fixed, since the price cancels and the levels are null. The
quadratic remainder is nonnegative. Hence a fixed point exists.
Use any such fixed point below, with \(G=G_D,\lambda=\lambda_D\).
Every candidate is balanced by permutation symmetry and reflection.

## The entry margin

For any competing event \(E\), allowing extra Gaussian coordinates,
put \(F_0=1_{E\triangle D}\), \(\nu=E_\gamma F_0|G-\lambda|\),
where \(E_\gamma\) denotes expectation. Uniformly for
\(E_\gamma F_0\le e k^{-c_0r}\) with fixed \(c_0>0\),
\[
                         S_r(F_0)=o(\nu).                         \tag{4}
\]
Here and below a relative error is bounded by a vanishing factor
times its argument, including when that argument is zero.

We give the adaptations of Lu, Lemma 26.5 and Proposition 26.6
(pp. 106–108), because the sign variable adds a boundary. On a winning chamber
with a fixed sign, \(\partial_iG\ge\partial_i h_i\) for \(i=I\).
For \(|G-\lambda|\le\lambda/2\), \(cs\le h_i\le3/4\) by
\(h_i+h_{\operatorname{sgn}z}\le1\) and \(\lambda\asymp s\).
In \(\max(|z|,\|X\|_\infty)\le R_j=2^jd/(12r)\) we have
\(\partial_iG\ge A_j=crds\,k^{-3j}\). For \(j=0\) the winning
noise is at least \(d/4\) except on an event bounded by
\(\Phi(d/2)^{k-1}\), since every other noise would have to be
below \(d/2\). The Gaussian score derivative gives the bound.
For the induction use the law of the noisy vector at this input.
The smaller cube of radius \(R_{j-1}\) misses mass and has wall
area at most \(k^{-30}\), since \(R_{j-1}-rR_j\ge10d\) eventually.
Gaussian isoperimetry on the ordinary cell intersected with this
cube gives interior perimeter at least \(cs\). Its inward normal
has \(i\)-component at least \(A_{j-1}/(Cr)\) on the price surface
by the previous derivative bound and \(|\nabla(h_i-h_\pm)|\le Cr\),
and \(1/\sqrt2\) on a winning wall. At \(z=0\) the two traces agree
apart from a null level in that plane by the \(i\)-derivative bound.
Equivalently the price graph is the union of the two one-sided
graphs glued continuously where present. The ordinary cell has
locally finite perimeter by gap and sign monotonicity, and the
\(i\)-derivative of its indicator is nonnegative also outside the
cube by first-gap monotonicity. Thus \(\partial_i h_i\ge c's A_{j-1}\),
which suffices.

Outside \(|G-\lambda|\le sk^{-c_0r/4}\) the mass \(p\) of errors
has energy at most \(p^{2/(1+r)}\) by hypercontractivity. Dividing
by \(psk^{-c_0r/4}\) gives \(o(1)\) since \(p\le ek^{-c_0 r}\)
and \(s=k^{-1+2r/(1+r)}\exp(o(rL))\). In the band use shells
\(R_{j-1}<\max(|z|,\|X\|_\infty)\le R_j\), starting with the
whole inner cube. Let \(F_j'\) be the band errors there and
\(\nu_j\) their cost. With \(a_j=L^{-10}/(1+R_j)\) and
\(g=T_{\sqrt r}\psi,\ \|\psi\|_2=1\), one has
\[
 |E_\gamma F_j'g|^2
 \le {C\nu_j\over a_j A_j}
                 \int_{\mathcal A_j} (|g|^2+|\nabla g|^2)d\gamma . \tag{5}
\]
On each winning fiber in \(X_i\) divide \([-R_j,R_j]\) into
mesh intervals of length \(a_j\), cut off at the ends. For each
interval \(U\) put \(m_U=\sup_{u\in U}\phi(u)\). A mass \(p'\)
of band errors in this interval and shell costs at least
\(A_j(p')^2/(4m_U)\), since the part with \(|G-\lambda|<t\)
has length at most \(2t/A_j\) by monotonicity and the derivative
bound. For every such error point \(u\in U\), the density on
\([u,u+a_j]\) is comparable to \(m_U\) since
\(a_j(1+R_j)\le1\). The one-dimensional Sobolev estimate gives
\[
 |g(u)|^2\le {C\over a_j m_U}\int_u^{u+a_j}
          (|g|^2+a_j^2|\partial_i g|^2)\,d\gamma_1 .
\]
Thus the factor \(m_U\) cancels when controlling
\((p')^2\sup |g|^2\) on the error points. Take \(\mathcal A_j\)
to contain all these extensions. Each lies in the same winning
chamber and within \(U\) extended by \(a_j\) to the right.
The extended mesh intervals overlap boundedly. Cauchy–Schwarz
in the sum and transverse integral proves (5).

For \(j\ge1\) one may take the exterior of the cube of half radius
\(R_{j-1}/2\). The integral is at most
\(C\Pr(\mathcal A_j)^{(1-2r)/(1+2r)}\) by hypercontractivity,
since both tests are \(T_{\sqrt{2r}}\) of bounded \(L^2\) fields
by the Hermite expansion. After division by \(a_j A_j\) these
bounds sum to \(o(1)\) by the Gaussian tails
\(2(k+1)\exp(-R_{j-1}^2/8)\).
For \(j=0\) take \(B_{2e}\) plus a set of probability \(O(k^{-90})\).
Indeed an extended point has either \(T_r1_D>sL^{-10}\) or
\(|H-\lambda|\le sL^{-5}\). This follows by the
\(r/\sigma\)-Lipschitz bound on \(\Phi^{-1}T_r1_A\) for each
event \(A\), applied to the ordinary winning event and to \(D\),
and Mills' bounds. The Lipschitz bound follows by maximizing a
normal first moment at prescribed mass in the derivative formula.
Now use (3), (2) and the price and \(H\) estimates above.
The integral on \(B_{2e}\) is \(O(e)\). Discard its exceptional
points in (3) at \(b=2r\) by hypercontractivity. On what remains,
the squared operator norm of \(1_{B'}T_{\sqrt{2r}}\) is bounded
by \(Ce\) by applying the symmetric row sum bound to
\(1_{B'}T_{2r}1_{B'}\), with indicators acting by multiplication.
Since \(e/(a_0 A_0)=o(1)\), Cauchy–Schwarz over shells and duality
give (4).

## The internal sign margin

Let \(f\) be a balanced hard competitor, \(E\) its exceptional event,
and \(Z\) the full standard Gaussian input, including \(X,z\).
Suppose the signed centroid \(E_\gamma Z(f_+-f_-)\) is parallel
to the \(z\)-axis. Write \(F\) for the indicator that both rules
choose the exceptional group but choose opposite signs. Assume the
hypothesis of (4) and \(E_\gamma F=o(e)\). Set
\[
 \omega=E_\gamma F|h_+-h_-|,\qquad
 q=f_+-f_--(P_+-P_-).
\]
Then
\[
                            S_r(q)=o(\omega+\nu).                 \tag{6}
\]
To see this write \(Y\) for all coordinates other than \(z\) and
\(w(Y)=T_r1_D(Y,0)\). For fixed noisy ordinary coordinates, entry
restricts the absolute value of the noisy sign variable to an upper
interval. On that interval the conditional signed bias at magnitude
\(u\), in absolute value, is \(\tanh(r|z|u/\sigma^2)\).
Conditioning on a larger magnitude only increases its mean. Without
the restriction the absolute bias is \(2\Phi(r|z|/\sigma)-1\).
The probability of entry is smallest at \(z=0\). Thus
\[
 |h_+-h_-|\ge c r\min(1,|z|)w(Y),\qquad
 W=E_\gamma F\min(1,|z|)w(Y)\le C\omega/r.                       \tag{7}
\]

We need two bounds on \(w\). Off probability \(O(k^{-90})\) it
is at least \(e/2\), by the inner box in (2), (3) and Markov's
inequality. At input \(z=0\) the noisy sign density is bounded
by twice the standard normal density. Also
\(\|1/w\|_4\le k^{1+o(1)}\). Indeed \(\Phi^{-1}w\) has Lipschitz
constant \(r/\sigma\) and median at least \(\Phi^{-1}(e/2)\).
Gaussian concentration bounds its downward deviation by
\((r/\sigma)u\) with tail at most \(2\exp(-u^2/2)\).
Use Mills' bounds on the reciprocal at
\(-|\Phi^{-1}(e/2)|-(r/\sigma)u\) and integrate the fourth power.
The extra exponential in this integral is bounded by
\(\exp(O(rd\,u+r^2u^2))\), costing \(\exp(o(L))\) after integration.

Fix \(0<b<b_0/2\), with \(2b<1/8\). We claim
\[
                            S_b(F)\le C_b W.                     \tag{8}
\]
For \(g=T_{\sqrt b}\psi,\ \|\psi\|_2=1\), on \(|z|\le1\) put
\(p(Y)=\int_{-1}^1 F\,d\gamma_1\). Then
\(p(Y)^2\le C\int_{-1}^1 F |z|\,d\gamma_1\) by bounded density.
Apply Cauchy–Schwarz with weight \(w\) and use the one-dimensional
Sobolev bound for \(\sup_{|z|\le1}|g|^2\) by the integral of
\(C(|g|^2+|\partial_z g|^2)\) on that interval. Restrict the
transverse integral to
\(A=\{Y:(Y,1)\in D\}\), using monotonicity in \(|z|\).
For \(|z|>1\) use Cauchy–Schwarz directly with weight \(w\)
and restrict to \(D\). It therefore suffices to show
\[
 \int_{(A\times[-1,1])\cup D}
         { |g|^2+|\partial_zg|^2\over w}\,d\gamma=O_b(1).
\]
The domain is contained in \(B_{2e}\) off probability \(O(k^{-100})\),
since membership of \(Y\) in \(A\) forces entry for every \(|z|>1\).
On \(B_{2e}\) the integral without the denominator is \(O_b(e)\)
by (3) at \(2b\) and the row sum argument after (5). The tests
have bounded fourth moments by hypercontractivity at \(\sqrt{2b}\).
On the small exceptional sets, including \(w<e/2\), use Hölder
with exponents \(2,4,4\) for the squared tests, the reciprocal,
and the indicator. This proves (8) by duality.

The constant term of \(q\) vanishes by balance. Write
\(q=q_0-2F\operatorname{sgn}z\) with \(|q_0|\le F_0\).
The transverse first moments of these two terms cancel in \(q\)
by the signed centroid hypothesis and reflection symmetry of the
reference. Thus its first-degree energy is
\[
 r(E_\gamma zq)^2
 \le 2r(E_\gamma zq_0)^2+8r(E_\gamma F|z|)^2 .
\]
Here \(r(E_\gamma zq_0)^2\le S_r(q_0)\le S_r(F_0)\) by kernel
positivity. For the \(z\)-projection of the sign change we have
\[
 4r(E_\gamma F|z|)^2
 \le 4r W\,E_\gamma{F(|z|+z^2)\over w}=o(\omega).
\]
For the last equality use \(w\ge e/2\) off the exceptional set
and \(E_\gamma F(|z|+z^2)=o(e)\), by Cauchy–Schwarz on the
independent box \(B_{2e}\) and (2). The exceptional set is harmless
by the reciprocal estimate. In degrees at least two the sign-flip
term \(-2F\operatorname{sgn}z\) has energy at most
\(4(r/b)^2 S_b(F)\) by kernel positivity and Hermite expansion.
This is \(O_b(r\omega)\). The remaining term is bounded in absolute
value by \(F_0\) and costs \(o(\nu)\) by (4). The triangle inequality
for smoothed norms proves (6).

In particular the fixed point within (2) is unique up to null sets.
Compare two such rules on the same variables. The ordinary changes
are bounded in summed energy by \(S_r(F_0)\), since their pointwise
sum of absolute values is \(F_0\). The exceptional changes cost
\((S_r(1_E-1_D)+S_r(q))/2=o(\nu)\), as \(F=0\) and (2) implies
the entry closeness. The linear loss against the old scores is
exactly \(\nu\) after the equal prices cancel. A distinct second
fixed point would strictly lose by the quadratic expansion, and
interchanging the two gives a contradiction.

## Locating the frames under the hypothesis of TE1

We detail the inputs from Lu v1 for an unrestricted maximizer.
Theorem 31.4 and its proof (pp. 158–159) put this interval in (28.5) with
\(r\log\log k\to\log 2\) and exactly two exceptional labels. The
maximizer is hard by Theorem 6.1 (p. 18). Use the ordinary unit vectors
\(v_i\) of §27.1 and \(I_v,M_v\) for their winner and maximum.
For an absolute \(\eta>0\),
\[
 \max_i\left|E_\gamma[Z f_i]-c_m v_i\right|\le k^{-1-\eta},
 \qquad
 c_m=E[N\exp(-m\bar\Phi(N))]\asymp d/k.                           \tag{9}
\]
In Lu §§27.3–27.4 (pp. 117–119) the ordinary residuals are
\[
 e_i=S_r\!\left(f_i-\exp(-m\bar\Phi(v_i\cdot Z))-R_i^+\right)
       /J_r(1/m),\qquad \bar e=m^{-1}\sum_{i\text{ ordinary}}e_i.
\]
Theorem 32.2, (32.12) on p. 163, gives
\(\sum_i e_i=O(m^{-1/200})\) since the other terms are
nonnegative by Lemma 27.5, (27.21), and §27.6. The correction
\(R_i^+\) in (27.14) has transverse degrees at least two,
hence no first moment. Projection onto total degree one gives (9), since
\(\sqrt{J_r(1/m)/r}=k^{-1+o(1)}\).
The size of \(c_m\) follows by the substitution \(u=m\bar\Phi(N)\)
and the normal tail bounds.

Write \(b_i=E_\gamma Z f_i\) for the ordinary centroids. Their sum
is \(O(ed)\) in norm by balance, since any normal projection on an
event of mass \(e\) has integral bounded by \(\phi(\bar\Phi^{-1}(e))\).
The centered vectors have a common length comparable to \(d/k\).
Their Gram matrix is scalar on the zero-sum subspace by transitivity
on unordered pairs (which also gives transitivity on vertices for
\(k\ge3\)). Thus their unit normalizations form an equivariant
regular simplex, within \(k^{-\eta/2}\) of the \(v_i\), reducing
\(\eta\) as needed.

Among equivariant regular simplex frames of unit vectors \(a_i\),
choose one maximizing
\[
 E_\gamma\left[\sum_{i\le k} f_i z_i+1_E\max_{i\le k} z_i\right],
                         \qquad z_i=a_i\cdot Z.                   \tag{10}
\]
The feasible set is compact and nonempty. The first term loses
\(\frac12|b_i-\bar b|\sum_j|a_j-\widehat b_j|^2\) relative to
the centroid frame \(\widehat b_j\) just constructed. The second
has absolute value \(O(ed)\) uniformly by the Gaussian union
bound and tail integration on an event of mass \(e\).
All distances in the sum are equal by transitivity. Therefore
\(\max_i|a_i-\widehat b_i|=O(k^{-1/2})\).

Represent the \(a_i\) projections as
\(z_i=(X_i-\bar X)/\sqrt{1-1/k}\) by adjoining a common mean.
The maximum and all scores change from those of the \(v_i\)
to the \(X_i\) by at most \(k^{-\eta'}\) off probability
\(k^{-100}\) for some \(\eta'>0\), by the Gaussian union bound.
By Theorem 32.6(2) on p. 169 the probability of choosing a wrong ordinary
winner is \(O(k^{-\eta''})\) for some \(\eta''>0\). Here changing
the winner requires an iid top gap at most \(2k^{-\eta'}\).
Its probability is \(O(d k^{-\eta'})\), by integrating
\(k(k-1)\phi(x)\Phi(x)^{k-2}\phi(x+u)\) over this gap interval
and the second height \(x\). For \(0\le x\le3d\) bound the last
density by \(Cd\bar\Phi(x)\), and use the Gaussian tails elsewhere.

By Theorem 32.6(1) the exceptional decision differs from the event
\(m\exp(-m\bar\Phi(M_v))\le V\) with its inner sign choice by
at most \(m^{-1-1/1000}\). For two labels
\(\|V-2\|_\infty=O(m^{-2r/(1+r)}L/r)\) up to a bounded factor,
by (32.29) and the contraction proof of Theorem 32.3 (p. 166).
At \(M=y_e\), \(m\exp(-m\bar\Phi(M))=2+O(L^2/k)\). Changing
the height there by \(k^{-\eta'}\) changes log mass by
\(O(Ld k^{-\eta'})\). Using the same derivative bound throughout
the quantile neighborhood, and monotonicity to bracket the decision,
gives \(\Pr(E\triangle B)\le e k^{-c_0r}\) for some \(c_0>0\).
In particular (4) applies after decreasing \(c_0\).

Let \(t\) be the unit direction of the inner sign in Theorem 32.6,
oriented towards \(+\). The signed centroid satisfies
\[
 e^{-1}E_\gamma[Z(f_+-f_-)]=\sqrt{2/\pi}\,t+o(1)
 \quad\text{in Euclidean norm}.                                  \tag{11}
\]
Indeed (32.11) replaces \(m f_\pm\) by the weights \(w_\pm\)
in the smoothed norm at error \(m^{-1/300}\), and (32.35) on p. 167
replaces the weights by \(V1_{\{\pm t\cdot Z>0\}}\) in \(L^1\)
at error \(m^{-1/400+o(1)}\). Use the frame of that proof.
First-degree projection costs \(1/\sqrt r\) on the first error,
and truncating an arbitrary unit projection at \(10d\) suffices
for the second since the weights are bounded by \(m^{1/1000}\).
Now use \(V=2+o(1)\) uniformly.

Choose \(z\) in the direction of this nonzero signed centroid.
Its span is group invariant even when the exceptional labels
interchange. The ordinary simplex span has no invariant line.
Indeed any invariant orthogonal projector there induces on the
zero-sum space a matrix with constant diagonal and constant
off-diagonal, hence is zero or the identity. Thus \(z\) is
independent of the \(X_i\). The disagreement \(E_\gamma F=o(e)\)
required in (6) follows as well. Given \(B\), the \(X_i\) are
independent upper truncated normals with variances at most one
and mean vector of norm \(O(dL/\sqrt k)\), by direct integration.
All unused coordinates retain their law. Consequently
\(t\cdot Z-z\to0\) in conditional second moment by (11), and
\(z\) still has a bounded density. Use the sign approximation
in Theorem 32.6(1) and the closeness of \(E\) to \(B\).

## Ordinary transfers and the strict comparison

Define
\[
 T_i=f_i-1_{E^c,I=i},\qquad
 \Theta=\sum_{j\le k} f_j\min(1,rd(z_I-z_j)),\qquad
 u=E_\gamma w_o\Theta .
\]
Use \(w_o=1/(ksd^2)\) on the bad set below and one elsewhere.
The ordinary good conditions are those of Lu §25.2.1, namely
\(M-\bar X\ge d-C\log L/d\), \(\max_i|X_i-\bar X|\le Cd\),
and \(\prod_i\Phi((d-r(X_i-\bar X))/\sigma)\ge c\).
Also require \(T_r1_D\le sk^{-r/2}\). The bad set is failure of
any condition. Its probability is \(O(k^{-40})\) even if \(C\)
is halved, \(c\) doubled and the last bound halved, by (3), (2)
and Lu (25.5) and the maximum tails. Choose \(C\) sufficiently
large and \(c\) sufficiently small.

We claim
\[
                 \sum_{i\le k} S_r(T_i)=o(su).                   \tag{12}
\]
First \(E_\gamma T_i=0,\ kE_\gamma|T_i|\le O(k^{-\eta''})\)
by transitivity and the ordinary error bound. Moreover
\[
                  E_\gamma T_i (Z-z_i a_i)=0.                    \tag{13}
\]
Indeed the vectors \(b_i'=E_\gamma T_i Z\) sum to zero. In the
complement of the simplex span their projections have Gram
matrix scalar on the zero-sum subspace. If nonzero they are
a common positive multiple of an equivariant simplex frame
\(a_i'\). Varying \(a_i\) to \(a_i\cos t+a_i'\sin t\) gives a
positive derivative in (10), a contradiction. Here subtract
the constant \(E_\gamma\max z_i\) before differentiating.
Within the span the linear map \(a_i\mapsto \operatorname{proj} b_i'\)
is well defined by centering and commutes with the action. Its
skew part generates admissible rotations, so vanishes by the
same differentiation (the derivative is proportional to the
squared Hilbert–Schmidt norm). The symmetric part is scalar by
pair transitivity. This proves (13).

Apply Lu, Lemma 23.3, (23.12) on p. 73, with mass scale \(1/k\) on each
axis \(a_i\), transverse variable \(Y_i=Z-z_i a_i\),
\(v=d(z_i-d)\) and threshold
\(v_0=d(z_0-d)\), where
\(z_0=\max_{j\ne i} a_j\cdot Y_i/(1+1/(k-1))\).
Write
\(D_i=kE_\gamma |T_i|w_o\min(1,r|v-v_0|)\).
Both affected distances in a transfer from \(I\) to \(j\)
are bounded by \(d(z_I-z_j)\), so \(\sum D_i\le2ku\).
The threshold is the maximum of \(k-1\) independent normals
after centering and multiplying by \(\sqrt{(k-1)/k}\).
Its required exponential moments follow from the maximum tails
in Lemma 25.1 and the normal common mean, as in Lemma 25.4 (pp. 98–99).
For the weight condition off the strip \(|v-v_0|\le1\), the
bad mass times \(k\) is \(O(k^{-39})\), and \(\inf w_o=k^{-o(1)}\).
On the strip discard \(|v_0|>\epsilon L\) for small fixed
\(\epsilon>0\), of probability \(O(k^{-c_\epsilon})\).
The remaining fibers have strip mass at least \(k^{-1-2\epsilon}\).
Whenever the stronger good conditions hold somewhere on such a
strip, the original conditions hold throughout. Indeed the sum
of absolute coordinate changes is \(O(1/d)\), the derivatives of
the product factors are \(k^{-1+o(1)}\) there, and the probit
Lipschitz bound changes the mask at its threshold by a factor
\(1+o(1)\). Hence on the strip \(w_o\ge w_*(Y_i)>0\) with all
fixed inverse moments uniformly bounded, taking the smaller weight
only on the discarded or entirely bad fibers.

For clarity, (13) has no cutoff whereas (23.12) uses
\(\chi_R(v)=\exp(-v^2/R^2)\). By (13) subtract one from the
cutoff in the moment. On the strip, (23.15) and Cauchy–Schwarz
bound the squared moment multiplied by \(rk^2\), in any unit
transverse direction \(b\), by
\[
 C D_i E_\gamma\!\left[
 w_*^{-1}e^{-v_0}(b\cdot Y_i)^2
 \sup_{|v-v_0|\le1}|\chi_R(v)-1|^2\right].
\]
The expectation tends uniformly to zero as \(R\to\infty\)
by the moment bounds and truncation. Off the strip let
\(p=kE_\gamma |T_i|1_{\{|v-v_0|>1\}}\le O(k^{-\eta''})\).
By Hölder the squared contribution is at most
\(Cr k^{2/q}p^{2-2/q}=o(rp\inf w_o)\) for sufficiently large
fixed \(q\), and \(rp\inf w_o\le D_i\). Apply (23.12), sum,
then let \(R\to\infty\) to obtain (12).

Finally the ordinary score gap pays at least \(csw_o\Theta\)
except where \(T_r1_D>3/4\). On the good set exchange \(I,j\)
at the second sample. The factor in the difference on a win by
\(I\) is \(1-\exp(-r(X_I-X_j)(X_I'-X_j')/\sigma^2)\).
With the common drift removed, the event \(X_I'\ge d,\ X_j'\le d/2\),
all other coordinates \(\le d\), has probability at least \(cs\)
by Mills' bounds and the product condition, as in Lu (25.14).
Removing \(D\) costs \(o(s)\). Elsewhere when \(T_r1_D\le3/4\),
the noisy leading gap exceeds \(c'/d\) with probability at least
\(7/8\) for a sufficiently small \(c'>0\), uniformly in the
means. Indeed translating the winner up by \(t\) gives probability
at least \(\exp(-t E_\gamma \max X_i/\sigma-t^2/(2\sigma^2))\)
by Jensen. Conditional on the ordered values and noisy sign
coordinate the chance \(I\) wins is at least \(1/k\) by exchange.
Retain \(D^c\) and this gap to obtain the weaker bound with
\(w_o=1/(ksd^2)\). When \(T_r1_D>3/4\), \(h_I<1/4\) and
\(\max h_\pm>3/8\), so any ordinary choice pays a fixed positive
entry loss. Half this loss suffices to cover the ordinary bound.

Thus the linear loss against the reference scores, with the
common exceptional price canceling by balance, is at least
\(c(\nu+\omega+su)\). The quadratic energy of the ordinary
changes is at most \(2\sum S_r(T_i)+2S_r(F_0)\), and that of
the exceptional changes is at most \((S_r(F_0)+S_r(q))/2\).
Equations (4), (6), (12) make the total \(o(\nu+\omega+su)\).
The exact quadratic expansion and unrestricted maximality force
all three costs to vanish. Price levels, sign ties and ordinary
ties have zero measure, proving TE1.

## A sufficient condition without a group

The comparison proves the following more local assertion in the
same moving window \(r\log\log k\to\log 2\). Take any balanced
hard competitor and any ordinary regular simplex frame. Suppose
its signed exceptional centroid lies on an axis perpendicular to
that frame, with sign chosen as in (11). It suffices that

* \(E_\gamma F_0\le e k^{-c_0r}\), \(E_\gamma F=o(e)\),
* each ordinary transfer has mean zero and satisfies (13), and
  \(\max_i k E_\gamma |T_i|=O(k^{-\epsilon})\) for some fixed
  \(\epsilon>0\).

Then the competitor strictly loses to \(P\) unless equal almost
everywhere. Indeed after (13) all the estimates apply without
symmetry of the competitor. No hypothesis separates the three
kinds of ties. To settle unrestricted Question 40.3 at count two
one still needs to obtain these conditions or pay for their failure.
In particular (6) alone gives no cost for moving the sign axis
into the ordinary span or deforming the ordinary Gram matrix.
