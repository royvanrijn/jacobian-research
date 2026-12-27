# One origin measurement for the upper three-cell interval

For an ordinary measurable planar three-cell partition \(A\), let
\(P_i(R)\) be its circular fractions at physical radius \(R\).
Write \(T\) for the centered regular tripod and set
\[
 .9335\le r<1,\quad h=\sqrt{1-r^2},\quad x=R/h,\quad
 d\nu=x e^{-x^2/2}dx,\quad z(x)=P(hx)-\mathbf1/3 .
\]
Define the score deviation and the weighted width energy by
\[
 \eta=(T_r1_A)(0)-\mathbf1/3=\int z\,d\nu,\qquad
 J=\int x|z|^2d\nu .
\]
Here \(T_r\) denotes Gaussian conditional expectation.

**Comparison.** Suppose
\[
 \begin{array}{ll}
 P_i(R)\ge1/6 & h\le R<10.4,\\
 P_i(R)\ge1/5 & 10.4\le R<16
 \end{array}
 \quad\text{for all labels almost everywhere},\qquad
 |\eta|\le .2\sqrt{rJ}.                                      \tag{1}
\]
Then \(S_r(A)<S_r(T)\) unless \(A\) is a regular tripod up to
symmetries and null sets. The disk \(R<h\) and tail \(R\ge16\)
are free of pointwise conditions. All radii enter the score.
No angular order, connectedness, junction hypothesis or global
balance is needed.

This replaces the equal-thirds annulus in the
[annulus test](THREE_CELL_ANNULAR_WIDTH.md) by one vector
measurement and allows a larger free disk. Neither test entails
the other. The [earlier score comparison](THREE_CELL_AP4_CENTER_PRESSURE.md)
uses balance and no width floor on \([.892,.928]\).
Here the estimate is uniform up to the open endpoint \(1\).
The remaining width and score conditions are substantial.

## OWC1. A common inequality with the actual angular loss

Use \(y=S/h,\ a=rxy,\ d\mu=R e^{-R^2/2}dR\),
\(d\omega=h^2 I_0(a)d\nu(x)d\nu(y)\). Use \(F,B,H,N\)
and the angular correction \(\mathcal A\) from
[AWC1 (1) and (3)](THREE_CELL_ANNULAR_WIDTH.md).
In particular, writing \(v=z(x),w=z(y)\),
\[
  2I_0(a)(H-N)=\sum_i[B(v_i+w_i)-F(v_i-w_i)],\quad
  S_r(A)-S_r(T)\le\iint(H-N)d\omega-\mathcal A .
\]
This is circular rearrangement separately for each label followed
by retention of the first harmonic [GAC2](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md).
[Heilman, Appendix A, Corollary A.3](https://arxiv.org/pdf/2608.00333v1)
treats the centered arcs for prescribed fractions. Its use here
requires no extension of Theorem A.1 beyond its stated \(r\le2/5\).

Use \(p(R)=(.2-\min_i P_i(R))_+\) and define
\[
 C=\int_{10.4\le R<16}p^2d\mu,\qquad E=\int_{R\ge16}p^2d\mu/x,
 \qquad D=\int_{h\le R<16}(1/6-\min_i P_i(R))_+\,d\mu .
\]
For **every** \(A\) we have
\[
 S_r(A)-S_r(T)
 \le h^2\big(|\eta|^2-.04rJ\big)-\mathcal A-6E+3.3C+48D .      \tag{2}
\]
The bound is strict when \(J>0\). One may replace \(48D\)
by the integrated positive residual in OWC3. For \(J=0\),
equality of stability forces equality in the first harmonic
comparison, hence coincident arc centers for each label across
almost every pair and a single tripod. This proves (1) from (2).

**Quadratic comparison.** Call a radius inner for \(x<1\), outer
otherwise. The pair type \(j=0,1,2\) counts outer endpoints.
Write \(\langle\cdot\rangle\) for averaging \(u\in[0,1]\)
with density \(2(1-u)\), and let
\(R_a(b)=\langle e^{a\cos\pi(2/3+bu)}\rangle\).
Set \(M_j=e^{c_j a}\) with \(c=(.4,.54,.68)\) and
\[
 \begin{split}
 3P_0^*&=2R_a(-2/3)+R_a(1/3),\\
 3P_1^*&=2R_a(-1/2)+
       \langle e^{a\max(-1/2,\cos\pi(2/3+u))}\rangle,\\
 3P_2^*&=2R_a(-1/3)+e^{-a/2},\\
 Q&=(P_j^*|v+w|^2-M_j|v-w|^2)/(4I_0(a)).
 \end{split}                                                 \tag{3}
\]
Then \(H-N\le Q\) whenever each outer endpoint has all
fractions at least \(1/6\). For \(H\) in type zero use the
[sharp positive envelope SP2](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md).
For types one and two, a negative displacement of a fraction sum
from \(2/3\) has magnitude at most \(1/2,1/3\), respectively.
The largest positive displacements are \(1,2/3\). On the
positive side the cosine is bounded by the maximum at the
two ends of the possible interpolation interval. The resulting
positive-side bounds in (3) are at most the negative-side ones.
For the mixed type use \(4/3-u\ge2/3-u/2\) for \(u\le1\)
when reflecting the upper end about 1. Negative displacements
carry at most two thirds of the squared norm by the zero sum
of the three coordinates. This gives (3) for \(H\).
For \(N\) the largest absolute differences are \(1,5/6,1/2\).
Jensen gives the claimed bounds because the decreasing mean
cosine \(2(1-\cos\pi d)/(\pi d)^2\) exceeds \(c_j\)
at the corresponding difference limit \(d\).

## OWC2. Removing the constant feature before estimating the rows

Integrate the model \(Q\) on **all** pairs, even where an error
will be paid in OWC3. Put \(m=M_j-1,\ b=P_j^*-1\).
The constant just removed integrates to \(h^2|\eta|^2\).
Also \(m+b\ge0\), by convexity in \(a\), value zero at zero
and positive derivative there, checked below. For
\[
 \lambda=.03,\qquad k_0=1.15,\quad k_1=1,\qquad
 f(x)=k_{1_{x\ge1}}(1+\lambda x^2)
\]
define
\[
 L(x)=\int [m-b-(m+b)f(y)/f(x)]d\nu(y).
\]
Expanding the squares gives the exact identity
\[
 \begin{split}
 h^{-2}\iint Q\,d\omega={}&|\eta|^2-\tfrac12\int L(x)|z|^2d\nu\\
 &-\tfrac14\iint(m+b)f(x)f(y)
 \left|v/f(x)-w/f(y)\right|^2d\nu(x)d\nu(y).
 \end{split}                                                 \tag{4}
\]
In particular the last loss can also be retained in (2) with
factor \(h^2\). All expansions are integrable by \(r<1\).

We claim \(L(x)>.08rx\) for \(x>0\). Put \(t=rx\) and
\(i=1_{x\ge1}\). For this fixed type use \(k_i(1+\lambda t^2)\)
in the denominator in place of \(f(x)\). This can only decrease
the row, since \(m+b\ge0\). Let \(A_n,B_n\) denote the
coefficients of \(t^n\) in the integrals of \(m-b,(m+b)f(y)\)
respectively, \(n\ge1\). Take all nonpositive indices to be zero.
It suffices to show
\[
 \sum_{n\ge1}\big[k_i(A_n+\lambda A_{n-2})-B_n\big]t^{n-1}
       > .08k_i(1+\lambda t^2) .                             \tag{5}
\]
For \(i=0\) test \(0\le t\le1\), for \(i=1\) test all \(t\ge0\).

Here are details of the uniform verification. Let
\(U_n=\int y^nd\nu,\ V_n=\int_0^1 y^nd\nu\),
\(p_{j,n}=n![a^n]P_j^*\). In \(n!A_n\) the two contributions
are \((c_j^n-p_{j,n})\) times \(V_n,U_n-V_n\), for \(j=i,i+1\)
in that order. In \(n!B_n\) use the plus sign and the moments
of \(f(y)d\nu\) instead. The full moments satisfy
\(U_n=nU_{n-2}\), the truncated ones satisfy
\(V_n=nV_{n-2}-e^{-1/2}\) for \(n\ge2\).
Compute \(p_{j,n}\) by replacing each exponential with its
cosine base raised to \(n\). Expand cosine powers into harmonics
and use
\[
 \langle\cos(A+Bu)\rangle
  =2[(\cos A-\cos(A+B))/B^2-\sin A/B]
\]
for \(B\ne0\). In the maximum in (3), the last third of the
interval has weight \(1/9\) and rescales to the same density.

* In the inner case each absolute coefficient on the left of
  (5) for \(n\ge31\) is at most
  \(k_0[4+2\lambda(n+2)+2\lambda(n-1)]U_n/n!\).
  The ratio two steps apart is below \(1/2\) by the recurrence.
  Twice the first two bounds sum to less than \(10^{-12}\).
* In the outer case first pretend every \(y\) has outer type.
  In units \(U_n/n!\), the left coefficient is then at least
  \[
  \lambda(n-1)(c^{n-2}-2^{2-n})-\lambda(n+2)c^n
     -(2+\lambda(n+2))2^{-n},\qquad c=.68 ,
  \]
  since \(|p_{2,n}|\le2^{-n}\). Replacing the inner integrals
  costs at most
  \([10+4\lambda(n+2)+4\lambda n(n-1)]/U_n\)
  in these units by \(V_n\le1\) and the triangle inequality.
  Divide by \(\lambda n c^{n-2}\). For \(n\ge31\) the main
  term exceeds \(.4\), the two losses together from powers of
  \(1/2\) are below \(.01\), and the replacement costs below
  \(.01\). Check at 31 and use monotonicity. For the last
  bound \(U_{n+1}/U_n\ge\sqrt n\) by log convexity of the
  Rayleigh moments and the recurrence. The numerator grows
  at most by \((1+1/n)^2\).

The [directed checker](check_three_cell_origin_width.py)
computes through \(n=30\). For the inner row subtract the tail
bound and evaluate by interval Horner on intervals of length
\(1/1024\). For the outer row the coefficients for \(7\le n\le30\)
are positive. Keep through \(n=15\), use the same subdivision
on \([0,8]\), and verify positivity of every coefficient after
shifting the polynomial by 8. This proves (5) without a cutoff
on the exterior radii.

## OWC3. Paying only for deviations from the model

Let \(\mathcal F\) consist of comparable pairs with
\(\max(R,S)\ge16,\ \min(R,S)\ge.65\max(R,S)\). Let
\(\mathcal L\) be the remaining pairs with an endpoint at
physical radius at least 16 having a fraction below \(1/6\).
On the complement of both sets use the integrated residual
\[
 \mathcal R=\iint_{(\mathcal F\cup\mathcal L)^c}
                     (H-N-Q)_+\,d\omega .
\]
This is at most \(48D\). Indeed, at each deficient outer
endpoint below 16 transfer mass to raise the low fractions
to \(1/6\), costing at most four times the maximal shortfall
in \(\ell^1\). On the corrected pair apply (3).
The aligned probability \(H-N\) relative to the tripod is
1-Lipschitz in the fractions in \(\ell^1\) at either endpoint
by nesting the arcs. For types one and two, \(P_j^*,M_j\)
are at most \(4I_0(a)\). Indeed \(e^{.68a}\le4I_0(a)\)
by restricting the angular average to \(|\theta|\le\pi/4\).
This covers both negative-cost factors and \(P_2^*\).
For \(P_1^*\), both terms are bounded by \(R_a(-1/2)\).
Under \(s=2/3-u/2\) the triangular average has density at
most 4 on a subinterval of \([0,1]\), so it costs at most
\(4\int_0^1 e^{a\cos\pi s}ds=4I_0(a)\).
Since the sum and
difference displacements have absolute coordinates at most
\(4/3,1\), the derivative of \(Q\) is bounded by \(14/3\).
Thus the combined cost is below six times the change in
\(\ell^1\) per endpoint. Use both marginals of \(\omega\).
These corrections are solely a bound on the pair residual.
The score and (4) always use the original partition.

On \(\mathcal F\), \(a>1100\), and we have
\[
 .10N\ge M_2|v-w|^2/(4I_0(a)).
\]
Indeed the [CWF1 negative bound](THREE_CELL_CLIPPED_WIDTH_FLOW.md)
gives the Taylor factor before normalization at least
\(.58 e^a\min(1,1/(\sqrt a|v-w|))\), and \(|v-w|\le2\).
Consequently \(H-N-Q\) is bounded above by \(-.90N\)
plus \(H\) only on pairs having an endpoint below the \(1/6\)
floor. When both meet the floor use the positive part of (3)
for \(H\). On \(\mathcal L\), use \(H\le1\) and
\(-Q\le 2\) by \(|v-w|^2\le2\) and the sector bound above.
Both orders together cost at most \(.001 E\), since for
\(x\ge16/.36\) we have
\(8x e^{-(.27x)^2/2}<.001/900\), the conditional displacement
tail is at most \(e^{-(.27x)^2/2}\), and \(p\ge1/30\) at
the deficient endpoint. Hence the
[AWC3–AWC4 drift proof](THREE_CELL_ANNULAR_WIDTH.md#awc3-arbitrary-far-widths)
applies with the same \(.001E\) allowance, giving a total
at most \(3.3C-6E\) on \(\mathcal F\cup\mathcal L\).
This proves (2) by (4)–(5).

## OWC4. What a competitive profile must do

Under the two floors in (1), a competitive nontripod has
\(J>0\) and must satisfy
\[
 |\eta|^2>.04rJ+(\mathcal A+6E)/h^2 .
\]
In particular at **any** adjusted triple tie \(q\) with
centered price vector \(\beta\), the
[displacement inequality JP2](THREE_CELL_JUNCTION_PRESSURE_RADIAL_MODE.md)
gives
\[
 |\beta|+\frac{r|q|}{\sqrt\pi h}
     >\sqrt{.04rJ+(\mathcal A+6E)/h^2}.
\]
This conclusion does not presume existence of a tie.

For an example outside the equal-annulus test, split \(0<x<1\)
into three equal \(\nu\)-mass rings of pure labels and use three
cyclic permutations of \((1/2,1/4,1/4)\) on equal \(\nu\)-mass
pieces of \(x\ge1\). Then \(\eta=0\). One may even make this
example balanced by dividing each region into thirds for both
\(\nu\) and the physical marginal simultaneously. In its
conditional \(\nu\)-quantile coordinate take a moving interval
of length \(1/3\). Its physical mass varies continuously from
at most a third to at least a third since the density ratio is
increasing. Repeat with half of the remaining mass in the
remaining quantile coordinate. Conversely a pure disk \(x<.1\)
with equal thirds elsewhere meets the annular test but has
\(|\eta|^2/J>.07\) by direct integration.

The [local aligned obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
explains why the score remains. For its singular direction
\(g(t)=t^{-1/2}-\sqrt\pi\), \(t=R^2/2\), the origin average is
\(\sqrt\pi(1/h-1)\). The bounded mean-centered truncations
converge to this average. For the actual positive aligned tests
there, at \(r\ge.9622\) take sufficiently small amplitudes to
meet both floors. The proof before subtracting \(\mathcal A\)
applies to the aligned gain itself and forces
\(|\eta|^2>.04rJ\). Thus the score test cannot be deleted from
an argument using only that relaxation. The actual angular
loss, the last square in (4), and the surplus in the row
estimate are available together. A proof for general maximizers
still needs to control the score and exterior shortfalls.

Run both python-flint scripts with assertions enabled,
[the row checks](check_three_cell_origin_width.py) and
[the drift checks](check_three_cell_annular_width.py).
These are internal computational checks.

## OWC5. Cancelling the prices with up to three moving centers

There is freedom to move the measurement even though the original
constraint is centered. Let \(A\) now be an actual balanced planar
maximizer and define
\[
 a_q(u)=1_A(q+u),\qquad m(q)=\int a_q\,d\gamma_2-\mathbf1/3 .
\]
Apply (2) to \(a_q\), calling its right side \(B(q)\), with
\(\mathcal R\) in place of \(48D\) if desired. In particular
\(\eta(q)=\mathbb E[1_A(q+hZ)]-\mathbf1/3\), where \(Z\)
is standard Gaussian. This differs from \(m(q)\), which uses
unit scale. Let
\[
 K(q)=\sum_{j\ge0}|m(r^jq)-m(r^{j+1}q)|^2 .
\]
Then for **every** finite family with weights \(\alpha_l\ge0\),
\(\sum_l\alpha_l=1,\ \sum_l\alpha_l m(q_l)=0\),
\[
  S_r(A)-S_r(T)
       \le\sum_l\alpha_l [B(q_l)-K(q_l)].                    \tag{6}
\]
The bound is strict for a nontripod. In particular it suffices
to find one such combination of nonpositive average cost for a
hypothetical nontripod maximizer. There is no need to test more
than three centers in a combination. No triple tie or prescribed
price is required.

Indeed for the centered winning prices \(\beta\),
[TD1–TD3](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md)
give
\[
 S_r(a_q)-S_r(A)\ge 2\beta\cdot m(q)+K(q).
\]
Sum TD1 down the contraction orbit and use continuity. The sum
converges by the Gaussian derivative bound, and one may use
any partial sum or the full nonnegative Mehler costs of TD1
in (6). For \(q\ne0\), \(m(q)\ne0\) by uniqueness of the
balancing translation, hence \(J(q)>0\) and \(K(q)>0\).
For \(q=0\) with \(J=0\), maximality and the equality case
already give a tripod. Thus (2) is strict at every center for
a nontripod. Average to cancel the price. Minimizing the right
side over the weights of any given finite family is a linear
program with at most three independent equality constraints.
An extreme optimum has at most three positive weights.

In fact on **any** centered circle of translation vectors of
positive radius one can select two centers with opposite mass
directions, by the surjectivity in TD5. Their weights are
proportional to the other center's mass deviation norm.
If a whole circle satisfies (1) about its moving centers, or
if the successful centers on any set surround zero in mass
space, the original maximizer is excluded. More precisely,
for a nontripod maximizer all the vectors \(m(q)\) at centers
where \(B(q)\le K(q)\) must lie in the same open half-plane
\(\beta\cdot m(q)<0\). For zero prices even one such center
is impossible. This is a joint restriction across centers.
Surjectivity alone supplies no bound on the costs at the
selected centers.

One can also use an explicit local lower bound for \(K\).
Let \(\sigma\) be the smaller singular value of the
three-by-two Gaussian centroid matrix \(Dm(0)\). For
a unit direction \(e\),
\[
 |\partial_e^2m(q)|
  =|\mathbb E[((e\cdot Z)^2-1)1_A(q+Z)]|\le\sqrt2
\]
by Cauchy–Schwarz. Integrating along the ray through \(q\)
and summing the geometric series gives
\[
 K(q)\ge \frac{1-r}{1+r}|q|^2
                 (\sigma-\sqrt2|q|)_+^2 .
\]
This debit is available in addition to the angular loss
and the last square of (4). What remains is to show that the
weighted costs in (6) can be made nonpositive for a putative
counterexample, or to bound its angular loss by another method.
