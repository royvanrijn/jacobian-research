# Positive radial pair calibration and exactly balanced conditional competitors

Let \(f=1_A\) be an ordinary balanced planar three-partition, and let \(t=1_T\) be any labeled centered regular simplex. Write \(S_r(f)=\sum_i\langle f_i,T_rf_i\rangle\) and \(G(X,Y)=f(X)\cdot f(Y)\) under the \(r\)-correlated Gaussian pair. At an actual maximizing partition the polynomial in (DC6) is the geometric dilation energy \(\mathcal A_b\). The identity below isolates a nonnegative pair square with large coefficient and calibrates it exactly at \(T\) using angular label tests. An independent conditional radial competitor provides an exact mass-preserving finite test. Neither argument establishes an unconditional interval.

## A completed square for the mixed dilation probe

Set \(a=|X|^2,\ b=|Y|^2,\ c=X\cdot Y,\ d=1-r^2\), and define
\[
 Q(X,Y)=(a-c)^2+(b-c)^2,\quad
 J_r(f)=\mathbb E_r[G(a+b)c],\quad P_r(f)=\mathbb E_r[GQ].
\]
The volume polynomial in (DC6) is exactly
\[
 \frac{2r^2}{d}(a+b)-\frac{3r}{d}c
       +\frac{r}{2(1+r)^2}(a+b)c-\frac{r^2}{2d^2}Q.              \tag{CPQ1}
\]
Indeed \(U=(a+b+2c)/(2(1+r))\), \(V=(a+b-2c)/(2(1-r))\), and \(C^2=(a-b)^2/(4d)\) in (DC6). Expanding the quadratic terms gives
\[
 -\frac{r^2}{2d^2}(a^2+b^2+2c^2)
                  +\frac{r(1+r^2)}{2d^2}(a+b)c.
\]
Completing the square leaves (CPQ1). In particular the large quartic part is a nonnegative pair square with negative coefficient.

For an actual maximizer write \(\Lambda=2\beta\cdot d_{\rm flux}\), where the centered stationary prices are \(\beta\) and \((d_{\rm flux})_i=\int (2-|x|^2)f_i\,d\gamma_2\). The fixed-candidate identities in the one-score version of (DP3) imply
\[
 \mathcal A_b
 =\frac{2r^2}{d} S_r(f)+r(4r^2-3)S'_r(f)
  -\frac{r^2(2r^2-1)}{d}\Lambda
  +\frac{r}{2(1+r)^2}J_r(f)-\frac{r^2}{2d^2}P_r(f).              \tag{CPQ2}
\]
To check the substitution, put \(\mathcal W_r=\mathbb E_r[G(a+b)]\) and \(C_r=\mathbb E_r[G c]\). Then \(\mathcal W_r-2r C_r=d(4S_r-\Lambda)\), and \(\mathcal W_r=4S_r+2rd S'_r-(1+r^2)\Lambda\). Insert these into the first two terms of (CPQ1). At a right contact in \([.90,.91]\), \(r(4r^2-3)>0\) and \(S'_r(f)\le S'_r(t)\). Subtracting the conical reference identity yields
\[
 \mathcal A_b
 \le-\frac{r^2(2r^2-1)}{d}\Lambda
  +\frac{r}{2(1+r)^2}\bigl(J_r(f)-J_r(t)\bigr)
  -\frac{r^2}{2d^2}\bigl(P_r(f)-P_r(t)\bigr).                    \tag{CPQ3}
\]
Thus the only mixed unsigned endpoint moment left in this expression has coefficient \(r/[2(1+r)^2]\). [Dilation probe and entry (DC6)](THREE_CELL_DILATION_CONICAL_ENTRY.md#volume-probe-for-the-dilation-cap) · [Mixed probe (DP3)–(DP5)](THREE_CELL_DILATION_PAIR_MOMENT_OBSTRUCTION.md#an-exact-mixed-probe-for-actual-assignments)

There is also a fixed-assignment derivative form for the isotropic part \(I_r\) of (DP3). For any fixed \(f\), define \(B(q)=\partial_\lambda S_q(\lambda A)|_{\lambda=1}\). Direct differentiation of the joint density gives
\[
 \mathcal W_q=4 S_q+2q(1-q^2)S'_q-(1+q^2)B(q).
\]
Since the polynomial for \(I_q\) is \((qs/2)\partial_q\log M_q-s+(s-2q c)/(1-q^2)\), with \(s=a+b\), one has \(I_q=(q/2)\mathcal W'_q-\mathcal W_q+4S_q-B(q)\). Differentiating the first displayed identity gives
\[
 I_r=(1-r^2)(rS'_r+r^2S''_r)-\frac{r(1+r^2)}2\,B'(r).           \tag{CPQ4}
\]
All derivatives here keep \(A\) fixed. No differentiable family of maximizers is assumed.

## A sharp angular calibration of the positive square

Let \(c_i\) be the unit bisectors of \(T\), and put \(w_i(x)=2c_i\cdot x/|x|\) away from zero. Let \(Q_r\) be the symmetric integral operator with kernel \(Q(x,y)M_r(x,y)\) against Gaussian measure. The scores \(V_i=Q_r f_i\) are nonnegative. At each point of \(T_i\), \(w_i\ge1\) and \(w_j\le1\) for \(j\ne i\). Thus \((1-w_i)(f_i-t_i)\ge0\) for each label almost everywhere, giving
\[
 \begin{split}
 P_r(f)&=\sum_i\left[
       \langle t_i,V_i\rangle+\langle w_i(f_i-t_i),V_i\rangle
                   +\langle (1-w_i)(f_i-t_i),V_i\rangle\right]\\
       &\ge\sum_i
       \big[\langle t_i,V_i\rangle+\langle w_i(f_i-t_i),V_i\rangle\big].
 \end{split}                                                    \tag{CPQ5}
\]
This calibration is exact at \(T\). The dropped regret is positive for any ordinary partition differing from \(T\) in positive mass: at a transferred point in the interior of a reference sector the relevant factor \(1-w_i\) or its negative is strictly positive, and \(V_i>0\) almost everywhere for nonnull labels. Indeed \(Q(x,y)\) is a nonzero polynomial in \(y\) for every fixed \(x\), so it vanishes on a Lebesgue null set. The right side in (CPQ5) is a known reference-score test plus a weighted actual pair feature. The radial score weighting is bounded on each angular panel, and all pair terms can share the same label assignment. Inserting (CPQ5) into (CPQ3) gives an explicit upper probe with no loss at the simplex. An upper bound of that probe over the remaining realizable moment region is still needed.

A similar sharp lower bound for the original hidden square \(\mathbb E_r[G(a-b)^2]\) follows from the latent conditional representation. Use \(X=\sqrt r Z+\sqrt{1-r}W\) and \(Y=\sqrt r Z+\sqrt{1-r}W'\) for independent Gaussian \(Z,W,W'\), distinct from the midpoint-displacement variables used in (DC6). For each \(z\) put \(v_i=\mathbb E[f_i(X)\mid Z=z]\), \(u_i=\mathbb E[a f_i(X)\mid Z=z]\), and \(s_i=\mathbb E[a^2 f_i(X)\mid Z=z]\). Then
\[
 \mathbb E_r[G(a-b)^2]=2\int \sum_i(v_i s_i-u_i^2)\,d\gamma_2(z).
\]
The first-moment probe is a conditional score jet,
\[
 u_i=(r|z|^2+2(1-r))v_i
       +2(1-r)z\cdot\nabla v_i+\frac{(1-r)^2}{r}\Delta v_i.
\]
These follow by conditional independence and Gaussian differentiation. Write \(b_i=\mathbb E[a^2(c_i\cdot X/|X|)f_i(X)\mid Z]\), with reference analogues \(s_i^T,b_i^T\). Applying the same sign as in (CPQ5) gives
\[
 \mathbb E_r[G(a-b)^2]\ge
 2\int\sum_i \big[v_i(s_i^T+2b_i-2b_i^T)-u_i^2\big]\,d\gamma_2(z). \tag{CPQ6}
\]
Again this is exact at \(T\).

A radial-only relaxation keeps \(v_i,u_i\) and minimizes \(\sum_i v_i s_i\) over conditional radial label allocations \(p(a)\in\Delta_3\) for the noncentral Gaussian radial law \(\nu_z\). Its exact finite-price lower bound is
\[
 \sum_i(\lambda_i v_i+\eta_i u_i)
       +\int \min_i(v_i a^2-\lambda_i-\eta_i a)\,d\nu_z(a).
\]
This lower bound follows directly from the pointwise minimum. Integration uses the upper or lower envelope of three quadratics in one variable. The relaxation fails sharpness at the simplex for generic \(z\), even with unrestricted prices. Two posterior label masses differ there, and both reference conditional radial label densities are positive on a compact interval away from zero. Transfer a small multiple of \(a^2\) minus its orthogonal projection onto \(\{1,a\}\) between those two labels on that interval. This keeps both masses and first radial moments, and strictly reduces the weighted second moment by one sign choice. A diagnostic quadrature at \(r=.905\) also found substantial slack in this radial-only bound: on the successful latent nodes the hidden square was about .5965 at the reference and the relaxed lower value about .5190. About .197 of the latent quadrature weight was omitted because the numerical LP was unresolved at extremely small conditional label masses. This numerical experiment has no role in the sharp bound (CPQ6).

## Exactly balanced conditional radial permutations

Fix \(0<\kappa<1\). On independent standard planar \(Z,W\) set \(X=\sqrt\kappa Z+\sqrt{1-\kappa}W\). Conditional on \(Z=z\) and \(e_\theta=X/|X|\), the radius \(s=|X|>0\) has density proportional to
\[
                s\exp\left(-\frac{s^2-2\sqrt\kappa s z\cdot e_\theta}
                                    {2(1-\kappa)}\right).
\]
Its CDF \(U_{z,\theta}(s)\) is strictly increasing with range \((0,1)\). For any measurable family of Lebesgue-measure-preserving bijections \(\pi_{z,\theta}\) of \((0,1)\), put
\[
  X'=U_{z,\theta}^{-1}\big(\pi_{z,\theta}(U_{z,\theta}(|X|))\big)e_\theta,\qquad
  W'=(X'-\sqrt\kappa Z)/\sqrt{1-\kappa}.
\]
Thus \((Z,W)\mapsto(Z,W')\) preserves the product Gaussian measure and \(f^\pi(Z,W)=f(X')\) is an exactly balanced ordinary partition in four dimensions. It has the same conditional label quotas at each \((Z,\theta)\), and any conical \(f\) is fixed pointwise. One concrete family exchanges two equal-probability intervals of posterior radial quantile, on selected measurable ranges of \(z,\theta\).

At a simplex-optimal anchor \(q\), dimension reduction gives \(S_q^{(4)}(f^\pi)\le S_q^{(2)}(T)\). The positive Hermite expansion then gives the finite convex inequality
\[
         \sum_{n=1}^N q^n W_n^{(4)}(f^\pi)
                                     \le S_q^{(2)}(T)-1/3.       \tag{CPQ7}
\]
For a fixed transformation, each projected coefficient is a linear probe of the same original assignment \(f\), by changing variables using the inverse transformation and then conditioning on \(X\). These probes include dependence on the auxiliary coordinates. Averaging over the auxiliary coordinates first still gives a balanced fractional assignment, with no larger \(q\)-stability than the four-dimensional competitor by orthogonal projection.

There is an exact positive comparison using just two local swaps. For a fixed \((z,\theta)\), take equal conditional-mass radial subsets \(E_i\subset A_i\) and \(E_j\subset A_j\) in the corresponding ray. They can be matched by conditional quantile increasing maps, giving a concrete permutation in the preceding family. Put \(U_q^{ij}=T_q(f_i-f_j)\), and let
\[
 L_{z,\theta}=\int_{E_j} U_q^{ij}(s e_\theta)\,d\nu_{z,\theta}(s)
               -\int_{E_i} U_q^{ij}(s e_\theta)\,d\nu_{z,\theta}(s).
\]
Write \(\Delta f=f^\pi-f(X)\) in four dimensions. Then the exact quadratic expansion gives
\[
 S_q(T)-S_q(f)\ge
        2\,\mathbb E_{Z,\theta} L_{Z,\theta}
                    +\|T_{\sqrt q}^{(4)}\Delta f\|_2^2.         \tag{CPQ8}
\]
Indeed \(T_q^{(4)}f(X)= (T_q^{(2)}f)(X)\) because \(X\) is an orthogonal Gaussian projection. The linear part is the conditional score integral shown. Thus a reversal of the two label scores on different radial regions provides a positive candidate-specific witness, with the same actual assignment determining both the swapped slices and the score. More generally one may maximize the linear improvement by keeping the three conditional quotas and solving a two-price assignment problem on the ray. Replacing the quadratic term by any finite Hermite head preserves the inequality.

The competitor conditions require an anchor and a proposed transformation or measurable swapped slices. They do not by themselves prove radial score reversal for an arbitrary nonsimplex maximizer. The unresolved comparison is to derive sufficient positive gain, or sufficiently strong bounds in (CPQ3)–(CPQ5), across every remaining right-contact configuration.
