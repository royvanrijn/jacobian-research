# Negative voting for log alphabet size at least 160

**Theorem.** For \(k\ge\lceil e^{160}\rceil\), every finite
\(d\ge k-1\), every \(0<r\le1/(k-1)\), and every measurable
\(f:\mathbb R^d\to\Delta_k\) with unrestricted masses,
\[
 S_{-r}(f)\ge S_{-r}(1_{T_k}).                              \tag{RC1}
\]
Equality holds exactly on the regular simplex orbit up to null sets.
The [low-influence conclusion (VG2)](NEGATIVE_VOTING_INTERVAL.md#discrete-low-influence-voting)
has the same reduced cutoff.

This proof reuses the arguments, with new constants, in the
[covariance estimate](NEGATIVE_VOTING_COVARIANCE.md) (VC),
[local comparison](NEGATIVE_VOTING_LOCAL_CONSTANTS.md) (LC) and
[explicit localization](NEGATIVE_VOTING_EXPLICIT_CUTOFF.md) (EC).
We give the changes below. In particular we do not apply the conclusions
of those numerical lemmas below their stated ranges. The main savings
are a lower tie window in the price integral, a smaller dilation in
the Hessian tail and direct comparison of the two radii.

Use \(L=\log k\ge160,\ n=k-1,\ z=\Phi^{-1}(1-1/k)\), and
\(\delta=\|p-\mathbf1/k\|_2\). The normal bounds
\(L\le z^2\le2L,\ z/k\le\phi(z)\le2z/k\) and
\(z-2/z\le\mathbb E M_k\le z+1/z\) from EC hold already for
\(L\ge20\). Pick a minimizer by the
[fixed-dimensional compactness proof](NEGATIVE_VOTING_MINIMIZERS.md).
The preliminary estimates through (EC2) require only \(L\ge20\).
In particular its normalized centroid Gram matrix \(Q\) has
\(Q_{ii}\le2000/k\) and the mass error satisfies
\(\max_i|kp_i-1|\le4096rL<e^{-20}\).

## Prescribed masses

In (VC1) take \(B_0=2000,\ \epsilon=e^{-20}\) and
\[
 c=e^{-75},\qquad C=e^{133}.                              \tag{RC2}
\]
Here \(H=Q-Q_*\), \(Q_*=(I-\mathbf1\mathbf1^T/k)/n\) and
\(A=\|\operatorname{diag}H\|^2+\|H\|_F^2/k\).
We need \(C_p(Q)^2\le F_k+CL^2\delta^2-cA\).

Take \(a=e^{-44}\) and \(0\le t\le a/z^2\) in (VC2). The
Schur estimates in the first part of the proof of (VC9) remain
valid. The entrywise error is at most \(2001t\), a conditioning
block of order at most two differs from identity by at most
\(4002t\) in operator norm, and its inverse differs by at most
\(10^4t\). Hence errors in conditional variances and standardized
correlations are at most \(10^5t\), and conditional means cost at
most \(10^5t\) times the largest absolute fixed score.

For \(|\lambda_i|\le1/z\) integrate (VC3) at heights in
\([z+2/z,z+3/z]\). The fixed scores are between \(z+1/z\) and
\(z+4/z\). The bivariate density is at least
\(e^{-8.2}\phi(z)^2\), since \((z+4/z)^2-z^2\le8.1\)
and the determinant and inverse errors in the log density cost
less than \(0.1\). The other standardized thresholds exceed
\(z+0.9/z\), with total failure probability at most \(e^{-0.9}\)
by the Gaussian tail ratio. This gives
\[
 \widehat w_{ij}\ge c_0 z/k^2,\qquad c_0=e^{-9},
\]
since \(e^{-8.2}(1-e^{-0.9})>e^{-9}\).

For zero-price winning probabilities use \(\eta=e^{-12}\) in
(VC5). On the upper side the equicorrelated comparison in (VC9)
with \(\theta=10^5t\) gives \(c_t\ge1-10^7t\). For
\(0\le M_{k-1}\le2z\) the hazard bound \(2(1+y)\) changes the
tail by a factor at most \(e^{10^9 a}\le1+e^{-22}\). The four
exterior terms
\[
 2^{1-k},\quad e^{-1.9z^2},\quad
 \exp(-e^{3z^2/8}/2),\quad \exp(-z^2/(16\theta))
\]
are each below \(e^{-30}/k\), with the last zero at \(t=0\).
Use \(\mathbb E(1-\Phi(M_{k-1}))=1/k\).

On the lower side integrate over \(v=k(1-\Phi(x))\in[e^{-20},20]\).
The hazard lower bound \(y\) on the positive half-line gives
\(z-4/z\le x\le z+20/z\), since \(4-8/z^2>\log20\).
The conditional standardized thresholds lie in
\([z-4.1/z,z+21/z]\). The bivariate densities used in the
interpolation to independence are at most \(e^9\phi(z)^2\)
by the same inverse and determinant estimate. Their total error
is at most \(2\cdot10^5 e^9 a\), using at most \(k^2/2\) pairs.
For each conditional threshold the relative tail factor lies in
\([e^{-10^7a},e^{10^7a}]\) by the hazard bound and threshold
error \(10^5t|x|\). So does the marginal density ratio for the
fixed coordinate. The absolute product error is at most
\(10^{10}a\) by telescoping. Replacing \((1-v/k)^{k-1}\)
by \(e^{-v}\) costs at most \(3\cdot10^4/k\) by Taylor expansion.
Multiplying the total integrand error by 20 and adding the two
omitted tails costs at most
\[
 20(2\cdot10^5 e^9a+10^{10}a+3\cdot10^4/k+2\cdot10^7a)
       +2e^{-20}<e^{-12}.
\]
Thus the balancing-box argument following (VC5) applies since
\(\epsilon+\eta<c_0\).

In (VC6) use the unchanged fixed-mass perimeter comparison in
dimension \(k-1\) for \(k\) cells, including the continuity limit
at a possibly singular terminal covariance. For the length
derivatives \(d_{ij}=H_{ii}+H_{jj}-2H_{ij}\), (VC7) uses
\(\sum d_e^2\ge k A\) and \(k(k-1)/2\ge k^2/4\) edges.
The weights are at least \(\sqrt n c_0 z/k^2\), and
\((\ell_e(t)-\ell_f(t))^2\ge kt^2(d_e-d_f)^2/32000\)
by the diagonal bound. With the prefactor \(2/n\), integration
through \(a/z^2\) gives at least
\[
 (a c_0^2/64000) A > 2e^{-75}A .
\]

For the initial slope put \(I_j=\int\phi^j\Phi^{k-j}\).
Integration by parts gives
\[
 I_2=\frac{\mathbb EM_k}{k(k-1)}\le 2z/k^2,\qquad
 I_3=\frac{2}{k-2}\int y\phi(y)^2\Phi(y)^{k-2}\,dy
       \le10z^2/k^3 .
\]
For \(I_3\) bound the integral up to \(2z\) by \(2z I_2\),
and the rest by \(e^{-4z^2}/(4\pi)\).
Shift to \(y=x+1/z\) as in (VC9). On \(|y|\le2z\) each
density costs a factor \(e^4\) and a tied derivative adds \(3z\).
The positive tail uses \(6y/z\le y^2/16\) for \(y\ge2z\),
giving the same bound \(100e^{-(2j-1/2)z^2}\) as in (VC9).
On the negative tail use \(2^{-(k-j)}\) times the integral of
the shifted density products with possible linear factor, at most
10. Thus tied and untied derivatives have absolute bounds
\(e^{15}z^2/k^2\) and \(e^{15}z^2/k^3\), respectively.
The scaled balancing price norm at zero covariance time is at most
\(e^9 k\delta/z\). Passing from coordinate derivatives to edge
norms costs at most \(3\sqrt{k}\) times the tied bound, by summing
the two incident contributions and using \(\|\lambda\|_1/k\)
for the others. Since \(\sum d_e=0,\ \sum d_e^2\le2kA\)
and \(C_*\le2z/\sqrt k\), including the scaling \(\sqrt n\)
bounds the initial slope in modulus by \(e^{28}z^2\delta\sqrt A\).
Young's inequality charges this to
\(e^{-75}A+e^{131}L^2\delta^2\), proving (RC2).

## Local comparison

We use the single-assignment conclusion of (LC6) with the smaller
radius \(k^{-4000}\). Here are the numerical changes to (LC1)–(LC8).

* The two tail ratios for (LC1) are at most
  \(4e^{2L}\exp(-e^{L/8}/(32\sqrt L))/\sqrt L\) and
  \(12e^{-L/4}\). Both are below \(10^{-3}\) at 160 and decreasing.
  All of (LC1) follows unchanged. In (LC2) the bounds on \(\beta,\gamma\)
  still give \(\|X\|_4\le3L/k\), using
  \(1.04+2.4L+2.2\sqrt L\le3L\), and \(\|e^X\|_4\le2\).
  Replace the contrast conclusion by \(1-0.62L/k\), since
  \(3.4-2.4-4.2/L-4.4/\sqrt L-81L/k>0.62\).
  The centered bound \(1.01\) and (LC3) are unchanged.
* In the dilation argument for (LC4) use
  \(\gamma U\le0.01|x|^2/k+31L/k\), by
  \(\gamma\le1.1\sqrt L/k\). Thus the two weight prefactors
  together cost \(e^{31L/k}\) besides \((r\ell)^{-1}\), and
  the new quadratic coefficient is
  \(\delta'=\beta+0.01/k<0.011/k\).
  With \(b=1/2\) the derivative of
  \(b(1+(b')^2)/b'\) is at most \(-8/9\) on \([1/2,3/5]\).
  The required drop \(2(1-b^2)\delta'\) gives
  \(0<b'-b\le0.019/k\). The dilation costs at most
  \((b'/b)^{(k-2)/2}\le e^{0.019}\). Using the absolute row
  bound 5 from (S81) gives norm at most \(6/(r\ell)\).
  The degree-three-and-higher tail relative to the local form is
  therefore at most \(48 r^2/\ell\le100/(k\sqrt L)\le0.05L/k\).
* This leaves \(0.57L/k\) in the two-row block. In the other
  blocks \(1024rL^2+0.05L/k<1/4\) and \(24rL<1\).
  The representation and lifting arguments after (LC4) retain
  (LC5), including the centered mass penalty. The cap estimates
  through (LC8) are in powers of \(k\) with fixed prefactors.
  In particular the radial estimates use
  \((1-22/k)^{-k/2}\le e^{12}\) and
  \(e^{-(256k-1)/8}(1-1/4-22/k)^{-k/2}\le e^{-k}\).
  The moment-gauge coercivity
  \(L/(4k(1+e^{40}k^6))\) still exceeds \(2k^{-9}\).
* For summed label distance \(\eta\le k^{-4000}\), the alignment
  and score estimates give \(\sqrt J\le8k^2\eta^{1/8}\le k^{-497}\).
  Take \(\xi=k^{-160}\) in (LC7). Then
  \[
  E_{\rm bad}\le e^{3000}k^2(e^{-k/2}+k^{-80}+k^{-112})
        \le k^{-59}.
  \]
  In particular the error factors required small before (LC8) are
  below one, and \(e^{5000} k^9(2k^{-59}+k^{-160})<k^{-9}\).
  Hence (LC8) gives strict increase for \(J>0\). Zero score cost
  forces the simplex.

## Localization and comparison of radii

Use \(D_0=1+1/c<e^{76}\) and \(K=2^{76}D_0<e^{129}\).
We have \(2CrL^2\le4e^{133}L^2/k<1\). The proof of (EC3)
can be used with the following checks on its lower bound for \(L\).

1. In the first- and second-moment argument replace the coarse
   lower bound for \(m\). Indeed
   \(W_1\ge F_k-110rL^2/k\ge0.8L/k\) by
   \(\mathbb E M_k\ge z-2/z\). Since
   \(W_1\le(3/(2k))2\sqrt L\,m\), we have \(m\ge\sqrt L/4\)
   and \(B\ge m^2>1\). The other inequalities require
   \(22rL\le1\) and the same bounds on masses as in EC.
   The comparison of maxima (V12a) uses the common independent
   shift of variance \(1/(k-1)\). After scaling, the unit-diagonal
   covariance minus \(\mathbf1\mathbf1^T/k\) is positive semidefinite,
   as required in the [maximum comparison](NEGATIVE_VOTING_INTERVAL.md).
2. In the normal integral estimates
   \(8\sqrt2+64/L<13\), so the exponential factor and the bound
   \(2^{40}\) remain valid. Also \(2^{17}k^3(3/4)^{k-4}<1/k\).
   In the quadratic transfer \(e^{3j/2}\le L^{j/2}\), \(2rL<1/2\)
   and \(z/\ell<3k\) suffice. Thus the remainder estimates through
   the absorption step are unchanged.
3. At \(L=160\), \(e^L>64 e^{129}L^4\) and
   \(e^L>512\cdot4002\,e^{129}L^3\). Both persist by monotonicity.
   The first justifies the cap choice in EC. Compare (EC3)
   directly with the new radius using the second inequality,
   \[
    2^8\sqrt{D_0}\,k\sqrt L\,\exp[-k/(512KL^2)]
       < e^{2L} e^{-4002L}=k^{-4000}.
   \]
   This avoids paying \(D_0\) a second time in a sufficient condition.

Every minimizer now lies in the local neighborhood. This proves
(RC1) and the equality classification. The finite-net argument
for (VG2) uses only (RC1), Gaussian replacement and the plurality
limit, so it applies for the same \(k\). The quantitative proof
is internal and remains subject to the independent review of the
covariance, localization and measurable local arguments.
