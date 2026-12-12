# A two-scale form of the three-cell entrance gap

The [level-set chain](THREE_CELL_LEVEL_SET_CHAIN.md#what-remains-for-a-near-one-entrance)
leaves open an excess-crossing bound for balanced maximizers. Its stated
content is a noise-scale regularity theorem together with an explicit bound
on the weighted number of noise-scale junctions. This note shows that the
junction count is not an independent input once the simplex is known to be
optimal at the doubled angle. Under that hypothesis:

- the Gaussian mass of the points where every score is below
  \(\frac12\) by a fixed positive margin is at
  most an explicit multiple of \(\theta^2\) (TS1), and the weighted number
  of separated triple ties is below \(6.2\) (TS2);
- the excess bound of EC2(4) holds with \(\lambda=1/(1+\eta)\) for every
  balanced partition whose excess is not saturated at angle \(\theta\), in
  the sense (NS) below (TS3).

The doubled-angle hypothesis holds unconditionally for
\(\rho\le\sqrt{1899/2000}=.97442\), and at every failure close enough to a
first failure above the proved range (TS4). The remaining open content of
the gap is the single inequality (NS) for maximizers. It is not proved
here. No perimeter bound for maximizers, no entrance and no extension of
the proved range is asserted.

The same identity read at the half angle gives a second, opposite
comparison at the rightmost contact (TS5). A contact in the first octave
therefore has a three-point mass that grows by a factor below that of the
simplex, which is less than \(4.2\), between the half angle and its own
angle. Two one-scale statements, each sufficient for the whole gap, are
recorded there. Neither is proved.

## Setting

Use the notation of the level-set chain: \(\rho=\cos\theta\),
\(\sigma=\sin\theta\), \(f_i=T_\rho1_{A_i}\),
\(N_A(\theta)=1-S_{\cos\theta}(A)\), and for cells of finite Gaussian
perimeter

\[
 N_A(\theta)=\sqrt{2/\pi}\,\theta\,\mathcal P_\gamma(A)-\operatorname{Exc}_A(\theta),
 \qquad\operatorname{Exc}_A\ge0                                    \tag{EC}
\]

by [EC1](THREE_CELL_LEVEL_SET_CHAIN.md#an-exact-crossing-identity). Let
\(X,Z\) be independent standard Gaussian vectors and

\[
 X_1=X,\qquad X_0=\rho X-\sigma Z,\qquad X_2=\rho X+\sigma Z ,
\]

with labels \(L_j=\ell(X_j)\). The pairs \((X_0,X_1)\) and \((X_1,X_2)\)
have correlation \(\rho\), and \((X_0,X_2)\) has correlation
\(\rho^2-\sigma^2=\cos2\theta\). Put

\[
 W_A(\theta)=2N_A(\theta)-N_A(2\theta),\qquad 0<\theta<\pi/2 .
\]

For labels \(a,b,c\),
\(1\{a\ne b\}+1\{b\ne c\}-1\{a\ne c\}=2\cdot1\{a=c\ne b\}+1\{a,b,c\text{ distinct}\}\).
Taking expectations gives the two-step block of the
[anchored three-point cut](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md):

\[
 W_A(\theta)=2\,\mathbb P(L_0=L_2\ne L_1)+\mathbb P(L_0,L_1,L_2\text{ distinct})\ge0 .
                                                                   \tag{TS0}
\]

By (EC), for finite perimeter and \(2\theta<\pi\),

\[
 W_A(\theta)=\operatorname{Exc}_A(2\theta)-2\operatorname{Exc}_A(\theta).
                                                                   \tag{TS0'}
\]

So the excess is superadditive under doubling. For the simplex,
\(W_T(\theta)=\operatorname{Exc}_T(2\theta)-2\operatorname{Exc}_T(\theta)
=2\beta_3\theta^2+O(\theta^4)\) with the closed form (D0) and
\(\beta_3=.0300468\).

Two hypotheses on a balanced partition \(A\) are used:

- (H1) \(N_A(\theta)\le N_T(\theta)\). This holds for every balanced
  maximizer at \(\rho\).
- (H2) \(N_A(2\theta)\ge N_T(2\theta)\), with \(2\theta<\pi/2\).

Under (H1) and (H2), \(W_A(\theta)\le W_T(\theta)\).

## The score region without a majority

**Proposition (TS1).** For every measurable three-cell partition \(A\) of
\(\mathbb R^n\) and \(0<\theta<\pi/2\),

\[
 \mathbb E\big(1-2f_{\ell(X)}(X)\big)_+\le\mathbb P(L_0\ne L_1,\ L_2\ne L_1)\le W_A(\theta).
\]

Consequently, if \(A\) is balanced and satisfies (H1) and (H2), then

\[
 \mathbb E\big(1-2\max_if_i(X)\big)_+\le W_T(\theta),\qquad
 \gamma\{\max_if_i\le\tfrac12-\delta\}\le\frac{W_T(\theta)}{2\delta}
 \quad(0<\delta\le\tfrac16).
\]

*Proof.* Given \(X=x\), each of \(X_0\) and \(X_2\) has law
\(N(\rho x,\sigma^2I)\). So
\(\mathbb P(L_0\ne\ell(x)\mid x)=\mathbb P(L_2\ne\ell(x)\mid x)=1-f_{\ell(x)}(x)\),
and the probability that both differ from \(\ell(x)\) is at least
\(2(1-f_{\ell(x)}(x))-1\). When both neighbours differ from the middle
label, the right side of (TS0) counts the triple with weight \(2\) or
\(1\). This gives the display. The consequences use
\(f_\ell\le\max_if_i\) and Markov's inequality. \(\square\)

The set \(\{\max_if_i\le\frac12-\delta\}\) is contained in
\(\{\min_if_i\ge2\delta\}\), but it is smaller. The junction-mass input of
the [TR1 route](THREE_CELL_LEVEL_SET_CHAIN.md#what-remains-for-a-near-one-entrance)
asks for the larger set \(\{\min_if_i\ge\varepsilon_0\}\). TS1 supplies
that input only for designs with \(D_\psi\le C(1-2\max_ip_i)_+\). No such
design is constructed here. The [rank rounding](THREE_CELL_RANK_ROUNDING.md)
uses a different random partition of score space. It gives the
balanced approximation under the two-step budget without proving
(NS) for the original partition.

**Corollary (TS2).** Let \(n=2\), let \(A\) be balanced with (H1) and (H2),
and let \(0\le\tau<\frac16\). Put \(a=\frac13-2\tau\) and
\(r_\tau=a\sigma\sqrt{2\pi}/(2\rho)\). Let \(p_1,\dots,p_m\) be points with
\(\max_if_i(p_k)\le\frac13+\tau\) and pairwise distances at least
\(2r_\tau\). Then

\[
 \sum_{k=1}^m e^{-(|p_k|+r_\tau)^2/2}\le
 \frac{12\,\rho^2\,W_T(\theta)}{\pi a^3\sigma^2}.
\]

At \(\tau=0\), triple ties \(f(p_k)=(\frac13,\frac13,\frac13)\), the right
side is \(324\rho^2W_T(\theta)/(\pi\sigma^2)\). It tends to
\(648\beta_3/\pi=6.198\) as \(\theta\to0\) and is below that value at every
angle in the table below.

*Proof.* By LS2, \(|\nabla f_i|\le(\rho/\sigma)I(f_i)\le\rho/(\sigma\sqrt{2\pi})\).
So \(\max_if_i\) is Lipschitz with constant \(\Lambda=\rho/(\sigma\sqrt{2\pi})\), and
\(1-2\max_if_i(x)\ge a-2\Lambda|x-p_k|\) on \(B(p_k,r_\tau)\), where
\(r_\tau=a/(2\Lambda)\). The Lebesgue integral of \(a-2\Lambda|x-p_k|\) over that
disk is \(\pi a r_\tau^2/3\). The Gaussian density there is at least
\((2\pi)^{-1}e^{-(|p_k|+r_\tau)^2/2}\). The disks are disjoint, so TS1 gives
\(\sum_k a r_\tau^2e^{-(|p_k|+r_\tau)^2/2}/6\le W_T(\theta)\). \(\square\)

By [LS6](THREE_CELL_LEVEL_SET_CHAIN.md#triple-points-of-priced-fixed-points),
a triple point of a priced fixed point with price spread \(\Delta\) has
\(f_i=\frac13+\bar c-c_i\), hence \(\max_if_i\le\frac13+\frac23\Delta\). So
TS2 applies to the triple points of a priced maximizer with
\(\tau=\frac23\Delta\) whenever \(\Delta<\frac14\). The simplex has one
triple tie, at the origin. For comparison, the unpriced entrance of the
[\(10^{-165}\) clock](THREE_CELL_NEAR_ONE_CLOCK_165.md) bounds an analogous
triple-score region by \(8\cdot10^{341}e^2\) with \(e=\sqrt{2(1-\rho)}\). It
does not use (H2).

## The excess bound without a junction count

For \(\eta>0\), say that a partition of finite perimeter is
*\(\eta\)-unsaturated at \(\theta\)* if

\[
 \operatorname{Exc}_A(2\theta)\ge2(1+\eta)\operatorname{Exc}_A(\theta).
                                                                   \tag{NS}
\]

By (TS0') this is the same as \(W_A(\theta)\ge2\eta\operatorname{Exc}_A(\theta)\),
and by (EC) the same as

\[
 \sqrt{2/\pi}\,\mathcal P_\gamma(A)\le\frac{N_A(\theta)}\theta
  +\frac1\eta\Big(\frac{N_A(\theta)}\theta-\frac{N_A(2\theta)}{2\theta}\Big).
\]

In words, the perimeter hidden below angle \(\theta\) is at most
\(1/\eta\) times the perimeter that appears between the angles \(2\theta\)
and \(\theta\). The case \(\eta=0\) always holds, by (TS0').

**Proposition (TS3).** Let \(0<\theta<\pi/4\), and let \(A\) be a balanced
partition of finite perimeter satisfying (H2) and (NS) with some
\(\eta>0\). Write \(c=\sqrt{2/\pi}\). Then

\[
 \operatorname{Exc}_A(\theta)\le\frac1{1+\eta}\,c\,\theta\,
   \big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big)
   +\frac{\operatorname{Exc}_T(2\theta)}{2(1+\eta)} .
\]

This is the hypothesis of EC2(4) with \(\lambda=1/(1+\eta)<1\) and
\(K\theta^2=\operatorname{Exc}_T(2\theta)/(2(1+\eta))\). If \(A\) also
satisfies (H1), then

\[
 c\,\theta\,\big(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\big)\le
 \frac{\operatorname{Exc}_T(2\theta)-2(1+\eta)\operatorname{Exc}_T(\theta)}{2\eta}
 =\frac{W_T(\theta)-2\eta\operatorname{Exc}_T(\theta)}{2\eta}.
\]

*Proof.* By (EC) at the angle \(2\theta\), (H2) reads
\(\operatorname{Exc}_A(2\theta)\le2c\theta(\mathcal P_\gamma(A)-\mathcal P_\gamma(T))
+\operatorname{Exc}_T(2\theta)\). Divide by \(2(1+\eta)\) and use (NS). For
the second claim, (H1) and (EC) give
\(c\theta(\mathcal P_\gamma(A)-\mathcal P_\gamma(T))\le
\operatorname{Exc}_A(\theta)-\operatorname{Exc}_T(\theta)\). Insert the
first claim and solve. \(\square\)

To leading order the second bound is
\(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\le
\sqrt{\pi/2}\,\beta_3\,\theta\,(1-\eta)/\eta=.0377\,\theta\,(1-\eta)/\eta\).
With \(\eta=\frac12\) this is the linear entrance bound of the gap with
\(K=.0377\). With \(\eta=1\) the right side is
\(\frac12(\operatorname{Exc}_T(2\theta)-4\operatorname{Exc}_T(\theta))=O(\theta^4)\),
so the perimeter excess is \(O(\theta^3)\).

Three remarks fix the scope of (NS).

1. The simplex is \(\eta_T\)-unsaturated with
   \(\eta_T(\theta)=\operatorname{Exc}_T(2\theta)/(2\operatorname{Exc}_T(\theta))-1\to1\).
   The table lists evaluations of the closed form.
2. (NS) fails for general balanced partitions with any fixed \(\eta>0\).
   For the sawtooth partitions \(A^k\) of EC3,
   \(W_{A^k}(\theta)\to W_T(\theta)\) while
   \(\operatorname{Exc}_{A^k}(\theta)\to\infty\). So a proof of (NS) for
   maximizers must use maximality or the winner equation, as in EC3.
3. Heuristically, (NS) says that the crossing times of the short
   excursions of the rotation arc are not concentrated far below
   \(\theta\). An excursion into another cell that lasts time \(L<\theta\)
   between two long runs contributes a multiple of \(\theta-L\) to
   \(\operatorname{Exc}_A(\theta)\) and the same multiple of \(L\) to
   \(W_A(\theta)\). For the simplex these times are asymptotically
   uniform on \((0,\theta)\). This remark is not used in the proofs.

| \(\theta\) | \(\rho\) | \(W_T/\theta^2\) | \(\eta_T\) | \(324\rho^2W_T/(\pi\sigma^2)\) |
|---|---|---|---|---|
| .01 | .99995 | .060095 | 1.000026 | 6.1974 |
| .1 | .99500 | .060280 | 1.002651 | 6.1754 |
| .2 | .98007 | .060842 | 1.010674 | 6.1082 |
| .3 | .95534 | .061798 | 1.024277 | 5.9945 |
| .4 | .92106 | .063173 | 1.043821 | 5.8317 |
| .45 | .90045 | .064030 | 1.055977 | 5.7307 |

## Where the doubled-angle hypothesis holds

**Remark (TS4).** By the
[unrestricted theorem through .899](THREE_CELL_COVERAGE.md), (H2) holds for
every balanced partition whenever \(0<\cos2\theta\le899/1000\). Since
\(\cos^2\theta=(1+\cos2\theta)/2\), this is the range
\(1/\sqrt2<\rho\le\sqrt{1899/2000}=.97442\). So TS1 and TS2 hold for every
balanced maximizer at every \(\rho\in(.899,.97442]\), with no further
hypothesis.

Suppose that optimality of the simplex fails at some correlation in
\((.899,1)\). Let \(\rho_*\) be the infimum of the failing correlations and
\(\theta_*=\arccos\rho_*\le\arccos(.899)<\pi/4\). For every
\(\theta\in(\theta_*/2,\theta_*]\) we have \(0<\cos2\theta<\rho_*\), so (H2)
holds for every balanced partition. Failing angles accumulate at
\(\theta_*\) from below, or \(\theta_*\) itself fails. Hence there is a
failing angle in \((\theta_*/2,\theta_*]\), and every balanced maximizer
there satisfies (H1) and (H2). This uses neither the near-one interval nor
a correlation derivative.

Together with TS3 this gives a conditional statement. If balanced planar
maximizers of finite perimeter at angles \(\theta<\arccos(.899)\) that
satisfy (H2) are \(\eta\)-unsaturated for one fixed \(\eta>0\), then at
every such maximizer
\(\mathcal P_\gamma(A)-\mathcal P_\gamma(T)\le
(W_T(\theta)-2\eta\operatorname{Exc}_T(\theta))/(2\eta\sqrt{2/\pi}\,\theta)\).
This is a perimeter bound of order \(\theta\). It is an entrance only for
small \(\theta\). At the angles of the first octave
\(\theta\in[.2267,.4533)\) it does not by itself place the maximizer near
the simplex, and the later stages of the near-one argument keep their own
requirements.

## A contact seen from the half and the doubled angle

**Remark (TS5).** Write \(\delta_A(s)=N_A(s)-N_T(s)\). For every partition
\(A\) and \(0<\theta<\pi/4\), the definition of \(W\) at the angles
\(\theta\) and \(\theta/2\) gives
\[
 W_A(\theta)-W_T(\theta)=2\delta_A(\theta)-\delta_A(2\theta),\qquad
 W_A(\theta/2)-W_T(\theta/2)=2\delta_A(\theta/2)-\delta_A(\theta).
                                                                   \tag{TS5}
\]
At a tie \(\delta_A(\theta)=0\) the first difference is
\(-\delta_A(2\theta)\) and the second is \(2\delta_A(\theta/2)\). The first
is the comparison behind TS1 and behind the
[anchored three-point cut](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md) with
\(q=2\). The second uses an anchor at a higher correlation.

Let \(\mathcal E\) be the set of correlations in the open gap that carry a
nonsimplex balanced maximizer, as in the
[rightmost-contact statement](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md#the-rightmost-boundary-includes-equality-failures).
That statement gives compactness of \(\mathcal E\), and a tie at its right
end \(r_*=\cos\theta_*\). The same argument on the left gives a tie at
\(l_*=\min\mathcal E=\cos\theta^*\), since the simplex is optimal on
\((0,l_*)\).

- At \(r_*\), every nonsimplex balanced maximizer \(B\) has
  \(W_B(\theta_*/2)>W_T(\theta_*/2)\). The simplex is uniquely optimal at
  \(\cos(\theta_*/2)>r_*\).
- At \(l_*\), every nonsimplex balanced maximizer \(B\) has
  \(W_B(\theta^*)\le W_T(\theta^*)\), because \(0<\cos2\theta^*<l_*\).
- If \(r_*\le\sqrt{1899/2000}\), both comparisons hold at \(r_*\) by TS4.
  Then
  \[
   \frac{W_B(\theta_*)}{W_B(\theta_*/2)}<\kappa(\theta_*),\qquad
   \kappa(\theta)=\frac{W_T(\theta)}{W_T(\theta/2)} .
  \]
  From (D0), \(\kappa=4.0481,\ 4.0849,\ 4.1532,\ 4.1987\) at
  \(\theta=.2267,\ .3,\ .4,\ .4533\), and \(\kappa=4.0023\) at
  \(\theta=.05\).

So a rightmost contact in the first octave has strictly more three-point
mass than the simplex at half its angle and no more at its own angle. A
scale-free junction has ratio close to \(4\). The contact must grow more
slowly than the simplex between these two scales.

Each of the following statements about a tied nonsimplex balanced planar
maximizer \(B\) at an angle \(\theta\) of the gap would therefore exclude
all contacts, and with them every failure in the gap:

- (L) \(W_B(\theta)>W_T(\theta)\), which is
  \(S_{\cos2\theta}(B)>S_{\cos2\theta}(T)\);
- (H) \(W_B(\theta/2)\le W_T(\theta/2)\), which is
  \(S_{\cos(\theta/2)}(B)\ge S_{\cos(\theta/2)}(T)\).

(L) contradicts the comparison at \(l_*\) and (H) the comparison at
\(r_*\). Both say that a tie is inherited by a second correlation. Both
are sharp: the simplex itself gives equality, so neither follows from an
estimate with a loss. Neither is proved here. With a quantitative deficit
\(\delta_B(2\theta^*)\ge m\) at the left contact, (L) weakens to
\(W_B(\theta^*)>W_T(\theta^*)-m\). Since \(W_B\ge0\), a left contact always
has \(\delta_B(2\theta^*)\le W_T(\theta^*)\).

For two cells the halfplane has \(N(\theta)=\theta/\pi\), so its
three-point mass vanishes. The first identity in (TS5) then gives
\(\delta_A(\theta)\ge\delta_A(2\theta)/2\), and optimality descends from
\(2\theta\) to \(\theta\) with no further input. This is the subadditivity
argument of Kindler and O'Donnell, whose Theorems 2.4 and 2.5 give subadditivity
and the volume-\(\frac12\) comparison at \(\rho=\cos(\pi/2\ell)\).
For three cells the same descent stops at the positive three-point mass
\(W_T\) of the junction.
[Kindler–O'Donnell, *Gaussian noise sensitivity and Fourier tails*](https://www.cs.cmu.edu/~odonnell/papers/gaussian-noise-sensitivity.pdf)

## Checks

`check_three_cell_two_scale_excess.py` verifies the label identity behind
(TS0) and the weight comparison used in TS1 on all \(27\) label triples. It
evaluates \(W_T\), \(\eta_T\) and the constant of TS2 from the closed form
(D0) in mpmath at 40 digits, reproduces the table, checks the limit
\(648\beta_3/\pi\) and the disk integral of TS2, and checks the algebra of
TS3 on random admissible values. It checks the two identities of (TS5) on
random values and the printed values of \(\kappa\). It rejects the weight \(1\) on returns in
(TS0), the factor \(4\) in place of \(2\) in (TS0'), and the constant of
TS2 with the full radius in place of the cone integral. It is a control for
the analytic proofs, not part of them.

A Monte Carlo run for the simplex at \(\theta=.3\) with \(4\cdot10^7\)
samples gave \(\mathbb P(L_0\ne L_1,L_2\ne L_1)=.005539\pm.000012\) against
\(W_T=.005562\), with no returns observed. It is exploratory and is not
replayed. No independent replay, formal verification or external review
exists.
