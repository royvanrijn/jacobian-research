# Positive Gaussian noise stability with many labels

The universal positive-correlation Standard Simplex and Plurality is
Stablest conjectures are false. For \(m\) labels let \(s_m(r)\) be
the regular simplex stability, \(B_m(r)\) the supremum among balanced
Gaussian partitions over finite dimensions and
\(\mathcal R_m=\{0<r<1:B_m(r)>s_m(r)\}\).

**ML1. A finite upper bound for the least failing label count.**
The following are lower bounds on the **absolute** Gaussian advantage
of a particular balanced partition in dimension \(m-1\).

| Labels \(m\) | Correlation \(r\) | Advantage over \(s_m(r)\) |
| ---: | ---: | ---: |
| \(138\cdot10^{28}\) | \(519/1000\) | \(>3.89\cdot10^{-46}\) |
| \(18\cdot10^{29}\) | \(1/2\) | \(>6.44\cdot10^{-46}\) |

Thus the least \(m\ge3\) with \(\mathcal R_m\ne\varnothing\) is at
most \(138\cdot10^{28}\). This improves the explicit \(2^{128}+1\)
bound in [Lu, Theorem 1.1 and Question 40.1](https://arxiv.org/pdf/2612.31389).
It certifies two label counts. It gives neither minimality nor a
threshold valid at every larger count.

The Gaussian construction is the one-reserved-label rule of Lu and
[Zhang and Yang, equation (1)](https://hexagonmath.org/pdf/2612.05022v2).
The proof below computes a signed difference before integration. This
avoids subtracting stabilities at relative precision finer than \(1/m\).
It uses no large-label asymptotics. The [directed checker](check_positive_many_label_counterexample.py)
uses Python with python-flint and assertions enabled.

~~~sh
.venv/bin/python -B research/plurality-stability/check_positive_many_label_counterexample.py
~~~

## ML1. Proof of the finite comparisons

Put \(k=m-1\). For \(k\) independent standard normal scores return
the index of the largest if it exceeds
\(q=\Phi^{-1}(m^{-1/k})\), and label \(m\) otherwise. The last label
has probability \(1/m\) and symmetry gives the same mass for each
remaining label. The simplex rule on \(m\) independent scores uses
only their projection off the constant vector, hence also lives in
dimension \(m-1\).

Write \(F(x,y)\) and \(f(x,y)\) for the distribution function and
density of a standard normal pair of correlation \(r\). Pairs of
scores are independent across indices. Conditioning on the winning
pair gives \(s_m=m\int fF^k\). Discarding agreements on the reserved
label, the new rule has stability at least
\(k\int_{x,y>q} fF^{k-1}\). Thus on the high square the difference
has integrand
\[
 f F^{k-1}\big[m(1-F)-1\big].                                  \tag{1}
\]
On the complement charge \(m f F^k\) as a loss. Restrict both
integrals to \([l,U]^2\) with \(l=11.06,\ U=20\). The entire omitted
loss is at most
\[
 E=2\Phi(l)^m+2m\overline\Phi(U)
\]
by bounding the probability that either simplex maximum is outside
this range.

Set \(V=\Phi(x)\Phi(y)\). On the retained square
\[
 0\le F-V\le\delta=\overline\Phi(l\sqrt{2/(1+r)}),\qquad
 V^{k-1}\le F^{k-1}\le M V^{k-1},\quad
 M=(1+\delta/\Phi(l)^2)^k .
\]
For the lower bound condition on the common standard normal factor
in the representation of the pair with shared coefficient \(\sqrt r\).
The conditional probabilities are both decreasing functions, so their
covariance is nonnegative. For the upper bound use the joint upper
tail and then the standardized sum. With \(u=\overline\Phi(x)\),
\(v=\overline\Phi(y)\), we have
\(1-V=u+v-uv\ge u-u^2/2+v-v^2/2\).
Consequently (1) is bounded below by
\[
 fV^{k-1}\{m[u-u^2/2+v-v^2/2]-M(1+m\delta)\}.
\]
On the remaining rectangles charge \(mM fV^{k-1}\), using
\(F^k\le F^{k-1}\).

For \(X=x-l,\ Y=y-l,\ b=r/(2(1-r^2))\), factor
\[
 f(x,y)=C w(x)w(y)e^{2bXY},\qquad
 C=\frac{\exp(-l^2/(1+r))}{2\pi\sqrt{1-r^2}},\quad
 w(x)=\exp\left(-\frac{x^2-l^2}{2(1+r)}-bX^2\right).
\]
Use the measure \(X^j w(x)\Phi(x)^{k-1}dx\) to define
\(H_j\) as its mass on \([q,U]\), \(P_j\) as the integral there
of \(m(u-u^2/2)\), and \(L_j\) as \(m\) times its mass on
\([l,q]\). A tilde on a moment removes the factor \(e^{-bX^2}\).
Put
\[
 D(H,L)=(1+m\delta)H^2+2HL+L^2/m,\qquad c_j=(2b)^j/j!.
\]
For \(N=16\) the advantage is at least
\[
 C\left[\sum_{j<N}c_j(2H_jP_j-MD(H_j,L_j))
       -M c_N D(\widetilde H_N,\widetilde L_N)\right]-E.       \tag{2}
\]
Indeed the exponential series has nonnegative terms on this square.
For the debit its remainder is at most
\(c_N X^N Y^N e^{2bXY}\le c_N X^N Y^N e^{bX^2+bY^2}\).
This gives exactly the two tilde moments. The factor \(2HL\)
counts both off-diagonal rectangles.

The checker evaluates the one-dimensional moments by validated
complex ball integration at 220 bits. Every integrand extends to
an entire function because the large powers are integers. The normal
survival function uses erfc directly. The lower expressions (2)
lie respectively in \((3.8958,3.8959)\cdot10^{-46}\) and
\((6.4466,6.4467)\cdot10^{-46}\). These enclosures concern the
lower expressions only. A second local run at 320 bits with
\(N=24\) gave the same strict comparisons. This is internal numerical
evidence with directed rounding, without independent or formal review.

## ML2. Deterministic voting and the stationary question

For either pair \((m,r)\) above, deterministic exactly balanced
voting with arbitrarily small coordinate influences beats the
limiting plurality value by more than the displayed lower bound.
Indeed split voters into \(k\) independent blocks of size \(n\).
In each block sum a fixed bounded mean-zero variance-one function
of the uniform \(m\)-ary symbol and divide by \(\sqrt n\). Apply
the threshold rule to these \(k\) scores with fixed tie breaking.
Under independent retention with probability \(r\) and uniform
resampling otherwise, the joint central limit theorem gives the
Gaussian pairs used above. Decision boundaries have Gaussian measure
zero. Thus all label probabilities tend to \(1/m\) and stability
converges. A single resampling moves one score by \(O_m(n^{-1/2})\).
The probability of lying this close to any threshold or tie tends
to zero, uniformly in the voter. This bounds every coordinate
influence. Reassign surplus atoms to deficient labels to restore
the exact counts \(m^{kn-1}\). The total changed probability
is \(o(1)\), affecting either stability or any single resampling
probability by at most twice that. Plurality tends to \(s_m\)
by the joint central limit theorem for the count vectors on the
zero-sum space. This direction of transfer is also transparent
in [Zhang and Yang, Lemma 2](https://hexagonmath.org/pdf/2612.05022v2).

By [fixed-dimensional attainment](SMALL_POSITIVE_CORRELATION_INTERVAL.md)
an ordinary maximizer in dimension \(m-1\) exists at either example.
It is nonsimplex. Along any smooth exactly mass-preserving deformation
for which the first two derivatives exist it is stationary with
nonpositive second variation. Thus stability under these deformations
alone cannot force the regular simplex for arbitrary label counts.
No regularity theorem for the interfaces of this maximizer is needed
for that inference. Statements imposing additional geometric hypotheses
must be tested separately.

## ML3. What the large-label transition resolves

These are imported preprint statements, separate from the finite
certificate above. [ZeHua Lu, Theorems 1.1, 1.3 and 31.3](https://arxiv.org/pdf/2612.31389)
reports the following.

* At every **fixed** \(0<r<1\), every sufficiently large label count
  admits strict improvement even by the constant-score construction.
* For sufficiently large \(m\), the simplex alone maximizes up to
  equivalence on \((0,r_0)\), with \(r_0\sim\log 2/\log\log m\).
  At \(r_0\) there are two classes of maximizers, the simplex of
  effective dimension \(m-1\) and a curved rule with one exceptional
  cell of effective dimension \(m-2\). The latter alone wins on
  \((r_0,r_1)\). It is distinct from the constant-score construction.
* For every fixed \(\eta>0\), for all sufficiently large \(m\)
  depending on \(\eta\), the interval \((r_0,1-\eta]\) lies in
  \(\mathcal R_m\). This order of quantifiers permits an optimality
  interval near one depending on \(m\).

The coexistence alternative in the
[positive-correlation continuation argument](POSITIVE_CORRELATION_CONTINUATION.md)
therefore occurs. This falsifies universal exclusion of tied nonsimplex
maximizers. It does not imply a nonrotational null mode in the
simplex interface Hessian. Neither the finite examples nor Lu's
large-count classification settles the three- or four-cell question.

[Yutong Zhang and Yaoran Yang, Theorem 1](https://hexagonmath.org/pdf/2612.05022v2)
also give deterministic, exactly balanced, arbitrarily low-influence
counterexamples at every fixed positive correlation for sufficiently
many labels. Their Gaussian rule uses the same reserved-label geometry.
The [negative MAX-k-CUT endpoint](MAX_K_CUT_THRESHOLD.md) is separate.

## Research targets after the counterexample

[Lu, Section 40](https://arxiv.org/pdf/2612.31389) separates the following
issues. The graph tracks the two parts of Question 40.2 separately.

| Question | Remaining comparison |
| --- | --- |
| 40.1 | Determine the least failing count. A loss for one constant score does not exclude a curved winner. Test the latter before drawing any lower-bound inference. |
| 40.2, return | For sufficiently large fixed \(m\), decide whether the simplex returns near one. Control moving competitors relative to their distance from the simplex. |
| 40.2, connectedness | Decide whether \(\mathcal R_m\) is connected. Apply contact tests to both ends of a putative intervening optimality interval. Two crossings of one competitor do not classify the full envelope. |
| 40.3 | Classify all maximizing rules and decide uniqueness for fixed \(j\ge2\) exceptional labels between successive transitions. For two exceptional labels [TE1](TWO_EXCEPTIONAL_LABELS.md) gives at most one class under transitivity on unordered ordinary pairs. Unrestricted control of the ordinary frame and exceptional sign axis remains open. |
| 40.4 | At fixed \(r\), test transitivity on individual labels for sufficiently large \(m\). Theorem 22.1 assumes transitivity on **unordered pairs**, a stronger condition. |

The finite checker addresses the first row only. The transition
statements and the local interface results have different hypotheses
and remain separate inputs.
