# Width collisions and the combined radial-angular cost

A width-pair statistic linear in the probability of separated
widths can overstate the available angular and radial cost
together. A valid correction uses the conditional frequency
with which a slice meets another of nearly the same widths.
This makes the angular part quadratic in the mass of rare widths
and retains their amplitude spread. The coefficient is explicit and applies on any radial block with
uniformly positive widths at the selected angular scale.

## The linear saturated statistic also fails after adding radial variance

Write \(\sigma=\sqrt{1-\rho^2}\), and use the exact balanced
moving-annulus construction with total rare fraction \(w\)
and a uniform trim amplitude in \([a,2a]\). Keep \(w>0\)
fixed and take \(a=\sigma^{2/3}\). This is within the stated
width range for small \(\sigma\).
By (MAR3) the aligned angular deficit is
\[
  I_\rho(p_A)-S_\rho(A)=O(w^2\sigma^3/a)
                 +O\!\left(w\sigma e^{-c a^2/\sigma^2}\right)
              =O(w^2\sigma^{7/3})+o(\sigma^{7/3}).
\]
Its zero-harmonic radial variance is
\[
 V_0=\tfrac12\mathbb E\|p_A(R)-p_A(S)\|^2
       \le \int|p_A-b|^2\,d\mu=56m_\sigma w a^2
       =O(w\sigma^{7/3}).
\]
The inequality follows from positivity of the radial OU pairing.
The separated-pair statistic from (MAR4) satisfies
\[
 \sigma\,\mathbb E\min(\|p_A(R)-p_A(S)\|^2/\sigma^2,1)
                          \ge w\sigma^2/4.
\]
Thus even \(V_0+I_\rho(p_A)-S_\rho(A)\) divided by this proposed
linear statistic tends to zero. The same holds for the
localized noise-length variant in (MAR4), since its pairs
can have radii bounded away from zero and infinity.
Perimeter convergence and the \(o(\sigma)\) difference from the
simplex energy still hold by the same construction. This counterexample requires only ordinary balanced partitions
subject to the stated perimeter and stability controls. The scalar
comparison on this annulus remains strictly favorable to the simplex
by (MAR5).
[Moving-annulus construction](THREE_CELL_MOVING_ANNULUS_ANGULAR_OBSTRUCTION.md)

## A full-kernel extraction on the actual Gaussian radial pair law

At physical radii \(R,S\), the conditional angular law of the
Gaussian pair is the von Mises density \(k_\kappa\) with
\(\kappa=\rho RS/\sigma^2\), in turns.
Let \(J\) be a measurable radial region with its two-way
conditional angular strengths between
\(0<\kappa_-\le\kappa_+<\infty\).
Choose \(\kappa_*\ge\max(1,\kappa_+)\) and set
\[
 \beta=\frac{\kappa_-\max(1,\sqrt{\kappa_-})}{6\kappa_*^{3/2}},
 \qquad \ell=(4\pi\sqrt{\kappa_*})^{-1},\qquad k_0=k_{\kappa_*}(0).
\]
The difference \(k_\kappa-\beta k_{\kappa_*}\) is nonnegative,
even and nonincreasing in angular distance.
Indeed for angles strictly between zero and a half turn,
\[
 \frac{k_\kappa^{\prime}(\theta)}{k_{\kappa_*}^{\prime}(\theta)}
     =\frac{\kappa}{\kappa_*}
       \frac{I_0(\kappa_*)}{I_0(\kappa)}
       e^{(\kappa-\kappa_*)\cos(2\pi\theta)}.
\]
Its minimum is at zero and is
\((\kappa/\kappa_*) k_\kappa(0)/k_{\kappa_*}(0)\ge\beta\).
For this inequality use \(k_\kappa(0)\ge1\) always and the
bounds \(\sqrt\kappa\le k_\kappa(0)\le6\sqrt\kappa\)
for \(\kappa\ge1\).
At the antipode \(k_\kappa/k_{\kappa_*}\ge1\) by nondecrease
of \(I_0\) on the positive axis. Together with \(\beta\le1\), the derivative bound proves
nonnegativity throughout.
Thus circular rearrangement bounds the actual pair angular
deficit below by \(\beta\) times the deficit for the common
full kernel \(k_{\kappa_*}\). There is no restriction to a
narrow band of angular blur lengths, and the original radial
pair law is retained.
[Kernel normalizations and pair estimates (FS1)–(FS2)](THREE_CELL_FRAGMENTED_ANGULAR_NOISE_SCALE.md)

## The conditional width-collision penalty

Suppose all widths at almost every radius in \(J\) are
at least \(16\ell\). Set
\[
 \epsilon=10^{-6},\qquad b_0=\epsilon^2/16,\qquad
 \tau=\epsilon/8.
\]
Let \(\mu\) be the Gaussian marginal radial law. With the
original conditional law of \(S\) given \(R\), put
\[
 \begin{split}
 n(R)&=\Pr(S\in J,\ |p(R)-p(S)|\le\tau\ell\mid R),\\
 s(R)&=\Pr(S\in J,\ |p(R)-p(S)|\ge\ell\mid R),\\
 E&=\int_J s(R)\,d\mu(R),\qquad
 M=\int_J \frac{s(R)^2}{n(R)}\,d\mu(R).
 \end{split}
\]
Here and below the norm on the width plane is Euclidean.
Take the ratio to be zero where both numerator and denominator
are zero, and infinite where the denominator is zero with
positive numerator. If \(E=0\) the bound below is read as zero.
Then
\[
 I_\rho(p)-S_\rho(A)
 \ \ge\ \beta k_0\ell^2
       \min\left(\frac{E}{10240},\frac{\epsilon^2 E^2}{512 M}\right).
                                                                  \tag{WCP1}
\]
Adding the exact radial variance gives the combined lower
bound consisting of the right side plus \(\ell^2 E/2\),
by its pair representation.

To prove (WCP1), use the common kernel \(k_{\kappa_*}\)
on \(J\times J\). Call a radius bad if at least one of
its labels is at angular symmetric difference at least
\(\epsilon\ell\) from every same-width arc. Write
\(\chi(R)\) for its indicator. The total individual
self deficit on a bad radius is at least \(b_0 k_0\ell^2\).
Indeed if its scalar mismatch is at most \(\ell/8\), use
the fitted-arc quadratic inverse (FS4). For larger
mismatch the bound (NC5) is at least
\(k_0\ell^2/(192\pi^2\,160^4)>b_0 k_0\ell^2\).
[Short-kernel self inverse (NC5)](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md#an-algebraic-inverse-estimate-for-angular-rearrangement)
· [Fitted-arc inverse (FS4)](THREE_CELL_FRAGMENTED_ANGULAR_NOISE_SCALE.md#quadratic-self-loss-after-fitting-the-arc)

For a pair with \(|p(R)-p(S)|\le\tau\ell\), self-adjoint
polarization of the common positive semidefinite kernel bounds
the pair deficit below by half the sum of the two self deficits
minus \(k_0|p(R)-p(S)|^2/2\).
The last bound is the energy of the differences of the centered
comparison arcs: each difference has \(L^1\) norm equal to
the width difference, and the kernel is bounded by \(k_0\).
If either radius is bad, this gives a pair deficit at least
\[
                 \frac{b_0}4 k_0\ell^2(\chi(R)+\chi(S)).
\]
When neither radius is bad the same bound follows from
nonnegative rearrangement deficit.

On a good radius round each fitted arc collection to one
consecutive partition of the same widths with sum of
label symmetric differences at most \(9\epsilon\ell\).
To see this, order the fitted centers cyclically. Overlap
of two fitted intervals is at most half the sum of their
mismatches because the actual labels are disjoint.
The sum of the negative deviations of the three center gaps
from their consecutive values is at most the sum of the
three mismatches. Choose the rotation of the consecutive
template so that the median center offset is zero. Then the
sum of the absolute offsets is their range, bounded by that
same sum of mismatches. Translating arcs doubles this offset
bound and proves the stated rounding estimate.
The widths preclude containment since its overlap would exceed
the mismatch bound.
[Consecutive rounding in (TWA2)](THREE_CELL_TWO_TYPE_GROUPED_ANGULAR_PENALTY.md#an-explicit-penalty-for-ordinary-angular-sources)

For a good-good pair with \(|p(R)-p(S)|\ge\ell\),
the rounded arc pair has deficit at least \(k_0\ell^2/2560\)
by (FS2). Returning to the original pair costs at most
\(9\epsilon\ell\): changing either ordinary coloring changes
the agreement by at most half its sum of label symmetric
differences. Since \(k_0\ell\ge1/(4\pi)\), the actual pair
deficit is at least \(k_0\ell^2/5120\).

The near- and separated-width pair sets are disjoint.
Let \(G\) be the probability of good-good separated pairs
and \(B=\int_J\chi(R)n(R)d\mu(R)\).
Symmetry of the Gaussian pair law and the extraction give
\[
 I_\rho(p)-S_\rho(A)\ge\beta k_0\ell^2(G/5120+(b_0/2)B).
\]
If \(G\ge E/2\) this gives the first term in (WCP1).
Otherwise the separated pairs with at least one bad radius
give \(\int_J\chi(R)s(R)d\mu(R)\ge E/4\), by the same
symmetry. By Cauchy--Schwarz,
\((\int_J\chi s)^2\le B M\). This gives the second term
and concludes the proof.

## Scaling and scope

As a simple application of the collision denominator, if
the receiving pair law on the selected block is independent,
a covering of the range of the widths by \(K\) disjoint bins
of diameter at most \(\tau\ell\) gives \(M\le K\) for the
normalized block law. Indeed the neighbor probability for a
width in a bin is at least its bin mass. In a one-dimensional
profile range of diameter \(A\), \(K\) can be taken
\(O(1+A/(\tau\ell))\). This is a quadratic rare-mass penalty
with the correct inverse-amplitude scaling whenever
\(A\gg\ell\).

For the moving annulus, take \(J=[1,1+\sigma]\) and
\(\kappa_*=\rho(1+\sigma)^2/\sigma^2\), so \(\ell\)
is comparable to \(\sigma\) and \(\beta\) is bounded below.
The conditional radial density within the annulus is comparable
to \(1/\sigma\). To see this, rewrite the Rice density as
\[
 p_R(S)=\frac{S}{\sigma^2}\,
          e^{-(S-\rho R)^2/(2\sigma^2)}
          \frac1{k_{\rho RS/\sigma^2}(0)}
\]
and use \(|S-\rho R|\le 2\sigma\) and the peak estimates.
Thus the conditional radial law on this annulus is comparable
to its normalized Gaussian radial marginal.
The lost-width probability \(E\) has order \(w\sigma\).
For a rare width at amplitude in \([a,2a]\) with \(a\gg\ell\),
the neighbor amplitude interval has length comparable to
\(\tau\ell\), including at endpoints. The three rare
directions stay separated by more than \(\ell\).
Hence \(n(R)\) is comparable to \(w\tau\ell/a\) at rare
radii, while \(s(R)\) is comparable to one there.
For the majority width, \(n(R)\) is comparable to one
and \(s(R)\) to \(w\). With the fixed proof constants,
\(M\) is therefore of order \(\sigma a/\ell\).
The angular term of (WCP1) has order \(w^2\sigma^3/a\),
matching the order of the moving-annulus angular upper bound.

The absent-label core of the stored \(0.9613\) aligned
obstruction remains outside the width hypotheses. The quantitative
comparison on that profile uses the separate [two-slice
extraction](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md#the-refined-witness-and-a-shared-radial-correction).


## Bounds from radial and width bins

Let \(J\subset[a,b]\) have positive radial mass, where \(0<a<b\).
In this section \(\mu_J=\mu(\,\cdot\cap J)/\mu(J)\). The
Gaussian conditional law on \(J\) has density with respect to
\(\mu_J\) between
\[
 c_J=\frac{\mu(J)}{6\sigma^2\max(1,\sqrt{\rho b^2/\sigma^2})}
        \exp\!\left(\frac{a^2}{2}-\frac{(b-\rho a)^2}{2\sigma^2}\right),
 \qquad
 C_J=\frac{\mu(J)}{\sigma^2\max(1,\sqrt{\rho a^2/\sigma^2})}
        \exp\!\left(\frac{b^2}{2}\right).
\]
Divide the Rice density above by \(S e^{-S^2/2}/\mu(J)\) to
obtain the bounds. Use the same peak estimates for
\(\kappa\ge1\) and \(1\le k_\kappa(0)\le e\) otherwise. For
\(R,S\in[a,b]\), \(|S-\rho R|\le b-\rho a\).

Partition the width range on \(J\) into finitely many disjoint
bins \(U_j\) of diameter at most \(\tau\ell\). Put
\(p_j=\Pr_{\mu_J}(p(R)\in U_j)\). Let \(D_j^+\) contain those indices \(k\) for which
\(\sup_{u\in U_j,\,v\in U_k}|u-v|\ge\ell\), and \(D_j^-\)
those for which the corresponding infimum is at least \(\ell\). Empty bins may be omitted. For
\(p(R)\in U_j\),
\[
 n(R)\ge c_J p_j,\qquad
 c_J\sum_{k\in D_j^-}p_k\le s(R)\le C_J\sum_{k\in D_j^+}p_k .
\]
Integrating over each bin gives
\[
 E\ge\mu(J)c_J\sum_j p_j\sum_{k\in D_j^-}p_k,\qquad
 M\le\frac{\mu(J) C_J^2}{c_J}
           \sum_{j:p_j>0}\left(\sum_{k\in D_j^+}p_k\right)^2 .
\]
These estimates use the actual Gaussian pair law, with no
conditional independence requirement. Bounds on disjoint radial
pair blocks \(J\times J\) can be summed because the omitted angular
loss and radial variance are nonnegative on every remaining pair.
