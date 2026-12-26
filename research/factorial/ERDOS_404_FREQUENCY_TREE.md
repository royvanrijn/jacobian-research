# Locating the Fourier terms that could cancel a prescribed factorial sum

At \(p=257\), one can keep a subexponential number of the actual
frequencies, find them without scanning the group and bound the
**absolute sum** of everything discarded. This holds at every
divisible boundary. One version tests a binary law giving every
mask positive probability. Another tests the conditional high
digits after matching an arbitrary coarse target, using the earlier
all-divisible covers. In both tests a sufficiently positive answer
gives an actual binary witness. The sign of the retained sum at
arbitrary depth remains open.

The key is to bound a fractional moment at **every node depth**
of the frequency tree. This makes the list searchable. An upper
bound on the number of large terms at the final level alone would
not do that. For comparison, the
[linear diameter](ERDOS_404_TERMINAL_MASK_DIAMETER.md) controls
the gap at individual characters. The last section below turns
that input into a bound for the joint weight of very small phases.

## A searchable spectrum at the actual boundary

Use the [sliding-level notation and estimates](ERDOS_404_SLIDING_LEVELS.md).
In particular \(p=257,\ J(n)=v_p(n!)\), \(R=19\cdot2^i\),
\(R\le r<2R,\ a=\lfloor R/2\rfloor,\ W=p^a\). Fix any positive
\(N\) divisible by \(p^r\) and put
\[
 A=N-W,\qquad D=J(N-1)-J(A),\qquad F=D+r,\qquad Q=p^F.
\]
Use the actual weights \(w_n=n!/A!\bmod Q\) for \(A\le n<N\).
The input \(N\bmod Q\) suffices to compute them. At \(N\) truncate
the final jump to \(r\), even if \(v_p(N)>r\). No other jump
exceeds \(a\). Write \(e(x)=\exp(2\pi i x)\), and let
\(\widehat\rho(k)=\mathbb E_\rho e(kX/Q)\) for a random sum \(X\).

In every layer use all eight disjoint 29-site templates of the
sliding-level proof. Choose the mixed Taylor label at zero uniformly.
Here we choose **uniformly among all masks with that label**, so
every binary mask on the template has positive probability.
Use independent fair bits on the remaining sites. All these
choices are independent between templates and layers.
Call the resulting law \(\rho\). The moving-cut and sublinear
cost proofs apply verbatim to this distribution. Indeed each
label is populated, and one may sample the representative of
every label in advance, independently of the layer start.
The upper bound on the averaged square for an ordinary step
then follows by convexity. The singleton probability used later
in the sliding-level proof is unnecessary for that cost bound.

Take the nonnegative digit costs \(b_t\) in the
[sliding estimate (2)](ERDOS_404_SLIDING_LEVELS.md#counting-expensive-digits-inside-an-actual-interval)
for this choice, with \(B=\sum b_t=O_p(a^2W^{43/64})\).
They are computable with rational arithmetic. Each local test
uses at most \(a\) layers at modulus at most \(p^a=W\), and
uses the difference of two normalized collision counts.
The enumeration within a single layer costs a constant depending
only on \(p\). This is an asymptotic complexity statement.

**Theorem (Fractional Fourier mass on every prefix of the frequency tree).**
For any aligned physical subinterval \(I\) of the window, use
its starting factorial as unit and its own precision \(d\), the
sum of its jump lengths with the truncation above. Denote the
template amplitudes in absolute value by \(f_{i,I}(k)\).
Put \(B_I=\sum_{t\in I}b_t\), where \(t\in I\) means a digit
paid by the layers of \(I\). Then
\[
 \sum_{k\bmod p^d}|\widehat\rho_I(k)|^{1/4}
 \ \le\ \sum_{k\bmod p^d}\prod_{i=1}^8 f_{i,I}(k)^{1/4}
 \ \le\ p^{a+B_I}.                                                   \tag{1}
\]
Indeed each template has \(\sum_k f_{i,I}(k)^2=C_d\le p^{a+B_I}\).
At the initial \(a\) levels each normalized collision ratio
is at most \(p\). Later its logarithm to base \(p\) is at most
the clipped relative increment, since \(\log p>1\).
Now apply Hölder with eight equal exponents.

For \(0\le l\le d\), a node \(v\bmod p^l\) fixes the **low**
frequency digits. Retain the suffix of whole layers whose
weights in the units of \(I\) are divisible by \(p^{d-l}\).
Their Fourier product in absolute value, including any fair
bits in those layers, is denoted by \(P_l(v)\). This product
is independent of the unspecified frequency digits. It decreases
weakly along paths and equals \(|\widehat\rho_I|\) at the leaves.
If the visible suffix has precision \(d'\), then \(0\le l-d'\le r\).
This holds for the empty suffix too, since every jump is at most
\(r\). Its local Fourier numerator is \(v\) times a unit modulo
\(p^{d'}\), repeated \(p^{l-d'}\) times. Thus
\[
                       \sum_{v\bmod p^l} P_l(v)^{1/4}
                             \le p^{r+a+B_I}.                        \tag{2}
\]
These two estimates use no smaller binary covers.

**Corollary (A signed test at a prescribed target with a uniform tail error).**
For \(L\ge1\) integral, the normalized mass
\(M_I(y)=p^d\Pr_{\rho_I}(X=y\bmod p^d)\)
can be computed to absolute error \(p^{-L}\) in
\[
           p^{O_p(a+B_I+L)}\,\operatorname{poly}(W+L)               \tag{3}
\]
bit operations after the costs are computed. One list of frequencies
works for all \(y\) on this interval. In the whole window, take
\(L=O(a^2W^{43/64})\). The exponent in (3) is then sublinear in
\(W\), whereas \(\log_p Q=\Theta_p(W)\).

Here are explicit pruning and precision rules. Let
\(H=\lceil a+B_I\rceil\) and \(t=4(H+L+1)\).
Descend from the root, evaluating \(P_l\) to absolute error
at most \(p^{-t}/8\), discarding nodes of approximate value
at most \(p^{-t}/2\). Every discarded leaf or descendant has
amplitude at most \(p^{-t}\), so the entire discarded absolute
mass is at most
\[
                     p^{H-3t/4}<p^{-L}/4                           \tag{4}
\]
by (1). Every retained node has amplitude at least \(p^{-t}/4\),
so there are at most \(2p^{r+H+t/4}\) at each depth by (2).
Each has at most \(p\) children. At the retained leaves the sum
to compute is
\[
               \sum_k e(-ky/p^d)\widehat\rho_I(k).
\]
Preserve its phases. For example, compute each complex summand
to error \(p^{-(L+d+2)}\) and add with exact rational arithmetic
on a common dyadic grid. Even \(p^d\) such errors are harmless.
Polynomial precision and time per evaluation suffice. Reduce
all exponential arguments modulo one first, approximate the
unit circle values by rational enclosures using the exponential
series on a bounded interval and round outwards. A product of
unit-bounded factors has error at most the sum of factor errors
if both products use factors of modulus at most one, or at most
\(\exp(\sum\mathrm{errors})-1\) otherwise. This also handles a
node on the pruning threshold. No distinction between equality
and an arbitrarily close transcendental approximation is required.

In particular, at a missed target the retained nonconstant terms
must sum to within \(p^{-L}/4\) of \(-1\) before rounding.
A sufficient all-target test is that their absolute sum plus (4)
is less than one. This can be inconclusive. The signed test only
needs the corresponding sum at the requested target.

There is a useful distinction between the energy at a prescribed
jump and the energy at the **first loss of probability**. Put
\(m_j=p^j\Pr_\rho(X=y\bmod p^j)\) with \(m_0=1\). If \(y\)
is missing, let \(j\) be the first index with
\(m_j<p^{-L}2^{-j/F}\). Then \(m_{j-1}\ge p^{-L}/2\) and
\[
 m_{j-1}-m_j\ \ge\ (1-2^{-1/F})p^{-L}/2\ \ge\ p^{-L}/(4F).
\]
The last inequality uses concavity of \(1-2^{-x}\) on \([0,1]\).
The difference comes entirely from characters of exact order
\(p^j\). By (1), at least one such character has magnitude
\[
      |\widehat\rho(k)|\ \ge\
             \big(p^{-L-H}/(4F)\big)^{4/3}.
\]
Indeed factor out the largest three-quarter power on that shell.
In each template the empty mask and each singleton have mass
at least \(\delta=1/(p^3 2^{29})\). Both orders of each such
pair contribute to \(1-|\widehat\rho_{\rm template}|^2\),
giving a lower bound of \(4\delta^2\) times the sum of their
individual sine-squared energies. The fair bits have squared
amplitude one minus their energy. Multiplication therefore gives
\[
  \sum_{n=A}^{N-1}\sin^2(\pi k w_n/Q)
                = O_p(a^2W^{43/64}+L).
\]
This improves the exponent at the first loss. It applies to a
fine character above a specified coarse precision \(d_0\) if
the preceding tests through \(d_0\) stayed above their thresholds.
Plain binary coverage through \(d_0\) does not imply that extra
probability hypothesis. One may search the order-\(p^j\) terms
with the same tree, increasing the accuracy to account for \(4F\).


## Extracting witnesses and conditioning on the label

**Theorem (Binary witness or certified small representation mass).**
Given \(y\bmod Q\) and an integer \(L\ge1\), in time
\[
           p^{O_p(a^2 W^{43/64}+L)}\,\operatorname{poly}(W+L)
\]
one can either return a binary witness of \(y\) or certify that
\(Q\Pr_\rho(X=y)<p^{-L}\). The second outcome includes genuine
holes and possibly attainable targets. The entire set of targets
with the second outcome has \(\rho\)-probability at most \(p^{-L}\).
There is no uniform-count assertion about that set.

Partition the window into \(m\) successive intervals of at most
\(p\lceil W^{43/64}/p\rceil\) sites, taking maximal intervals
except possibly the last. Then \(m=O(W^{21/64})\). For the
\(i\)-th interval of precision \(d_i\), any specified residue
has probability at most \(p^{-d_i}U_i\), where
\(U_i=p^{\lceil a+B_{I_i}\rceil}\), by (1) and inversion.
Consequently
\[
                U=\prod_i U_i\le p^{m(a+1)+B}.
\]
It is essential here that disjoint intervals charge disjoint
sets of the **same** digit costs.

At a step let \(M\) be the current normalized mass of the
requested residue on the entire remaining suffix. Enumerate
all masks \(v\) of the next interval whose value matches through
its \(d_i\) digits. For each, the new request on the remaining
suffix is obtained by subtracting its **actual** value, dividing
by \(p^{d_i}\) and removing the unit of the change of factorial
normalization. If \(M_v\) is the corresponding normalized mass,
\[
              M=p^{d_i}\sum_{v\ {\rm matching}}\Pr(v) M_v
                \le U_i\max_v M_v.                                \tag{5}
\]
Evaluate the \(M_v\) to error at most
\(\epsilon=p^{-L}/(8mU)\) by (3), rounding the required
number of digits up. Take the largest approximation. If
\(M_{\rm initial}\ge p^{-L}\), after \(j\) steps the true
remaining mass is at least
\[
          M_{\rm initial}/(U_1\cdots U_j)-2j\epsilon>0 .
\]
Thus one never runs out of matching masks. At the empty suffix
the normalized mass is one. If the search runs out, the stated
small-mass conclusion follows by contraposition. Recheck any
returned sum by integer arithmetic modulo \(Q\).
Enumeration of all the masks in one interval fits the time
budget, since \(\log_p(1/\epsilon)=L+O_p(a^2 W^{43/64})\).
The probability assertion follows by adding the small-mass bound
over at most \(Q\) targets. No typical-boundary hypothesis enters.

For the matched test use instead the
[three menus and disjoint payment](ERDOS_404_SLIDING_LEVELS.md#a-binary-test-at-a-first-failed-depth).
Suppose the binary covers through \(s=R-1\) hold at all divisible
boundaries with those width caps. The first block thus uses
the [base through eighteen](ERDOS_404_DEPTH18_UNIFORM.md).
Write \(q=p^{D+s},\ h=r-s\), so \(Q=qp^h\).
Let \(u\) be the number of good intervals and \(g\) the total
number of coarse digits in bad intervals of the partition there.
Use the law of that proof on good intervals, and independently
on each bad interval choose one witness uniformly by its coarse
label. Denote the resulting full law by \(\lambda\).
The bad intervals include the terminal interval with the last
\(h\) digits left unprescribed. For \(b\bmod q\) use the
canonical integer representative and write
\[
             \mu_b(z)=\Pr_\lambda(X=b+qz\mid X=b\bmod q).
\]

**Theorem (A short signed spectrum for the actually matched high digits).**
For any prescribed \(b\), all the \(p^h\) values of
\(p^h\mu_b(z)\) can be enclosed to additive error \(p^{-L}\),
and actual witnesses returned for all \(z\) with
\(p^h\mu_b(z)\ge p^{-L}\), in time
\[
              p^{O_p(a^2W^{59/64}+L)}\,\operatorname{poly}(W+L).
\]
The same sparse list tests every label. In particular at \(r=R\)
there is just one remaining digit. If a digit is missed, the
signed sum on the list below must cancel its constant contribution
at the prescribed label up to the stated error.

Indeed let \(U_b=q\Pr_\lambda(X=b\bmod q)\). The good-interval
pair bound and the bad-interval uniform choices give \(U_b\ge2^{-u}\).
We will also approximate this number to control division. The normalized identity is
\[
          p^h\mu_b(z)=1+
          \frac{\sum_{p^h\nmid k} e(-k(b+qz)/Q)
                                   \widehat\lambda(k)}{U_b}.        \tag{6}
\]
The denominator is the sum on \(p^h\mid k\) with the same phase.

For clarity, read the tree in whole **intervals**, starting at
the terminal end. On a good interval the local sum of fourth
roots of absolute amplitudes is at most \(3/2\), by Hölder and
the local bounds \(C_d\le3/2\). At each exposed suffix frequency,
the sum over all its lifts through the next earlier good interval
is also at most \(3/2\) times the previous fourth-root mass.
To justify this at a shifted frequency, for a template with
local sum \(V\), sum its squares on that coset. Orthogonality
gives
\[
 \sum_{j\bmod p^d}\left|\mathbb E e\big((j+\alpha)V/p^d\big)\right|^2
  =p^d\mathbb E\big[1_{V=V'\bmod p^d}
                            e(\alpha(V-V')/p^d)\big]\le C_d
\]
for every real \(\alpha\). The normalization unit permutes the
integer lifts. Hölder again applies. On a bad interval of coarse
precision \(d\) just count \(p^d\) lifts, charging \(p^h\)
extra at the terminal end. Hence at every interval boundary the
sum of the fourth roots of the partial products is at most
\[
                        p^{g+h}(3/2)^u .                          \tag{7}
\]
The same estimate holds starting with any suffix of intervals.

Use (4) with \(H=g+h+u\), testing only these interval boundaries.
The largest branching cost is \(p^{O_p(a^2 W^{59/64})}\) since
the total bad length is \(O_p(a^2 W^{59/64})\), each good length
is at most \(2p^{\lfloor a/4\rfloor}\), and \(u\le W^{3/4}p+1\).
The partition, including the rational start tests up to \(a\),
can be constructed within this bound. Bad sections may even
be built by exhaustive search. For bounded initial scales the
all-bad convention in the placement proof is allowed.

Compute the normalized full mass and \(U_b\) to absolute error
\(p^{-(L+h+u+3)}\). Since the ratio of full mass to \(U_b\)
lies in \([0,p^h]\), division gives the asserted accuracy.
Equivalently, (6) can be tested using the retained fine terms
and an enclosure of \(U_b\). For extraction start (5) with
threshold \(2^{-u}p^{-L}\), using the good and bad intervals
themselves, with \(U_i=3/2\) for good intervals and \(1\) for
bad ones except \(p^h\) on the last. The product is at most
\(p^h(3/2)^u\). This proves the time and witness bounds.

For example, write the resulting nonnegative upper bounds on
\(\mu_b\) as \(v_z\). The rational test
\(\sum_z v_z^2<1/(p^h-1)\) certifies all digits by Cauchy–Schwarz.
With \(h=1\) this is the proposed threshold \(1/256\).
Small positive intervals may instead certify support directly.
Nothing here bounds the signed sum in (6) away from cancellation
for every \(b\).


## Joint weight of the very small phases

Here is a separate estimate for the surviving frequencies. It is
useful also on a short terminal interval, where a binary section
may be unavailable. The matrix idea is related to the nuclear
norm lower bound for real Hilbert space factorizations in
[Matoušek, Nikolov and Talwar, Theorem 2.4](https://arxiv.org/pdf/1408.1376).
We give the complex character argument directly.

**Lemma (Weighted orthogonality for a bounded correction).**
Let \(G=\mathbb Z/m\), and suppose \(v_1,\ldots,v_n\in G\)
represent every \(x\in G\) by integer coefficients \(c(x)\)
in a Euclidean ball of radius \(B_0\) about a common real center.
Define
\[
  \Delta(k)=\sum_j\|kv_j/m\|^2,\qquad
  E(k)=\sum_j\sin^2(\pi k v_j/m)
\]
where the double bars mean distance to the nearest integer.
For every \(\tau>0\),
\[
 \sum_k e^{-\tau E(k)}
 \le \sum_k e^{-4\tau\Delta(k)}
 \le \exp(\pi^2 B_0^2/\tau),\qquad
 \#\{k:E(k)\le T\}\le\exp(2\pi B_0\sqrt T).                       \tag{8}
\]
To prove this, let \(d(x)\) be the coefficients minus the center
and \(\theta_k\) the vector of centered phases \(kv_j/m\).
The functions \(h_k(x)=e(\theta_k\cdot d(x))\) are the characters
up to constant phases, hence orthonormal for uniform \(x\).
On the direct sum of tensor powers, including degree zero, put
\[
 V(x)=\bigoplus_{j\ge0}\frac{(\pi d(x)/\sqrt\tau)^{\otimes j}}{\sqrt{j!}},
 \qquad
 Z(k)=\bigoplus_{j\ge0}\frac{(2i\sqrt\tau\,\theta_k)^{\otimes j}}{\sqrt{j!}}.
\]
Their bilinear pairing is \(h_k(x)\). Pair
\(\mathbb E_x\overline{h_k(x)}V(x)\) with \(Z(k)\). The result
is one, so the squared norm of the expected vector is at least
\(1/\|Z(k)\|_2^2=\exp(-4\tau\Delta(k))\). Summing those norms
and applying Parseval coordinatewise gives at most
\(\mathbb E\|V(x)\|_2^2\le\exp(\pi^2B_0^2/\tau)\).
The series of squared norms converge absolutely.
Use \(E\ge4\Delta\), then optimize in \(\tau\) to obtain the
count, with a limit at \(T=0\).

**Corollary (A polynomial moment bound including all aliases).**
At every \(p^r\)-divisible endpoint \(N\) with \(r\ge18\), take
the short width \(L_r\sim r/\log_p r\) and bound \(K_r\le400r\)
of the [unconditional diameter theorem](ERDOS_404_TERMINAL_MASK_DIAMETER.md#choosing-the-width).
In the units of its initial factorial let
\(m=p^{J(L_r-1)+r}\) and let \(\sigma\) be independent fair
binary choices on this interval. Write \(B_0=K_r\sqrt{L_r}/2\).
Then
\[
      \sum_{k\ne0}|\widehat\sigma(k)|^{2t}
          \le\exp(\pi^2 B_0^2/t)-1                               \tag{9}
\]
for every real \(t>0\). In particular
\(t>\pi^2 B_0^2/\log 2\) makes the whole sum less than one.
Under the smaller-cover hypotheses giving \(K_r\le2L_r-2\)
one may instead take \(t=O_p((r/\log r)^3)\).
At \(T=c/B_0^2\), at most \(\exp(2\pi\sqrt c)-1\)
nonprincipal characters have energy at most \(T\),
independently of \(r,N\).

Indeed the exact factorial recurrence in the diameter theorem
supplies representations with coefficients between zero and \(K_r\).
Center the cube at \(K_r/2\) coordinatewise. Apply (8) and
\(|\widehat\sigma(k)|^2=\prod_j(1-\sin^2(\pi k v_j/m))\le e^{-E(k)}\).
Using just the earlier pointwise gap and the number of characters
would cost an extra factor of order \(r\) in the moment threshold.

There is also a version with arbitrary compatible earlier carries.
After fixing their lower label, let \(\eta\) be any law of their
relative values in the short interval's units. At \(t\ge1\),
Hölder gives the single-use estimate
\[
 \sum_{k\ne0}|\widehat\eta(k)\widehat\sigma(k)|
 \le (\exp(\pi^2 B_0^2/t)-1)^{1/(2t)}
     \left(\sum_{k\ne0}|\widehat\eta(k)|^{2t/(2t-1)}
     \right)^{1-1/(2t)} .
\]
This need not be small. The high moment in (9) is an analytical
quantity. Physically adding independent copies of these masks
could reuse factorials. In particular (9) gives no bound below
one for the single-use error in (6).

## Exact small tests and open step

From the repository root run

    python3 research/factorial/verify_erdos404_frequency_tree.py

The checker uses Python 3.12.3 and the standard library. On small
factorial windows it compares the signed spectra with exhaustive
counts, tests suffix pruning with an exact majorant and replays
the extraction and the conditional normalization. The tests
include higher valuations. The small examples check the algorithms,
without extrapolating their mass or assuming the 257 templates at
small primes. For three layers of fair bits the internal replay
gave the following counts. Here \(N=p^r u\). An internal cut
discards a whole subtree before reaching its leaves.

| \(p\) | \(r\) | \(u\) | Witnesses out of all targets | Pruned leaves | Internal cuts |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 1 | 209 / 243 | 4 | 0 |
| 3 | 3 | 3 | 189 / 243 | 4 | 0 |
| 5 | 2 | 1 | 625 / 625 | 152 | 2 |
| 5 | 3 | 1 | 3121 / 3125 | 374 | 12 |
| 5 | 3 | 5 | 3125 / 3125 | 400 | 10 |

The small checker budgets the discarded mass directly by the
number of leaves below each cut times its amplitude bound.
The fractional moment is needed for the asymptotic search cost.

At 257 the outstanding issue is quantitative. At every prescribed
boundary one needs to rule out cancellation by the retained terms
of (6), or otherwise prove attainability of the required lift.
These bounds are subexponential in the **number of sites**. Since
\(W\) is exponential in the depth, even the reduced search can be
enormous. No finite bridge beyond eighteen is asserted.
