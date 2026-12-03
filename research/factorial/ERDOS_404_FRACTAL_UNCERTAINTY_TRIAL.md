# A p-adic uncertainty trial for the factorial carry bridge

Let \(p=257\). Use the
[resultant bridge](ERDOS_404_RESULTANT_BRIDGE.md#high-fourier-moments-on-frequency-prefix-classes)
and write its terminal group as \(G=\mathbb Z/Q\mathbb Z\),
\(Q=p^n\). Let \(\eta\) be the actual probability law on
compatible carries. A suffix auxiliary mask law \(\nu\)
has weights \(w(a)=|\widehat\nu(a)|^2\) in the
[compatible-witness test](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#simultaneous-witnesses-with-a-smaller-fine-palette).
The Fourier transforms of probability laws used here have
no factor \(Q^{-1/2}\).

Badalucco and Franchi's
[finite theorem and single-block argument](https://arxiv.org/html/2607.11534v2)
use the unitary Fourier matrix. Their Theorem 1.4 assumes
\(L\)-porosity of the two sets, namely that each residue ball at
depth \(j\le n-L\) has an unoccupied subball at depth \(j+L\).
The universal sampling principle in their Theorem 3.2 and
Corollary 3.3 gives injectivity on a transversal of a low
quotient. Proposition 3.6 yields strict contraction on
a fixed block, and Lemma 3.1 amplifies this across blocks.
For a projection onto a spectral set \(Y\), the conclusion
has the form
\[
   \sum_{a\in Y}|\widehat\eta(a)|^2
       \le Q\,\|\eta\|_2^2\,
            \|1_Y\mathcal F_Q1_{\operatorname{supp}\eta}\|^2.
\]
At the resultant scale \(|\operatorname{supp}\eta|=p^{o(n)}\),
so a unitary power saving alone need not beat the principal
term in the carry test.

## Physical porosity of actual carries

**Proposition (A porous resultant carry law).**
Under the hypotheses of the resultant bridge, one can
choose a carry law with \(1\)-porous support at all depths,
retaining \(\Omega_p(m)\) independent free bits in its
alias moment bound. This applies at every \(p^r\)-divisible
boundary allowed by the bridge and with its permitted
inherited deletions.

For any finite support \(S\subset G\), prune its digit tree
bottom-up, retaining the best \(p-1\) children at each node.
With \(\alpha=\log_p(p-1)\) the pruned support has size at
least \(|S|^\alpha\). For child counts \(n_1\ge\cdots\ge n_p\),
the induction uses
\[
                   \sum_{i<p} n_i^\alpha
                              \ \ge\ \bigl(\sum_i n_i\bigr)^\alpha .
\]
After normalizing the counts to sum one, the left side is
concave on the simplex of sorted counts. Its vertices have
equal mass on the first \(k\) coordinates for \(1\le k\le p\).
The inequality holds at each vertex and hence throughout the
simplex.

The bridge carries are injectively indexed by the original
\(n_f=\Omega_p(m)\) free bits. Thus the pruned family retains
at least \(2^{\alpha n_f}\) parameter vectors. For a fixed
\(c_p>0\) with binary entropy \(H_2(c_p)<\alpha\), this family
shatters at least \(c_p n_f\) coordinates for large \(n_f\).
Indeed the elementary shatter count bounds a family with no
shattered \(d\)-set by \(\sum_{j<d}\binom{n_f}{j}\).
That count follows by induction from the union and
intersection of the two families obtained after deleting
one coordinate. Keep a single porous carry for each
assignment of the shattered bits, with fair independent
probabilities on their assignments. In the resultant
moment proof the congruence still forces equality of the
full signed site-count vector. Equality on the independent
shattered coordinates therefore gives the same binomial
moment bound with their number in place of \(n_f\).
Every retained mask uses the original bridge allocation.

## The two-frequency test at the resultant scale

**Proposition (Actual porous carries can saturate a two-frequency Fourier minor).**
At \(N=p^r\), or at positive \(N\equiv0\bmod p^F\) with
\(F=J(W-1)+r\) in the original window normalization,
the actual resultant carry support admits two primitive
frequencies whose restricted unitary Fourier norm squared is
\((2-o(1))|\operatorname{supp}\eta|/Q\).
This holds for the porous carry law as well.

Use \(A=N-W\), the carry cut \(E\), \(D=J(E)-J(A)\)
and the unit \(U=(E!/A!)/p^D\).
For a carry \(y\) with mask sum \(S_y\) in the original units,
\[
   y-y_* \equiv -U^{-1}(S_y-S_{y_*})/p^D \pmod Q .
\]
At the first boundary the integer products give
\(\lvert S_y-S_{y_*}\rvert\le 2m p^{rm}\).
At the overdivisible boundary use the zero-specialized sums
modulo \(p^F\); their height is at most \(2m W^m\) and their
differences remain divisible by \(p^D\).
For any prefix \(t\bmod p^b\) that is a unit with \(b\le b_*\),
choose \(1\le u<p^b\) with \(Uu\equiv t\bmod p^b\) and
set \(a=Uu\bmod Q\).
All phases at \(a\), after removing the phase of \(y_*\),
differ from 1 by \(O(m p^{b+rm-F})=o(1)\).
Here \(rm=o(F)\) and \(b_*\le F/2\).

The two-row unitary Fourier minor for \(\{a,-a\}\) and
\(B=\operatorname{supp}\eta\) has squared norm
\[
    \frac{|B|+\left|\sum_{y\in B}e^{2\pi i(2a)y/Q}\right|}{Q}.
\]
This follows from its \(2\)-by-\(2\) Gram matrix. The phase
bound gives \((2-o(1))|B|/Q\), essentially its full
Hilbert–Schmidt norm squared. The two-frequency set is
\(1\)-porous. Thus even simultaneous porosity of these
two sets leaves no relative gain at these modes.

The coarse-uniform countermodel can also use this longer
actual bridge. For one remaining digit, start with the law
\(Q^{-1}(1-\Re e^{2\pi i a(x-y_*)/Q})\).
Move its mass at each \(y\in B\) to \(y+Q/p\).
The projection stays uniform. The carries are distinct modulo
\(Q/p\), so all destinations are outside their support. The aggregate absolute Fourier change
is at most \(O(|B|m^2p^{2(b+rm-F)})\).
Universal sampling gives no well-conditioned bound here:
the original three-mode polynomial is already uniformly
\(O(m^2p^{2(b+rm-F)})\) on the carry sample.
This example tests the linear coarse-law criterion. The
quadratic auxiliary test has a different principal threshold.

At \(a=Uu\) with \(|u|\le p^F/(24mp^{rm})\), the same
phase calculation gives \(|\widehat\eta(a)|\ge\cos(\pi/6)\).
Multiplication by the unit \(U\) preserves the digit tree.
Consequently this actual large-spectrum set projects onto
every residue at every depth up to \(F-O(rm)\).
It has no fixed-length porosity on that low-frequency
range, even within unit prefix classes after restricting
to primitive characters. This also applies to the porous
carry law.

There is also a countermodel for the quadratic test with
a porous spectral support. In the frequency coordinate
\(u=U^{-1}a\), take
\[
  \mathcal T=\Bigl\{\sum_{i=0}^{n-1}\epsilon_i p^i:
                                      \epsilon_i\in\{0,1\}\Bigr\},
  \qquad
  \nu(x)=\frac{\lvert\sum_{t\in\mathcal T}e^{2\pi itx/Q}\rvert^2}
                   {Q|\mathcal T|}.
\]
Transfer this law by the corresponding unit change in
physical coordinates. Its Fourier support is \(\mathcal T-\mathcal T\),
with balanced digits \(-1,0,1\). These digits are recovered
successively modulo \(p\), so the support is \(1\)-porous at
\(p=257\). A balanced vector with \(k\) nonzero digits
has squared Fourier amplitude \(4^{-k}\), by the exact
count of pairs in \(\mathcal T\).
Take a length \(s=F-O(rm)\) small enough that every balanced
vector in its first \(s\) digits belongs to the interval
where \(|\widehat\eta|\ge\cos(\pi/6)\). If the fine subgroup
has order \(p^h\), the fine weighted sum on these vectors
alone is at least
\[
             \frac34\bigl[(3/2)^s-(3/2)^{\max(s-h,0)}\bigr].
\]
This follows by summing \(4^{-k}\) independently in the
balanced digits. The subtracted vectors are precisely those
with all of their first \(h\) digits zero. Thus both porous
supports can coexist with a large weighted overlap. This
countermodel is a probability law, with no claimed factorial
mask realization.

The same height calculation gives a restriction on actual
auxiliary choices. At these special boundaries let every
auxiliary site lie between the carry cut and the first
\(\lfloor F/(2r)\rfloor\) sites after \(A\). After multiplication
by \(U\), their normalized mask values have integer
representatives of height at most \(p^{F/2+O(r)-D}\).
This follows from the literal factorial products at \(N=p^r\),
or from their exact polynomial specialization at zero
in the overdivisible case. As all sites are after the cut,
the representatives before normalization are divisible by
\(p^D\). The actual carry-minus-auxiliary support then lies
in an interval shorter than \(Q/p^h\) for \(h=O(\log r)\).
Its fine squared mass is exactly
\[
  \sum_{\chi|_H\ne1}|\widehat\eta(\chi)\widehat\nu(\chi)|^2
       =(p^h-1)(Q/p^h)\|\eta*\widetilde\nu\|_2^2
       \ge p^h-1 .
\]
Indeed its full and coarse collisions coincide. These actual
near-cut allocations therefore fail the strict quadratic
test even before weighting exceptions individually.

The full primitive spectrum of any rational mask law is
either entirely present or entirely absent: evaluation at
primitive roots of unity gives a Galois orbit. Fair-bit
mask laws at odd \(p\) have every Fourier coefficient
nonzero, since \(1+z\ne0\) for any odd-order root \(z\).
Thus the source theorem on hard spectral supports requires
a truncation and a weighted tail estimate in this application.

**Proposition (Sparse weighted tails do not follow from the low factorial units).**
At the same special boundaries, there are fair-bit
surrogate suffix laws with the actual valuation profile
and with a growing number of correct low unit digits.
They have only \(\exp(O_p(r))\) designated exceptional
frequencies, with aggregate squared Fourier mass
\(\exp(-\Omega_p(r))\) outside that set. Nevertheless
the actual carry-minus-surrogate support lies in a single
integer interval shorter than the coarse modulus, in the
unit coordinate used above. Its fine squared mass is
at least \(M-1\) for \(M=p^h\), \(1\le h\le\lceil\log_p r\rceil\).

Write \(L=N-E\) for the number of suffix sites, and
\(e_i\) for their actual factorial valuations in suffix units,
indexed by \(0\le i<L\).
For \(p^r\mid N\) and \(L<p^r\),
\(e_i=J(L-1)-J(L-i-1)\) and \(n=J(L-1)+r\).
Work in the unit coordinate \(x\mapsto Ux\).
Independently choose each surrogate \(w_i\) positive and at
most \(Q/(8ML)\), with \(v_p(w_i)=e_i\) and with its
unit equal to the genuine unit in this coordinate modulo
\(p^T\). Take
\(T=r-\lceil\log_p(64ML)\rceil\), which tends to infinity
in both width envelopes. The candidates are a progression
of step \(p^{T+e_i}\) and have cardinality at least
\(p^{n-T-e_i}/(16ML)\).
Hence their geometric sum shows that
\(\mathbb E\cos^2(\pi a w_i/Q)\le3/4\) whenever the
centered residue of \(a\) modulo \(p^{n-T-e_i}\)
has magnitude at least \(32ML\).

Let \(d(a)\) count the \(k\) in \(1\le k\le n-T\) for which
the centered residue modulo \(p^k\) reaches that threshold.
These are the last \(d(a)\) digit depths since centered
distance is nondecreasing. All sites with \(e_i<d(a)\)
therefore have the expected contraction. By the digit-sum
formula \(e_i\le i/(p-1)+r\), so there are at least
\((p-1)\max(0,d(a)-2r)-O_p(1)\) such sites.
The number of \(a\) with \(d(a)=d\) is at most
\((64ML+1)p^{T+d}\), by the centered residue at depth
\(n-T-d\). The expected squared mass outside
\(\{a:d(a)\le4r\}\) is bounded by the geometric series
\[
  (64ML+1)p^T(3/4)^{-2r(p-1)-O_p(1)}
       \sum_{d>4r}\bigl[p(3/4)^{p-1}\bigr]^d
      =\exp(-\Omega_p(r))
\]
at \(p=257\). Thus a deterministic selection with this bound
exists. The exceptional set has at most \(\exp(O_p(r))\)
points.

All surrogate masks lie in an interval of length \(Q/(8M)\).
The actual carries, after the translation and unit change,
lie in an interval of length \(p^{O(rm)}=o(Q/M)\).
Hence their difference support has at most one element
per coarse label. Full and coarse collisions are equal.
Parseval gives fine squared mass at least \(M-1\), as claimed.
The surrogate preserves the elementary local congruences
at the growing precision \(T\). Its exact factorial
recurrence is uncontrolled.

## Conditional weighted contraction

**Proposition (Relative Fourier block contraction from conditional branching).**
For probability laws \(\mu,\omega\) on \(\mathbb Z/p^n\mathbb Z\),
define
\[
  K_{\mu,\omega}(y,x)=\sqrt{\mu(x)\omega(y)}e^{2\pi ixy/p^n}.
\]
Its Hilbert–Schmidt norm is one. At digit \(j\), let \(d_j(\mu)\)
be \(1\) minus the largest conditional collision probability of
that digit given any positive-mass prefix below it.
Then, with \(c_p=1-\cos(2\pi/p)>0\),
\[
 \sum_y\omega(y)|\widehat\mu(y)|^2
 \le \|K_{\mu,\omega}\|^2
 \le \prod_{j=0}^{n-1}
            \bigl(1-c_p d_j(\mu)d_{n-1-j}(\omega)\bigr)^{1/2}.
\]

The first inequality applies the matrix to \(\sqrt\mu\).
For the product bound, split \(n=k+\ell\), write \(x=a+p^k b\)
and \(y=t+p^\ell d\), and factor the kernel into the Fourier
kernels in \(b,t\) and \(a,d\), with a diagonal phase
\(e^{2\pi iat/p^n}\) between them.
Disintegrate the probability weights into marginal and
conditional laws. The resulting two operator norms are
bounded by the largest norms of
\(K_{\mu(b\mid a),\,\omega(t)}\) and
\(K_{\mu(a),\,\omega(d\mid t)}\), respectively.
Iterate with \(k=1\), which pairs reflected digit levels.
At one digit, write \(K=K_{\mu,\omega}\). Expanding the
trace gives
\[
  1-\operatorname{tr}((K^*K)^2)
  =\sum_{x,x',y,y'}\mu(x)\mu(x')\omega(y)\omega(y')
       \bigl[1-\cos(2\pi(x-x')(y-y')/p)\bigr].
\]
Since \(p\) is prime, each term with \(x\ne x'\) and
\(y\ne y'\) has the bracket at least \(c_p\).
The trace is an upper bound for \(\|K\|^4\), giving the
factor at this digit. Conditional branching on both sides
is the hypothesis that yields a relative gain. A singleton
side gives no gain, as in the two-mode test.

**Proposition (Exact weighted alias escape for a sparse actual suffix law).**
Choose compatible suffix sites with at most one site
at each factorial valuation, with independent fair bits.
Together their entire site pool must lie within the
inherited-deletion budget and avoid protected windows.
Write their actual normalized weights as \(w_j\) with
distinct valuations \(e_j\), \(0\le e_j<n\).
If \(b\le b_*\), put \(d_b=\#\{j:e_j<n-b\}\).
In any frequency prefix \(t\bmod p^b\) of positive spectral
mass, let \(\omega_t\) be the probability proportional to
\(|\widehat\nu|^2\) on that class. For the actual bridge
law and any \(k>1\) in its moment range,
\[
\begin{split}
 \omega_t\{|\widehat\eta|>e^{-\beta}\}
       &\le 2^{d_b}\,e^{2k\beta}
         \left(\binom{2k}{k}/4^k\right)^{n_f},\\
 \sum_{a\equiv t\bmod p^b}\omega_t(a)|\widehat\eta(a)|^2
       &\le 2^{d_b/k}\,
         \left(\binom{2k}{k}/4^k\right)^{n_f/k}.
\end{split}
\]

In fact \(w(a)=\prod_j\cos^2(\pi a w_j/Q)\).
The factor at valuation \(e_j\) depends on the frequency
digits only through digit \(n-1-e_j\), numbered from zero.
Summing the highest free digit averages its one possible
factor to \(1/2\), because the normalized unit is nonzero
modulo \(p\). Iterate down to the prescribed prefix.
Writing \(H_b=Q/p^b\), the exact spectral mass on that
class is \(H_b\,2^{-d_b}\) times the product of the
fixed factors. The conditional density relative to uniform
is therefore bounded by \(2^{d_b}\).
The two estimates are the bridge moment with Markov and
with Hölder, respectively.

When \(k=\lfloor n_f/r\rfloor\) and
\(d_b\le n_f\log_2(k+1)/4\), these give
\(\exp(-\Omega_p(rn_f))\) normalized exceptional weight
for \(\beta=O(r)\) and \(\exp(-\Omega_p(r^2))\)
normalized squared overlap. Their proofs apply equally
at higher-valuation boundaries. The site union in the
hypothesis gives simultaneous common witnesses by the
[block-aged deletion argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#shared-budgets-for-blocks-of-depths).
The same conditional estimates hold on multiplying the
spectral weight by any factor constant on the prefix.

There is a stronger squared-overlap estimate for this
particular actual law, with no sparsity cap on \(d_b\).
For \(s\ge0\), it gives
\[
 \sum_{a\equiv t\bmod p^b}\omega_t(a)|\widehat\eta(a)|^2
  \le \frac{1}{|\operatorname{supp}\eta|}
           \sum_{j\le s}2^j\binom{d_b}{j}+2^{-s}
\]
for the uniform carry law, including its porous version.
Indeed the variable part of the normalized spectrum, as
a density in the lift variable, is the product of factors
\(1+\cos(2\pi(t+p^b a')w_j/Q)\) with \(e_j<n-b\).
Its Fourier coefficients have magnitude \(2^{-u}\) on a
signed sum of Hamming weight \(u\) and are zero elsewhere.
The signed sums are distinct modulo \(H_b\): a difference
would have coefficients of magnitude at most two, and its
unique least valuation term is nonzero modulo the next
power of \(p\). This uses \(p=257\).
The actual carries are also distinct modulo \(H_b\) by the
resultant dissociation in units of the original window.
In the expanded weighted overlap, each carry has at most
\(\sum_{j\le s}2^j\binom{d_b}{j}\) other carries whose
difference projects to a signed sum of Hamming weight
at most \(s\). All other contributions are bounded by
\(2^{-s}\) in absolute value. Choosing
\(s=\lfloor c n_f/\log(2+n)\rfloor\) with small fixed
\(c>0\) gives \(\exp(-\Omega_p(m/r))\) for the normalized
overlap, uniformly over actual divisible boundaries and
allowed inherited deletions.

The exact mass formula explains the remaining restriction:
for the sparse law and \(b\le b_*\), the term
\(H_b2^{-d_b}\) can greatly exceed the reciprocal
overlap saving. The unrestricted product of unnormalized
terminal masses and conditional overlaps still needs a
bound with legal masks on intermediate suffix sites.


## Unnormalized mass of positive local alphabets

**Proposition (Exact digit mass for partial transversals).**
Let \(Q=p^n\), \(q=p^{n-h}\), and \(M=p^h\).
Use a product law \(\nu\) on disjoint actual blocks.
Block \(j\) has weights divisible by \(p^{e_j}\).
In its divided units choose a law \(\nu_j\) on local
mask sums and write \(\tau_j\) for its projection
modulo \(p^{d_j}\). The intervals of valuation digits
\([e_j,e_j+d_j)\) are ordered, disjoint, and below
\(n-h\). Then
\[
 \sum_{a\bmod Q}|\widehat\nu(a)|^2
       \le Q\prod_j\sum_b\tau_j(b)^2.
\]
Equality holds if each local support has at most one
representative per class modulo \(p^{d_j}\). In this
case the full mask-sum support is injective modulo \(q\)
and the unnormalized fine mass is exactly
\[
 \sum_{a: p^h\nmid a}|\widehat\nu(a)|^2
       =(M-1)q\prod_j\sum_b\tau_j(b)^2 .
\]

To prove the first bound, sum from the highest frequency digit
towards the lowest. At block \(j\), average over the
\(d_j\) frequency digits starting at \(n-e_j-d_j\) while
holding its lower frequency digits fixed. Later valuation
blocks do not depend on these digits. For a fixed value of
the lower digits, Parseval for the \(p^{d_j}\) possible
digit strings gives the sum of squared absolute values of
the phased masses within each local coarse class. The
absolute value of the mass in class \(b\) is at most
\(\tau_j(b)\) by the triangle inequality. If there is a
single local representative for that class, its modulus
is exactly \(\tau_j(b)\). Any gaps between the digit
intervals integrate without a new factor. This proves
the bound and its equality statement. For the fine-mass
identity, two different tuples of local representatives
differ on a first block. The difference there is nonzero
modulo \(p^{e_j+d_j}\), and all later weights are divisible
by that power. The coarse projection is therefore injective.
Parseval on the full and coarse groups gives the fine formula.

The [positive two- and three-digit alphabets](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#positive-local-alphabets-for-two-and-three-digits)
give exact local factors \(p^{-d_j}\) across their digit blocks.
A fixed cutoff on local coverage depth still leaves
exponential unnormalized mass. For example, at an aligned window
of width \(W<p^r\) preceding a \(p^r\)-divisible endpoint,
suppose partial transversals represent at most \(J\)
outgoing digits in each ordinary valuation layer, and use no
separate blocks for the excess. The interior jumps contribute
at least
\[
 \sum_{s>J}\left\lfloor\frac{W-1}{p^s}\right\rfloor
          = \frac{W}{p^J(p-1)}+O_p(r)
\]
unrepresented digits before any terminal cutoff of \(O(r)\)
digits. The sum follows by counting \(v_p(d)>J\) for
\(1\le d<W\) with their excess multiplicities. Keeping
fewer than \(p^{d_j}\) coarse classes only raises the mass
factor, since \(\sum_b\tau_j(b)^2\ge p^{-d_j}\).
For fixed \(J\) and exponential \(W\), the exact raw fine
mass is thus exponential in \(W\), while the square-root
resultant bridge has \(\log\) support of order
\(\sqrt{W/r}\). An estimate that controls only the normalized
weight of exceptions does not compare these quantities.
This calculation concerns the raw mass of the local
transversal product. The weighted overlap with the actual
carries remains a separate estimate.

**Proposition (A spare factorial attenuates a coarse transversal on each alias).**
In a local group of order \(Q_0=LH\), \(L=p^j\), let
\(\lambda\) be uniform on one legal mask value \(x_b\)
above each \(b\bmod L\).
Let \(d\) be the value of an independent spare site
whose valuation is \(e<j\), and take its fair-bit law
\(\rho\). For any prefix \(t\bmod H\), write
\[
 c_b=\frac{x_{b-\bar d}-x_b+d}{L},\qquad k=p^{j-e}.
\]
Using integer representatives, the \(c_b\) are integers.
Then
\[
 \sum_{a\equiv t\bmod H}|\widehat\lambda(a)\widehat\rho(a)|^2
   =1-\frac1L\sum_b\sin^2(\pi t c_b/H)
   \le 1-k^{-2}\sin^2\!\bigl(\pi t(d/p^e)/H\bigr).
\]

Indeed \(|\widehat\rho(a)|^2=(1+\cos(2\pi a d/Q_0))/2\).
Expansion and orthogonality in the \(L\) lifts give mass
one for the term \(|\widehat\lambda|^2\) by itself.
For the cross term the only surviving pairs are those with
\(x_{b'}+d-x_b\equiv0\bmod L\), which forces
\(b'=b-\bar d\). This gives the identity.
On each cycle of \(b\mapsto b-\bar d\) the terms \(x_b\)
telescope and \(\sum c_b=kd/L=d/p^e\).
The sine addition inequality followed by Cauchy–Schwarz
gives
\(\sin^2(\pi t(d/p^e)/H)\le k\sum_{\rm cycle}\sin^2(\pi t c_b/H)\).
Sum over the \(L/k\) cycles.

The bound applies to each disjoint valuation block when
summing actual frequency masses by digits, with the
appropriate unit rescaling of its prefix \(t\). It is
independent of which legal higher lifts the coarse
witnesses use. A spare late site of a tile whose outgoing
jump has size \(g\) has \(j-e=g\); its guaranteed factor
has coefficient \(p^{-2g}\). The product still needs a
bound on the phase losses along the weighted paths.

**Proposition (A spare factorial gives a controlled loss on a branching digit).**
Let \(P=p^j\), with \(p\) odd, and \(Q_0=PH\) with
\(p\mid H\). Suppose a tile in its local factorial units
has legal choices covering modulo \(pP\), and a disjoint
spare site of value \(d\) with \(e=v_p(d)<j\).
There is a choice of one legal representative \(x_b\)
over each \(b\bmod P\) such that every integer
\[
                       c_b=(x_{b-\bar d}-x_b+d)/P
\]
is a unit modulo \(p\). Moreover their residues include
each nonzero digit at least \(P/p\) times. This choice
does not depend on the entering Fourier prefix.

To construct the representatives, take one cycle of
\(b\mapsto b-\bar d\), of length \(k=p^{j-e}\).
Its \(c_b\bmod p\) must add to \(d/p^e\bmod p\).
Any list with that sum is possible: varying the next digit
of each \(x_b\) changes the list by a cyclic difference,
and cyclic differences give exactly the lists of sum zero.
Assign \(k/p\) copies of each nonzero digit. Their sum
is zero in \(\mathbb F_p\). Fill the remaining \(k/p\)
positions with nonzero digits whose sum is \(d/p^e\).
For a single position the prescribed sum is a unit.
For two or more positions choose all but the last two,
then write the remaining sum as the sum of two nonzero
digits, possible for every odd \(p\).
Do this on each cycle, and use the cover modulo \(pP\)
to realize the resulting \(x_b\). At \(p=257\), the
[robust parity alphabets](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#positive-local-alphabets-for-two-and-three-digits)
provide this freedom for \(j=1,2\), with \(e=0\) for any
spare site in their valuation layer. They work in the
terminal layer at every \(p^3\)-divisible endpoint after
up to 38 deletions in the parity bank.

Write \(\lambda\) for the uniform law on the \(x_b\)
and \(\rho_d\) for the fair bit on the spare.
In the alias of \(t\bmod H\) the squared mass of
\(\lambda*\rho_d\) is \(1-E(t)\), where
\(E(t)=P^{-1}\sum_b\sin^2(\pi t c_b/H)\).
For \(t=t_0+uH/p\), the uniform mean of \(E(t)\) over
\(u\in\mathbb F_p\) is exactly \(1/2\), since every
\(c_b\) is a unit. For two distinct digits \(u,v\),
\[
 E(t_0+uH/p)+E(t_0+vH/p)\ \ge\
            \Delta_p=\frac{p^2-1}{6p^2}.
\]
In fact \(\sin^2 x+\sin^2(x+y)\ge1-|\cos y|\).
The \(P/p\) occurrences of each nonzero digit give
a lower bound \(p^{-1}\sum_{l=1}^{p-1}(1-|\cos(\pi l/p)|)\).
Using \(1-|\cos(\pi x)|\ge 2\|x\|^2\) gives \(\Delta_p\).
For any distribution \(\kappa\) of the entering digit
the expected squared mass is therefore at most
\[
               1-\frac{\Delta_p}{2}
                       \left(1-\sum_u\kappa(u)^2\right).
\]
This follows by averaging the pairwise inequality over two
independent draws from \(\kappa\) and discarding the
nonnegative contribution of equal draws.

[Exact replay](verify_erdos404_branching_digit.py) reconstructs
one physical mask per coarse label after removing the first
38 offsets of either parity. For each of the two guard
precisions it checks all labels and their promoted unit
shifts using actual factorial weights at \(N=p^3\)
and \(N=p^5\). The replay illustrates the representative
selection; arbitrary deletions and the other boundaries
use the parity theorem.


**Corollary (A tail estimate suffices for transfer through branching pairs).**
Take disjoint coarse transversals on ordered valuation
digit blocks below a fixed alias cutoff. Use disjoint
pairs of consecutive, adjacent digit blocks, with a
spare as in the proposition in the lower-valuation
member of each pair. The positions of both members
must be wholly in the free lifts above the fixed alias.
A probability law on those lifts is obtained by the
no-spare squared Fourier product, normalized by its
alias mass. In increasing order of frequency digits,
each block is sampled conditionally using the squared
Fourier amplitudes of its own transversal. Orthogonality
makes these probabilities sum to one on the block;
digits in uncovered positions are uniform. Factors
whose digits are fixed by the alias are constants. If
the fixed alias ends within a block, first sample the
remaining digits of that block using its conditional
normalized squared amplitudes. Zero-mass aliases can
be discarded.

Within a pair, expose all but the highest digit of
the earlier sampled block. The distribution
\(\kappa\) of that last digit is now determined
conditionally on the exposed prefix. It is the last
digit of \(t\bmod H\) in the spare formula for the
next block by adjacency. Call a pair good on this
path if \(1-\sum_u\kappa(u)^2\ge\varepsilon\) at
that step, for fixed \(0<\varepsilon\le1\). Put
\(\delta=\varepsilon\Delta_p/2\).
If \(N_{\rm good}\) counts good pairs on the no-spare
path, the ratio of alias mass with spares to that without
spares is at most
\[
          (1-\delta)^T
         +\Pr_{\rm no\text{-}spare}(N_{\rm good}<T)
          \qquad(T\in\mathbb Z_{\ge0}).
\]
Indeed the squared factor of the spare in the pair
lies in \([0,1]\). Its conditional expectation given the
prefix is at most \(1-\delta\) on the good event, by
first integrating the lower-valuation block and then
the single entering digit. Prior spare factors are
determined by that prefix. Iterating conditional expectations
shows that the expectation of the product of spare factors
divided by \((1-\delta)^{N_{\rm good}}\) is at most one.
Split the expected product at the stated threshold.
The matrices and choices here apply to the actual legal
tile masks. The estimate needs a growing-depth bound
on low-good-count paths for an available allocation.


If the spare and transversal pools are also disjoint
from the actual intermediate strips, the path bound can
be inserted before taking their
[joint carry moments](#aligned-strips-in-the-intermediate-suffix).
For an alias \(t\), let \(U_t>0\) be the raw mass without
spares, \(A_t\) the upper bound above for its mass ratio,
and \(D_t\) the peak of its no-spare squared spectrum
divided by its mean. Write \(Z(a)\) for the actual joint
squared carry and intermediate-mask amplitude and set
\(M_{k,t}=\mathbb E_t Z(a)^k\) for the uniform moment on
the alias. Hölder gives the absolute bound
\[
  \sum_{a\ {\rm in}\ t}
       |\widehat{\lambda*\rho}(a)|^2 Z(a)
     \ \le\ U_t A_t^{\,1-1/k}
                   D_t^{\,1/k} M_{k,t}^{\,1/k}.
\]
Indeed the total post-spare mass is at most \(U_t A_t\)
and the weighted \(k\)-moment is at most
\(U_tD_t M_{k,t}\), since each spare modulus is at most
one. This keeps the gain from the branch loss without
asserting a separate density cap after normalization
by the smaller mass. To apply the overlap test one
must bound the sum over actual fine aliases and retain
the common witnesses for the participating masks.


**Corollary (Uniform primitive-alias contraction at the two-layer calibration).**
Take \(p=257\), \(h\ge2\), and a two-layer factorial window ending
at a positive endpoint divisible by \(p^{\max(3,h)}\),
in units of \((N-2p)!\) and at precision \(Q=p^{h+1}\).
Use two one-digit transversals, with the later layer
covering modulo \(p^h\) in its own units, and a disjoint
spare from the earlier layer. At every primitive prefix
\(t_0\bmod p^{h-1}\), their squared Fourier mass on
\(a\equiv t_0\bmod p^{h-1}\) is at most
\[
                        1-\tfrac38\Delta_p.
\]
The complete choice of masks is the same at all the
primitive prefixes for the given boundary and deletions.
The earlier layer allows any 131 removals, using the
robust two-digit cover on any 125 sites plus one spare.
The later layer allows any 132 removals for \(h=2\),
or any 38 in its selected parity for \(h=3\).
For \(2\le h\le8\) it also suffices to retain the
[uniform terminal one-layer cover](ERDOS_404_DENSE_PRIMARY_FIBRES.md)
through depth eight. Its masks still cover modulo \(p^h\)
at each \(p^h\)-divisible endpoint because the local factorial
products there agree modulo \(p^h\) with the specialization
at zero.

Use the earlier layer's cover to obtain the extra digit
for the spare construction. Choose the later witnesses
with values \(x_b=b+p^{h-1}b^2\bmod p^h\) in their own
units. The later embedding multiplies frequencies in
those units by a unit. Thus at a fixed primitive prefix
we may take that local frequency to be \(t+p^{h-1}u\)
with \(1\le t<p^{h-1}\) and \(p\nmid t\).
Its squared Fourier amplitudes over \(u\)
are the probabilities of the entering digit in the
branching estimate. Write \(\alpha=t/p^{h-1}\).
The transform is the normalized discrete Fourier
transform of
\(\exp(2\pi i(t b^2+\alpha b)/p)\) for \(b\in\mathbb F_p\),
using the representatives \(0,\ldots,p-1\).
The normalized transform of the quadratic factor has
absolute value \(p^{-1/2}\) in each slot: in its squared
sum, grouping pairs by their difference kills all
nonzero differences by orthogonality because \(2t\ne0\).

For the linear factor, subtract the nearest integer
from \(\alpha\) to permute the slots. The absolute
zero-slot amplitude is at most one. For the slots
indexed by \(\pm k\), \(1\le k\le128\), its geometric
sum and the inequality
\(|\sin(\pi y/p)|\ge 2\|y/p\|\) show that the
absolute amplitude is at most \(1/(2k-1)\).
The \(\ell^1\) mass of this transform is bounded by
\(1+2\sum_{k=1}^{128}1/(2k-1)<8\), a rational inequality.
Convolving the two transforms gives squared probability
at most \(64/257<1/4\) in every slot. Hence
\(1-\sum_u\kappa(u)^2>3/4\), and the spare bound proves
the claim. In this calculation each representative
is specified modulo the full local conductor of
its layer's branching rule. That freedom is available
here at the shallow conductor; it remains to bound
actual branching when the local conductor grows.


**Corollary (A plateau suffix law needs only a relative alias bound).**
Use the geometric width schedule and let \(s_i\) be
the earlier same-endpoint depth, \(h=r-s_i\).
In suffix units let \(P=p^e\) be the valuation cutoff at a
safe aligned start of that older terminal window of width
at most \(U_{s_i}\). Suppose an auxiliary law \(\nu\)
projects uniformly modulo \(P\) and its full site pool
is legal for simultaneous common witnesses at the coarse
precision \(Q/p^h\). Put \(b=\log_p(Q/P)\).
If the actual carry law has squared overlap at most
\(\exp(-c m/r)\), for a fixed \(c>0\), against the
normalized squared weights of \(\nu\) on every positive-mass
prefix \(t\bmod p^b\), then the palette-free test succeeds
for all sufficiently large blocks.

For any \(t\), orthogonality in the \(P\) alias lifts
gives
\[
  \sum_{a\equiv t\bmod p^b}|\widehat\nu(a)|^2
       \le P\sum_{x\bmod P}\Pr(\nu\bmod P=x)^2=1 .
\]
This follows by expanding the squared transform; pairs
in the same class survive with phases of modulus one.
Here \(b\le r+J(U_{s_i}-1)\) since the cut is within the
older width. The geometric schedule gives
\(b=o(m/r)\) and \(b\le b_*\) for large \(r\).
Thus the absolute weighted fine sum is bounded by
\(p^b\exp(-c m/r)<1/(p^h-1)\) for large blocks.

This removes the old terminal volume from the requested
relative estimate. The one-site suffix law proves
the relative estimate with a different normalizer.
The positive local alphabets supply exact coarse
projection only through their certified depths. A single
compatible actual law with both properties remains to
be constructed.
The verified all-divisible base for this induction is
[depth fifteen](ERDOS_404_DEPTH15_UNIFORM.md); the
[depth-sixteen checks](ERDOS_404_DEPTH16_FIRST_BOUNDARY.md)
cover four parameter progressions. A proof for all
boundaries beyond the verified base remains an obligation.

## Removing exceptional aliases with compatible factorials

**Proposition (Exact removal of finitely many fine aliases).**
Use the [geometric widths](ERDOS_404_RESULTANT_BRIDGE.md#geometric-depth-blocks-and-an-older-terminal-cover-below-the-buffer-scale)
at \(p=257\). Fix \(K_0\ge1\). For all sufficiently large blocks set \(X_i\)
to the \(p\)-grid rounding up of \(64K_0 R_i/\log_p R_i\), write
\(D_i=\lceil 2X_i+p\rceil\), and set \(b=r+J(D_i)\). In suffix units
write \(Q=p^n=qM\) with \(M=p^{r-s_i}\). Given at most \(K_0\)
fine prefixes modulo \(p^b\), there is a complex measure \(\sigma\) of
mass one on legal masks of actual spare factorials with
\[
  \widehat\sigma(a)=0\text{ on the specified prefixes},
  \qquad
  \|\sigma\|_1\le p^{O_{p,K_0}(r/\log r)}.
\]
This holds at every positive \(p^r\)-divisible endpoint if each
unprotected ordinary layer of the reverse band \([X_i,2X_i]\)
has one undeleted site outside the other reservoirs, and if the
block-aged budget allows that site in addition to the other choices.
A fine prefix means \(M\nmid a\). If \(v_p(N)\ge r+J(D_i)\),
the variation bound improves to \(p^{O_{p,K_0}(r/(\log r)^4)}\).

**The signed collision inequality.**
The [simultaneous-witness argument](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#simultaneous-witnesses-with-a-smaller-fine-palette)
also applies to a complex auxiliary measure \(\nu\) of mass one.
If every carry of the probability law \(\eta\) is missing, the set
of carry-minus-auxiliary values has at most \(t\) distinct lifts
per coarse label when the palette omits \(t\) shifts and any \(t+1\)
choices share a witness. This also bounds the support of
\(\theta=\eta*\widetilde\nu\), with
\(\widetilde\nu(x)=\overline{\nu(-x)}\). Cauchy–Schwarz on each
coarse fibre, then Parseval on both groups, gives
\[
   \sum_{M\nmid a} |\widehat\eta(a)\widehat\nu(a)|^2
   \ \ge\ (M/t-1)\sum_{M\mid a}|\widehat\eta(a)\widehat\nu(a)|^2
   \ \ge\ M/t-1 .
\]
The complex weights enter only the inequality. A representation
still uses ordinary binary masks.

**Choice of spares.**
Split the band into \(K_0\) parts of length \(X_i/K_0+O(p)\)
along ordinary layer boundaries. The bands of successive geometric
blocks are disjoint for large \(i\), after the carry cut and
outside the frozen base tail. In an interval of length \(L\) in
this band at most \(L/100+O_p(\sum_{j\le\log_p D_i}U_j)\)
sites are protected. The additive error is
\(O_p(X_i/(\log X_i)^4)\), as in the
[moving chain](ERDOS_404_VIRTUAL_PHASE_ENERGY.md#a-moving-reverse-chain-attenuates-every-fine-conductor).
Thus the available endpoints within each part span
\(X_i/K_0-o(X_i)\) and successive spare sites can be chosen with
gaps at most \(G_i=O_p(X_i/(\log X_i)^4+p)\).

Use one part for each specified alias. Fix a character in it of
exact conductor \(p^{e_*+t'}\), where \(s_i<t'\le r\) and
\(e_*=J(N-1)-J(E)\) in suffix units. At reverse distance \(d\)
let \(w_d=(N-1-d)!/E!\) and let \(\theta_d\) be the centered
phase \(a w_d/Q\bmod 1\). Its exact denominator is \(p^{t'+J(d)}\).
For successive distances \(d>d'\) the exact recurrence gives
\(w_{d'}=P(N)w_d\) with \(P(X)=\prod_{\ell=d'+1}^{d}(X-\ell)\).
With \(u=v_p(N)-r\), set \(B_i=\max(0,J(D_i)-u)\).
Since \(P(N)-P(0)\) is divisible by \(p^{r+u}\),
\[
 \theta_{d'}-P(0)\theta_d \in p^{-B_i}\mathbb Z .
\]
If every \(|\theta_d|<p^{-B_i}/[2(1+D_i^{G_i})]\), this difference
is zero in \(\mathbb R\), using \(|P(0)|\le D_i^{G_i}\).
The product of the reverse distances between the extreme sites has
base-\(p\) logarithm at least \((X_i/K_0-o(X_i))\log_p X_i\),
which exceeds \(r+J(D_i)\) for large \(i\). Real multiplication
would grow the initial magnitude, at least \(p^{-r-J(D_i)}\),
beyond one. Therefore at some available site
\[
   |\sin(\pi a w_d/Q)|\ \ge\ \frac{p^{-B_i}}{1+D_i^{G_i}}.
\]
This proof works for every \(u\ge0\). Since \(n-v_p(w_d)=r+J(d)\le b\),
the phase at this site is constant throughout the alias.

With the positive exponent convention for the transform put
\(z=\exp(2\pi i a w_d/Q)\) and use
\(\sigma_d=(\delta_{w_d}-z\delta_0)/(1-z)\).
This factor kills the whole alias and has variation
\(2/|1-z|=1/|\sin(\pi a w_d/Q)|\). Convolving the factors
uses disjoint sites and charges their fixed pool to the witness
budget. The estimates follow from \(B_i=O_p(X_i)\) and
\(G_i\log_p D_i=O_{p,K_0}(r/(\log r)^4)\).

In particular, for an auxiliary law \(\nu_0\) before adding the
spares, put \(\nu=\nu_0*\sigma\). If \(A_{\rm exc}\) is the union
of the specified aliases, then
\[
 \sum_{M\nmid a}|\widehat\eta(a)\widehat\nu(a)|^2
 \le p^{O_{p,K_0}(r/\log r)}
     \sum_{\substack{M\nmid a\\a\notin A_{\rm exc}}}
                 |\widehat\eta(a)\widehat\nu_0(a)|^2 .
\]
Thus both aligned frequencies in the two-frequency test can be
removed along with their aliases using \(K_0=2\). The alias depth
\(b=O_{p,K_0}(r)\) lies in the resultant moment range. The unitary
Fourier minor keeps its large norm. The cancellation applies to
the compatible auxiliary measure. With the empty-mask palette
\(\{0\}\) the threshold is \(1/(M-1)\), provided the entire site
pool still admits a common witness. A bound on the remaining raw
mass and a bridge beyond the verified depth-fifteen base remain open.

### A boundary-independent catalogue of promoted masks

**Proposition (Broad harmonic alias removal from a promoted factorial catalogue).**
Use the geometric depth blocks at \(p=257\). For all sufficiently
large blocks with initial depth \(R_i\), take
\[
 L=p\left\lfloor\frac{R_i}{16p\log_p R_i}\right\rfloor,\qquad
 D=J(2L-1),\qquad \ell=\lfloor L/64\rfloor .
\]
Assume the layer budgets leave 80 sites in each unprotected ordinary
layer of \([N-2L,N-L)\), disjoint from the other reservoirs. The
entire selection of 80 per layer must fit the simultaneous-witness
budget. Then there is a catalogue of at least \(p^{L/200}\) masks
with relative values in the ideal \(p^{e_*+\ell}\), where
\(e_*=J(N-1)-J(E)\) is measured in suffix units. The relative values
are pairwise distinct at every fine character and in local units
are independent of \(N\) at full precision. This holds for every
positive \(p^r\)-divisible endpoint in the block.

Put \(A=N-2L\). The selected layers are beyond the frozen tail,
after the carry cut, and in disjoint reverse bands as \(i\) varies.
At large \(i\) the reservation count leaves at least \(0.98L/p\)
unprotected layers. This follows from density less than \(1/100\)
and error \(O_p(\sum_{j\le\log_p(2L)}U_j)=o(L)\).
Normalize by \(A!\). For offsets \(0\le j<L\) set
\(P_j(X)=\prod_{k=1}^j(X-2L+k)\), including \(P_0=1\).
At \(X=0\) the magnitudes grow by factors at least \(L+1\).
A nonempty ternary difference at zero is therefore nonzero
and has magnitude below \(2(2L)^L<p^{\lfloor R_i/2\rfloor}\).
It follows that distinct masks give distinct sums modulo
\(p^{\lfloor R_i/2\rfloor}\) at every \(p^r\)-divisible \(N\).

Group the masks by \(P_I(0)\bmod p^{D+\ell}\) and
\(P'_I(0)\bmod p^D\), where \(P_I=\sum_{j\in I}P_j\).
The number of possible labels is at most \(p^{2D+\ell}\),
with \(2D+\ell\le L/32\). There are at least
\(2^{80\cdot0.98L/p}\) masks. Using \(2^{25}>p^3\), some
class contains at least \(p^{L/200}\) masks.
For masks in that class
\[
 P_I(N)-P_{I'}(N)\equiv P_I(0)-P_{I'}(0)\pmod{p^{D+r}} .
\]
The linear term vanishes by the derivative guard and the rest
by \(2r\ge D+r\). On changing to suffix units the multiplier has
valuation \(e_*-D\). Each nonzero difference has valuation in
\([e_*+\ell,\ e_*-D+\lfloor R_i/2\rfloor)\), strictly below
\(e_*+s_i+1\), the smallest fine conductor exponent. The asserted
pairwise distinction and independence in local units follow.

Fix a fine character \(a_0\) and select \(2K+1\) catalogue
values \(x_j\), where \(2K+1\le p^{L/200}\). Put
\(b=r-\ell\). After removing the common phase, the values
\(z_j=\exp(2\pi i a_0(x_j-x_0)/Q)\) are distinct \(p^b\)-th
roots of unity. By Lagrange interpolation, the coefficient
of \(Z^K\) of any polynomial of degree at most \(2K\)
is a linear combination of its values at the \(z_j\).
Multiplying the coefficient of each value by \(z_j^K\)
defines a mass-one complex measure \(\sigma\) on the
actual masks. Indeed testing the monomials \(Z^{K+k}\)
gives \(\sum_j\sigma(x_j)z_j^k=\mathbf 1_{k=0}\) for
\(-K\le k\le K\). It follows that \(\widehat\sigma\)
vanishes on all aliases of \(k a_0\bmod p^b\) for
\(0<|k|\le K\). The common phase at \(x_0\) does not
affect the zeros even if it varies within an alias.

Distinct nodes have separation at least \(4/p^b\).
The coefficient of \(Z^K\) in each Lagrange polynomial
has magnitude at most \(\binom{2K}{K}(p^b/4)^{2K}\).
Thus \(\|\sigma\|_1\le p^{O(Kb)}\). Taking
\(K=\lfloor p^{L/500}\rfloor\) keeps the resulting
logarithmic cost \(O(Kb)=o(m/r)\) at the geometric
resultant scale \(m\). All masks use the same fixed
pool, so the site charge in the simultaneous-witness
requirement is independent of \(K\). For any compatible
independent auxiliary law \(\nu_0\), the absolute overlap of
\(\eta\) and \(\nu_0*\sigma\) on fine characters is bounded by
the overlap of \(\eta\) and \(\nu_0\) off these aliases times
\(p^{O(Kb)}\). The catalogue gives no estimate on which
aliases carry the significant unconditional mass.

**Proposition (Growing cancellation budget with one site per layer).**
For every fixed \(0<\gamma<1/4\) and all sufficiently large
geometric blocks at \(257\), let \(K=\lfloor p^{\gamma R_i}\rfloor\)
and \(D_0=4pK\). Put \(b=r+J(D_0+p)\).
With one spare site per unprotected ordinary layer in the
reverse band \([D_0/2,D_0]\), one can remove any \(K\)
specified fine aliases modulo \(p^b\) by a mass-one
complex measure on compatible masks, with variation
\[
                  p^{O_p(Kr+K^2)} = \exp(o(m/r)).
\]
The entire site pool consists of at most one spare per
layer, disjoint from the other auxiliary and palette sites.
It must fit the incremental block budget together with
those sites, independently of how many masks are compared
in the witness argument.

The band contains \(2K+O(1)\) ordinary layers, of which
at most a \(1/100+o(1)\) fraction are protected by the
reservation count. These bands are disjoint across large
blocks, after the carry cut and beyond the frozen tail.
Use different available layers for the different aliases.
At reverse distance \(d\), any fine character of conductor
\(p^{e_*+t'}\) has phase of exact denominator \(p^{t'+J(d)}\),
where \(s_i<t'\le r\). This phase is nonzero and constant
modulo one on the alias. Its sine magnitude is at least
\(2/p^b\). The single-site cancelling factor defined above
has variation at most \(p^b\). Their product has variation
at most \(p^{Kb}\), and \(Kb=O_p(Kr+K^2)\).
The geometric lower bound on \(m\) makes this exponent
\(o(m/r)\) for \(\gamma<1/4\). The argument uses the
actual valuation identity \(v_p(N-d)=v_p(d)\) at all
\(p^r\)-divisible boundaries. Here \(b\le b_*\) for large
blocks, though these aliases are finer than those of the
promoted catalogue. Consequently a residual overlap of
\(\exp(-c m/r)\) off at most \(K\) of these aliases would
survive their removal and pass the palette-free test.

### The limit of unweighted cancellation on a fixed support

**Proposition (Exact minimum of the unweighted fine mass).**
Let \(Q=qM\) with \(M>1\) and let \(S\ne\varnothing\) be a possible
auxiliary support, with \(s_c=\#\{x\in S:x\equiv c\bmod q\}\).
Over all complex measures \(\nu\) of mass one on \(S\),
\[
 \min_\nu \sum_{M\nmid a}|\widehat\nu(a)|^2
 = \frac{q}{\displaystyle\sum_{c:s_c>0} s_c/(M-s_c)}
\]
if all the \(s_c\) are less than \(M\), and the minimum is
zero if some \(s_c=M\). In particular the unweighted strict
palette-free threshold \(1/(M-1)\) is attainable precisely
when the support already contains a complete fine fibre.

Write \(v_c=\sum_{x\equiv c\bmod q}\nu(x)\). Parseval on
the full group and then on the coarse group gives the fine
sum as \(q\sum_c (M\sum_{x\equiv c}|\nu(x)|^2-|v_c|^2)\).
For fixed \(v_c\) this is minimized by equal weights on that
fibre, giving \(q\sum_{c:s_c>0}(M/s_c-1)|v_c|^2\).
Weighted Cauchy–Schwarz under \(\sum_c v_c=1\) gives the
formula, with equality for \(v_c\) proportional to
\(s_c/(M-s_c)\) when no fibre is complete.
In that case \(\sum_c s_c/(M-s_c)\le q(M-1)\).
A uniform complete fibre gives zero.

There is an exact weighted calibration for the promoted
catalogue alone. Let \(\eta\) be the actual resultant carry
law. If \(\zeta\) guard digits were divided out at the cut,
the resultant separation proves injection modulo \(p^{g-\zeta}\)
in suffix units. Here \(g\le F/2+1\le F-r+\ell=e_*+\zeta+\ell\)
for large blocks, using \(F\) for the full exponent in the
original window. Thus the support is injective modulo
\(p^{e_*+\ell}\). If \(\nu\) is based only on
the promoted catalogue, it is supported in one class modulo
\(p^{e_*+\ell}\) and is coarse-injective. The translates in
\(\eta*\widetilde\nu\) by different carries are disjoint even
modulo \(q\), since \(e_*+\ell<\log_p q\). Within each
translate the coarse projection is injective as well. Hence
\[
 \sum_{M\nmid a}|\widehat\eta(a)\widehat\nu(a)|^2
       =(M-1)q\,\|\eta\|_2^2\|\nu\|_2^2.
\]
In particular, on the geometric schedule the promoted catalogue
alone cannot meet \(1/(M-1)\). The logarithms of the respective
support sizes are \(O(m)\) and \(O(L)\), while \(\log q=\Theta_p(U_r)\).
An earlier suffix allocation with substantial coarse support is
needed for the weighted test.

### An exact weighted replay on two factorial layers

**Proposition (Uniform weighted overlap calibration at depth three).**
At \(p=257\), consider width \(2p\) at any positive
\(p^3\)-divisible endpoint \(N\) and cut at \(E=N-p\).
In suffix units take \(Q=p^3\), \(q=p^2\), and \(M=p\).
There are compatible laws \(\eta,\nu\) from actual binary
masks such that the weighted fine mass is below \(1/(p-1)\)
for every target and every boundary class. The auxiliary
support has at most 12 points in any fine fibre.

In the first layer, reserve the nine ordinary anchors at
offsets \(4,9,43,115,143,165,199,211,234\) relative to \(N-2p\).
Use the first 26 remaining sites for the carry law. Select
a uniformly random mask conditional on its sum being zero
modulo \(p\). This leaves 261,185 masks. For any target
use a fixed anchor mask that gives its low digit.
This only translates the carry law obtained after dividing
by \(E!/(N-2p)!\) and does not change its Fourier magnitudes.
Use fair bits on the first 18 sites of the last layer for
\(\nu\). All auxiliary masks use only those 18 sites, so
any \(p\) of them can share a coarse witness through \(p^2\)
on the complement. This uses the
[arbitrary-deletion two-digit replay](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#positive-local-alphabets-for-two-and-three-digits).

The [exact replay](verify_erdos404_prime257_weighted_overlap.cpp)
computes the first-layer factorial weights modulo \(p^4\).
The quotient \(u=N/p^3\bmod p\) includes the higher-valuation
class \(u=0\). The normalization at \(E\) divides out the
one factor of \(p\) and then uses the exact remaining unit.
The final-layer weights are the specialization at zero
modulo \(p^3\). For each \(u\), the program computes the
integer convolution of the carry counts and reflected
auxiliary counts by packed multiplication. The packing
base exceeds the maximum possible coefficient. If \(T\)
is the total count and \(C,\bar C\) are the counts at full
and coarse precision after the convolution, the weighted
fine mass is exactly
\[
                \frac{Q\sum_x C(x)^2-q\sum_b\bar C(b)^2}{T^2}.
\]
The verifier tests the strict inequality after clearing
denominators. The [largest replayed value](erdos404_prime257_weighted_overlap.txt)
is \(2808379729290158770/4687878066525542809600\), attained at
\(u=220\). The unweighted minimum for the same auxiliary
support is at least \((257-12)/12\) by the fibre-size bound.
This calibrates the palette-free lift at a
fixed depth, with inherited-site freedom from the
arbitrary-deletion witness. It gives no growing-depth
estimate for the same mass.

**Proposition (A one-digit guard compresses the depth-four weighted test).**
At every positive \(257^4\)-divisible endpoint \(N\), a two-layer
window again satisfies the palette-free weighted overlap bound
with \(Q=p^3\), \(q=p^2\), and \(M=p\), after dividing out
one extra guard digit. The auxiliary uses 25 sites and has
at most ten values in a fine fibre.

Put \(A=N-2p\), \(E=N-p\). In the first layer reserve offsets
\(0,\ldots,124\) for the two low guard digits in units of \(A!\),
using the [arbitrary 125-site alphabet](ERDOS_404_PROJECTED_TERMINAL_ROWS.md#positive-local-alphabets-for-two-and-three-digits).
Take the fair mask law on offsets \(125,\ldots,159\) conditional
on its sum being zero modulo \(p^2\). There are 519,761 such
masks. For any target, a fixed guard mask makes their carries
divisible by \(p\) once divided by \(E!/A!\). Divide by this
additional \(p\) to obtain the law \(\eta\) modulo \(p^3\).
The guard choice and the target only translate the resulting
law. For \(\nu\), use offsets \(37,\ldots,61\) in the final
layer, conditioned on zero modulo \(p\), and divide by \(p\).
This leaves 130,527 auxiliary masks.

The terminal offsets \(0,\ldots,28\) cover \(p^3\) in units
of \(E!\), by the exact bitset check. In particular any
coarse target \(c\bmod p^2\) in the compressed group has a
witness from that pool for \(pc\bmod p^3\) before division.
This witness is disjoint from the entire auxiliary. The
simultaneous-witness argument therefore applies with the
empty-mask palette and threshold \(1/256\).

The same [packed replay](verify_erdos404_prime257_weighted_overlap.cpp)
with the depth-four flag evaluates first-layer weights modulo
\(p^5\) and checks all \(257\) values of \(N/p^4\bmod p\).
In the final layer the weights agree with their specialization
at zero modulo \(p^4\). The guard restricts the laws before
their convolution. The convolution still has length \(p^3\)
and uses the exact weighted fine sum of the depth-three
replay. The [largest value](erdos404_prime257_weighted_overlap.txt)
is \(1235006245091676638/4602651488385563338209\) at \(u=44\).
This is a fixed-depth verification of guard compression
with compatible pools.

## Exceptional lifts under a compatible early suffix law

**Proposition (Subcollision-size carry amplitudes on most weighted lifts).**
Use the geometric resultant schedule at \(p=257\), beginning
at depth sixteen under its earlier-cover hypothesis.
Suppose the inherited deletion allowance in the resultant strip
is at most 112 per unprotected ordinary layer and the deletions
avoid the protected windows. Choose its safe
cut \(E\) so that both the prefix and a subsequent suffix strip
lie in the same interval of \(m\) factorial sites on which the
resultant proves signed-box dissociation. Let \(\eta\) be the actual
guarded carry law, with \(n_f\) fair free bits. Suppose \(\nu\)
is a mask law on sites from that subsequent strip, disjoint
from the prefix and allowed by the inherited-deletion budget.
For each frequency prefix \(t\bmod p^b\), \(b\le b_*\), use
\(\omega_t\) for the probability on its lifts proportional to
\(|\widehat\nu|^2\). Then
\[
\begin{split}
 \mathbb E_{\omega_t}|\widehat\eta|^2 &= 2^{-n_f},\\
 \mathbb E_{\omega_t}|\widehat\eta| &\le
                   (99/100)^{n_f}2^{-n_f/2}.
\end{split}
\]
The estimates apply to the actual factorial factors at every
\(p^r\)-divisible endpoint, including higher valuations.

**Compatible placement.**
Take \(E-A\) between \(19m/20\) and \(39m/40\), where \(A\)
is the chosen aligned start of the resultant interval.
The [safe cut bounds](ERDOS_404_RESULTANT_BRIDGE.md#geometric-depth-blocks-and-an-older-terminal-cover-below-the-buffer-scale)
give \(rU_{s_i}<10^{-4}m\) and \(m>100p\) from depth sixteen.
Each unsafe grid cut uses a distinct protected \(p\)-site
layer to its right. Applying the protected-length bound to
the candidate interval extended by one layer gives at most
\((m/40+p)/(100p)+3rU_{s_i}/p\) unsafe cuts, fewer than the
\(m/(40p)-1\) lower bound on candidates. At most
\(m/100+3rU_{s_i}<11m/1000\) sites in the whole strip are
protected. Beyond \(E\) this leaves
\(\Omega_p(m)\) whole unprotected layers. For example, a fixed
spare per such layer is legal with one additional site per layer
charged to the block budget. Its entire pool can be excluded
simultaneously from the common witness. The reverse bands of the
resultant strips belong to disjoint width ranges across geometric
blocks.

Before \(E\) put aside 48 surviving sites in each unprotected
ordinary layer. They cover its outgoing digit by the 209-site
deletion theorem. Use the protected earlier windows and these
anchors to match the \(D=J(E)-J(A)\) guard digits. Each unprotected
layer retains at least \(257-112-48=97\) free bits. Its
available prefix length is at least \(939m/1000\), giving
\(n_f\ge m/3\). Also \(D\le m/256\).
In units of \(A!\), let \(\mu\) be the fair free-mask law and
let \(\alpha\) be uniform on one anchor mask for each low residue
modulo \(p^D\). The guard-conditioned law of \(\mu*\alpha\)
gives the actual carry law after subtracting from the target
and dividing by \(E!/A!\).

Write \(F=J(W-1)+r\), \(Q=p^{F-D}\), and work in common
suffix coordinates multiplied by the unit \((E!/A!)/p^D\).
This only relabels frequency prefixes by a unit. Put \(\breve\nu\)
for the law on the same auxiliary masks in the \(A!\) normalization,
so that \(|\widehat{\breve\nu}(a+jQ)|=|\widehat\nu(a)|\).
Since the guard has probability \(p^{-D}\), Fourier expansion of
its indicator gives
\[
 |\widehat\eta(a)|
    \le\sum_{j=0}^{p^D-1}
                 |\widehat\mu(a+jQ)\widehat\alpha(a+jQ)|.
\]
The sign in the residual and the target phase do not affect
this inequality. Averaging over \(a\equiv t\bmod p^b\) and
summing over \(j\) gives \(p^D\) times the average over the
full-window numerators \(\lambda\equiv t\bmod p^b\), since \(Q\)
is a multiple of \(p^b\).

Let \(P(x)=1-(1-x)/2-(1-x)^2/8-(1-x)^3/16-5(1-x)^4/128\).
The binomial expansion of \(\sqrt{x}\) gives \(P(x)\ge\sqrt{x}\)
on \([0,1]\). The mean of \(P(\cos^2(\pi u))\) for uniform
\(u\bmod1\) is \(c_0=11025/16384\). For each free weight \(w_j\)
in units of \(A!\) define
\[
 G(\lambda)=\prod_j P\bigl(\cos^2(\pi\lambda w_j/p^F)\bigr).
\]
Then \(G\ge|\widehat\mu|\). Its trigonometric expansion uses site
coefficients of magnitude at most four. The expansions of
\(|\widehat\alpha|^2\) and \(|\widehat{\breve\nu}|^2\) use coefficients
of magnitude at most one on disjoint sites of the same resultant
interval. Averaging over full-window lifts forces these site
coefficients to vanish, since \(F-b\ge g\) in the signed-box proof.
With \(\mathbb E_\lambda\) denoting this average, exact
orthogonality therefore gives
\[
 \mathbb E_\lambda G|\widehat{\breve\nu}|^2
        =c_0^{n_f}\|\nu\|_2^2,\qquad
 \mathbb E_\lambda G|\widehat\alpha|^2|\widehat{\breve\nu}|^2
        =c_0^{n_f}p^{-D}\|\nu\|_2^2 .
\]
Cauchy–Schwarz followed by the guard expansion bounds the suffix
alias average of \(|\widehat\eta||\widehat\nu|^2\) by
\(p^{D/2}c_0^{n_f}\|\nu\|_2^2\).
Here the alias average of \(|\widehat\nu|^2\) is \(\|\nu\|_2^2\)
by the same dissociation. The bound \(D/(2n_f)\le3/512\) and
\[
 \sqrt2\,c_0\,257^{3/512}
    \ \le\ \frac{283}{200}\frac{11025}{16384}\frac{256}{247}
    \ <\ \frac{99}{100}
\]
give the claimed fractional moment. The rational upper bound
uses \(\log 257<6\) and \(e^{9/256}\le256/247\).

For the squared moment, expand in the guarded prefix masks
and the auxiliary masks. These use disjoint sites in the
signed-box interval. Orthogonality again forces equality of
the entire masks. The guarded prefix law has \(2^{n_f}\)
distinct equally likely carries. This gives
\(2^{-n_f}\|\nu\|_2^2\) before normalizing by \(\|\nu\|_2^2\).

For \(\rho=199/200\), the lifts with
\(|\widehat\eta|>2^{-n_f/2}\rho^{n_f}\) have
\(\omega_t\)-measure at most \((198/199)^{n_f}\) by Markov's
inequality. Nevertheless they carry at least
\(2^{-n_f}(1-\rho^{2n_f})\) of the weighted squared overlap
in every alias. The unnormalized overlap in the alias is
exactly \((Q/p^b)2^{-n_f}\|\nu\|_2^2\), which is exponential
on the window scale if the auxiliary is confined to this
strip. Indeed its support size is at most \(2^m\) and
\(F-D-b=\Theta_p(U_r)\). Thus even for actual factorial
phases, the rare lifts dominate the test for this allocation.
An estimate making their weight small under a larger compatible
suffix law, with its own normalization, remains necessary.

**Corollary (A gap between auxiliaries leaves the collision test to the late fibres).**
In the preceding setting, write \(Q=p^n=qM\) and choose
\(\log_p M\le b\le b_*\). Use any law \(\Lambda\) on
auxiliary masks from the early strip and a disjoint late
pool whose mask sums all have one residue modulo \(p^{n-b}\).
The combined site charge with the palette must fit the
simultaneous-witness budget. Group \(\Lambda\) by the early
mask value \(z\), with submeasure \(\sigma_z\) on the late
values. No independence of the early and late choices is
assumed. The fine and coarse sums in the collision test are
\[
\begin{split}
 \sum_{M\nmid a}|\widehat\eta(a)\widehat\Lambda(a)|^2
   &=2^{-n_f}\sum_z\sum_{M\nmid a}|\widehat{\sigma_z}(a)|^2,\\
 \sum_{M\mid a}|\widehat\eta(a)\widehat\Lambda(a)|^2
   &=2^{-n_f}\sum_z\sum_{M\mid a}|\widehat{\sigma_z}(a)|^2 .
\end{split}
\]
Indeed, after removing a common phase, each
\(\widehat{\sigma_z}\) is constant within an alias.
In the squared expansion of \(\widehat\eta\widehat\Lambda\),
orthogonality in that alias forces equality of the guarded
prefix masks and equality of the early auxiliary masks by
signed-box dissociation. The surviving terms give the
identities since an alias consists entirely of fine or
coarse characters. This argument also allows complex
weights on the auxiliary masks.

If every coarse fibre of every \(\sigma_z\) has at most
\(t\) points, Cauchy–Schwarz on those fibres gives a ratio
at least \(M/t-1\) even with the full coarse term in the
test. For the empty-mask palette, a strict certificate
therefore requires a complete fine fibre in at least one
late section. The intermediate actual factorial sites
fall outside this separation and are essential to a route
that does not already supply such a fibre at the late end.

## Real frequency intervals in the subsequent factorial units

**Proposition (Carry moments in intervals of the actual subsequent frequency).**
Use the geometric resultant setting and the guarded carry law
above. Fix \(0\le b\le b_*\) and a constant \(C\ge1\).
Suppose \(N\equiv N_0\bmod p^{F-b}\) for some integer
\(|N_0|\le p^{Cr}\), where \(F=J(W-1)+r\). This includes
the first boundary and sufficiently overdivisible boundaries.
Write \(P_j(X)=\prod_{i=1}^{j}(X-W+i)\), with
\(P_0=1\). Choose \(Z\) with
\(E\le Z\le A+\lfloor F/(10(C+1)r)\rfloor\),
and write
\[
 D=J(E)-J(A),\quad v=J(Z)-J(E),\quad
 P_{Z-A}(N_0)=p^{D+v}u,\quad
 P_{Z-A}(N)=p^{D+v}U,\quad Q'=p^{F-D-v}.
\]
Here \(u,U\) are integers prime to \(p\). In the carry
coordinates scaled by \((E!/A!)/p^D\), the actual frequency
at \(Z\) is \(t=aU\bmod Q'\).

Take any residue \(t_0\bmod p^b\).
In that class take \(|u|\) consecutive values of the
progression \(t_0+p^b j\bmod Q'\), beginning at any \(j\).
Average over those \(t\)'s and the \(p^v\) numerators \(a\)
above each one. With \(H_0=4\sum_{j<E-A}|P_j(N_0)|\) and
\(\varepsilon=2\pi H_0 p^{b-F}\), the two carry moments obey
\[
 \left|\mathbb E|\widehat\eta(a)|^2-2^{-n_f}\right|\le\varepsilon,
 \qquad
 \mathbb E|\widehat\eta(a)|
   \le p^D\sqrt{(c_0^{n_f}+\mathcal E)
                          (c_0^{n_f}p^{-D}+\mathcal E)},
\]
where \(c_0=11025/16384\) and
\(\mathcal E=(221/128)^{n_f}\varepsilon\).
In particular, for large geometric blocks the squared mean
is \(2^{-n_f}(1+o(1))\) and the first moment is at most
\(2^{-n_f/2}(199/200)^{n_f}\), uniformly over these intervals.

All relevant factor magnitudes at \(N_0\) lie between six and
\(p^{(C+1)r}\) for large blocks. Indeed \(p^r\mid N_0\) and
\(W=o(p^r)\), including when \(N_0=0\).
Therefore a nonzero signed combination of
the early products with coefficients of magnitude at most
four is nonzero at \(N_0\) by geometric dominance. Its
magnitude is at most \(H_0<|P_{Z-A}(N_0)|\). Congruence of
the boundary to \(N_0\bmod p^{F-b}\) ensures agreement of
their phase increments as \(t\) varies by steps of \(p^b\).
In fact \(D+v\le (C+1)r(Z-A)\le F/10\) by the same product
bound. Thus \(|u|\le p^{F/10}\le Q'/p^b\), and a full
interval fits in the prescribed class.

For the squared moment, expand in two guarded prefix masks.
Their difference \(d\) in \(A!\) units is divisible by \(p^D\).
Averaging over the lifts \(a\) above \(t\) kills all terms
with \(p^{D+v}\nmid d\). For a surviving pair of distinct masks
let \(d_0\) be its difference at \(N_0\), put \(d'=d_0/p^{D+v}\)
and \(L=Q'/p^b\). Then \(U\equiv u\bmod L\) and
\(d/p^{D+v}\equiv d'\bmod L\). The average over the
consecutive \(j\)'s is, up to a unit-modulus factor, the
average of \(e^{2\pi i j x/L}\), where
\(x\equiv u^{-1}d'\bmod L\).
Write \(ux=d'+kL\). Since \(0<|d'|<|u|\), \(k\) is nonzero
modulo \(|u|\). The phases \(e^{2\pi i jk/u}\) sum to zero
over \(|u|\) consecutive \(j\)'s. In that interval the
remaining factor \(e^{2\pi i j d'/(uL)}\) changes from its
initial value by at most \(2\pi |d'|/L\le\varepsilon\).
The diagonal terms give \(2^{-n_f}\); the total probability
weight of the other terms is at most one.

For the first moment use the guard expansion and the same
polynomial \(G\) as in the early-strip estimate. Averaging
the extra guard lifts expands \(a\bmod p^{F-D}\) to the
\(p^{D+v}\) lifts of the same \(t\bmod Q'\) in the original
window. This contributes the prefactor \(p^D\).
The bin argument applies to each nonconstant trigonometric
term of \(G\) and \(G|\widehat\alpha|^2\), with the same
error \(\varepsilon\) per unit coefficient. The sums of
absolute coefficients are at most \((221/128)^{n_f}\)
because the coefficient norm of \(\sin^2\) is one and
\(|\widehat\alpha|^2\) has coefficient norm one. The
constant terms are respectively \(c_0^{n_f}\) and
\(c_0^{n_f}p^{-D}\). Cauchy–Schwarz gives the stated bound.
Since \(\log_p H_0=O_C(rm)=o(F)\) and \(b\le b_*\le F/2\),
the errors are exponentially smaller than the main terms.

Each interval thus contains an exponentially small fraction
of lifts accounting for almost all its carry-square mass.
This follows by Markov's inequality at any threshold
\(2^{-n_f/2}\rho^{n_f}\) with \(199/200<\rho<1\). The
assertion is in the actual frequency coordinates of a later
factorial cut. An estimate for the terminal spectral weight
of those lifts is still needed.

**Corollary (A relative variation bound for a later factorial law).**
In the real-interval setting, let \(\tau\) be a law on
actual masks at or after \(Z\), in \(Z!\) units modulo
\(Q'\). Fix \(t_0\bmod p^b\) and put \(L=Q'/p^b\).
In the expansion of \(\widehat\tau(t_0+p^b j)\) as a
Fourier series on \(j\bmod L\), let
\[
 \gamma_y=\sum_{z\equiv y\bmod L}
           \tau(z)\exp(2\pi i t_0z/Q'),\qquad y\bmod L.
\]
If its spectral mass on the alias is positive, let \(R\)
be the root mean square distance of \(y\bmod L\) from
any chosen center \(c\bmod L\) with weights \(|\gamma_y|^2\).
Weight the lifts \(a\) above the alias by
\(|\widehat\tau(aU\bmod Q')|^2\) and normalize to probability.
The carry-square mean under this law differs from
\(2^{-n_f}\) by at most
\[
                   \varepsilon+2\pi(|u|-1)R/L.
\]
At the threshold \(2^{-n_f/2}\rho^{n_f}\) of the real-bin
proof, the weighted probability of the exceptional lifts
is at most
\[
              (199/(200\rho))^{n_f}+2\pi(|u|-1)R/L.
\]
These are relative estimates, independently of the raw
mass of the terminal law on the alias.

Write \(g(j)=\widehat\tau(t_0+p^b j)\) and \(f=|g|^2\).
Parseval gives
\(\|g(\cdot+s)-e^{2\pi i sc/L}g\|_2
 \le 2\pi |s|R\|g\|_2/L\). Cauchy–Schwarz then gives
\(\|f(\cdot+s)-f\|_1\le4\pi |s|R\|f\|_1/L\).
The bin result controls the uniform moving average of
the carry-square function or the exceptional indicator
after averaging the \(p^v\) lifts over each \(t\).
Replacing this moving average by the original function
in the pairing with \(f\) costs at most the mean of the
displayed variation bound for \(0\le s<|u|\), divided
by \(\|f\|_1\).

For example, use only sites from \(Z\) through
\(Z+\lfloor F/(10(C+1)r)\rfloor\) in the small-representative
setting. In \(Z!\) units the factors at \(N_0\) have real
size at most \(p^{(C+1)r}\), so all mask sums have real
height at most \(p^{F/10+o(F)}\). These are valid residue
representatives modulo \(L\) by the boundary congruence.
With center \(c=0\) this gives \(R\le p^{F/10+o(F)}\),
while \(|u|\le p^{F/10}\) and
\(L\ge p^{2F/5}\). The variation error is exponentially
smaller than \(2^{-n_f}\). This controls the weighting
by an actual later law over a growing strip, provided
its selected sites satisfy compatibility. Its carry-square
mean remains near \(2^{-n_f}\), and this strip alone
supplies too little normalization to meet the absolute
overlap threshold.

## Aligned strips in the intermediate suffix

**Proposition (Joint high moments on many actual intermediate strips).**
Use the geometric resultant schedule at \(p=257\) under
its earlier-cover hypotheses. Put
\(\sigma=\lceil\log_p(mr)\rceil\),
\(\ell=\lfloor \sigma/(16\log_p(\sigma+2))\rfloor\), and
\(k_*=\lfloor\ell/2\rfloor\). For all sufficiently large
blocks and every \(p^r\)-divisible endpoint there is a
choice of resultant width and carry law \(\eta\) together
with a law \(\nu\) of independent fair bits on
\[
                        B=\Theta_p(mr/\log r)
\]
actual sites between one quarter and one third of the
window. The intermediate law needs at most one available
site per unprotected ordinary layer. Each site must avoid
inherited deletions and the other charged pools, and the
fixed pool must fit the simultaneous-witness budget. At every
alias \(a\equiv t\bmod p^b\) for \(b\le b_*\) it satisfies
\[
 \mathbb E_t|\widehat\eta\widehat\nu|^2=2^{-n_f-B},
 \qquad
 \mathbb E_t|\widehat\eta\widehat\nu|^{2k}
      \le \left(\frac{\binom{2k}{k}}{4^k}\right)^{n_f+B}
      \quad (1\le k\le k_*).
\]
Here \(n_f\) is the number of free prefix bits, and
\(\mathbb E_t\) is the uniform average over the lifts.

**Placement and local independence.**
Use \(p^\sigma\)-aligned absolute starts \(Z\) in
\([A+W/4,A+W/3-2\ell]\). There are \(\Theta_p(m)\)
such starts. At a start \(Z\), select one site per
unprotected ordinary layer contained in \([Z+\ell,Z+2\ell)\).
Reservations of depth \(j\ge\sigma\) cannot cross such
a short strip. A reservation ending after \(Z\) has its
endpoint at least \(p^\sigma\) away and width at most
\(U_{s_i}\ll p^\sigma\). A reservation ending at \(Z\)
lies to the left. For \(j<\sigma\), the next possible
endpoint is at least \(p^j\) away, and \(U_j/p^j<1/100\).
Only depths \(j\le\log_p(4\ell)\) can intersect the strip.
The protected length there is at most
\(\ell/100+O_p(\sum_{j\le\log_p(4\ell)}U_j)=\ell/100+o(\ell)\).
The geometric widths give the last estimate by
\(U_j\le p^j/j^4\) for \(j\ge16\).
Thus there are \(\Theta_p(\ell)\) selected sites per
start. The intermediate strip region lies before the
old terminal tail. Its reverse layer ranges are disjoint
between geometric blocks, so a charge of one per
selected layer can be made at the block level.

The weight of a site \(Z+j\), normalized by \(Z!\),
is \(j!\bmod p^\sigma\) since \(p^\sigma\mid Z\).
A nonzero combination of the selected \(j!\) with
coefficients of magnitude at most \(k_*\) is nonzero
over the integers. The greatest factorial dominates
the sum of the others since the ratios are at least
\(\ell\). Its absolute value is at most \(2k_*(2\ell)!\),
which is less than \(p^\sigma\) for large \(\sigma\).
Thus a strip relation with some nonzero coefficient
has valuation strictly less than \(\sigma\) in
its own units. The starting valuations of successive
strips, measured in units of \(A!\), differ by at least
\(p^{\sigma-1}>\sigma\).

**Joint independence with the carry.**
Use the two safe resultant widths with the same signed-box
proof at the comparison precision
\(g_0=\lfloor U_r/(24p)\rfloor\). The log-height bound
\(2m^2r\le U_r/(32p)\) is strictly below \(g_0\).
This certifies the entire initial interval of \(m\)
sites at the chosen width. The first strip starts at
a valuation at least \(W/(4p)-1\ge U_r/(16p)-1>g_0\).
Thus a nonzero relation in the initial interval
cannot be canceled by the intermediate sites.
For a relation confined to the strips, the first
nonzero strip determines a valuation below its
starting valuation plus \(\sigma\). Even the last
strip starts at a valuation at most
\(W/(3(p-1))+O_p(r)\), so this is strictly below
\(F-b_*\). The actual values therefore give joint
signed-box dissociation through \(F-b\) for all the
stated aliases, despite the division by the carry
guard at \(E\).

In the expansion of a \(2k\)-th moment, equality
modulo the alias modulus forces identical site
counts across the two sums of \(k\) masks. In
particular this holds on all \(n_f+B\) independent
free sites. This proves the binomial bound. For
\(k=1\), equality of the free bits also fixes the
actual anchor witness in the carry, giving equality
in the squared moment. Every valuation comparison
uses only \(p^r\mid N\) with \(W<p^r\).

**Corollary (A stronger conditional overlap bound at intermediate sites).**
Let \(H_b=Q/p^b\) and let \(w_t\) be any probability law on
the lifts in an alias of the proposition. If \(k=k_*\)
and
\[
        H_b\max_a w_t(a)\le(k+1)^{(n_f+B)/4},
\]
then
\[
\sum_{a\equiv t} w_t(a)|\widehat\eta(a)\widehat\nu(a)|^2
        \le (k+1)^{-(n_f+B)/(4k)}
        = \exp(-\Omega_p(m\log r)).
\]
Indeed Hölder bounds the left side by the \(k\)-th root
of the uniform \(2k\)-moment times
\((H_b\max w_t)^{1/k}\). The central binomial factor
is at most \((k+1)^{-1/2}\).
The permitted relative peak height is \(\exp(\Theta_p(rm))\).

For the squared spectrum of a further compatible factor,
the absolute bound still includes its alias mass.
In particular the intermediate strips alone have
unnormalized overlap \(H_b2^{-n_f-B}\) in each alias,
which remains exponential in the window width.
The new suppression can be used if another actual
factor supplies enough coarse normalization and
satisfies the stated density bound. Neither property
is assumed for an arbitrary terminal law.

**Proposition (Short independent factorial blocks cannot exactly flatten the terminal quotient).**
Let \(D=J(W-1)\) and \(1\le s\le r\), with \(W<p^r\).
Consider a product of mask laws on disjoint physical blocks
of at most \(L\) consecutive indices in \([N-W,N)\), with
\(p^{D+r}\mid N\). Each law has total mass one and is
supported on actual masks within its block. In units of
\((N-W)!\), the product can vanish on at most the fraction
\[
   \frac{C_{p,L}}{(1-1/p)p^s},
   \qquad
   C_{p,L}=\sum_{d\ge1} L(d+1)^{L-1}p^{-J(d-1)}
\]
of primitive characters modulo \(p^{D+s}\).
In particular these laws cannot give exact coarse
flattening through \(D+s\) when the displayed fraction is
less than one. This includes fixed \(L\) as \(s\) grows.

To prove this, take a block beginning at \(N-d\) and
normalize first by \((N-d)!\). Its local weights are the
products of consecutive negative integers at \(N=0\),
modulo \(p^{D+s}\). All integer subset sums lie in an
interval of length at most \(L(d+1)^{L-1}\), since this
bounds the sum of the absolute local weights. After
translation they give a polynomial of at most this degree.
The polynomial is nonzero because its value at one is
one. The change to units of \((N-W)!\) multiplies the local
frequencies by a unit times \(p^e\), where
\(e=D-J(d-1)\). This follows by summing
\(v_p(N-i)=v_p(i)\) for \(1\le i<d\), to compare
\((N-d)!\) to \((N-1)!\).
A primitive character modulo \(p^{D+s}\) maps to a
primitive character modulo \(p^{D+s-e}\), with exactly
\(p^e\) preimages. Thus at most
\(p^e L(d+1)^{L-1}\) primitive global characters can be
zeros of the block factor. A zero of the product must
occur in at least one block. The distinct starts give the
claimed bound after division by
\((1-1/p)p^{D+s}\). This argument also allows complex
weights of total mass one.

For a growing length bound,
\(\log_p C_{p,L}\le L\log_p L+O_p(L)\).
Indeed \(J(d-1)\ge\lfloor(d-1)/p\rfloor\) gives exponential
decay in \(d\) at rate \(\alpha=(\log p)/p\).
Bound \((d+1)^{L-1}\exp(-\alpha(d+1)/2)\) by its real
maximum and sum the remaining geometric series.
Consequently \(L\le(1-\varepsilon)s/\log_p s\), for fixed
\(0<\varepsilon<1\), leaves a surviving primitive fraction
at least \(1-p^{-(\varepsilon-o(1))s}\). This obstructs exact
coarse normalization by independent short blocks at the
overdivisible boundaries required by the induction.
The estimate leaves approximate normalization and
correlated selections open.

For blocks whose start is at reverse distance \(d\ge cW\)
for a fixed \(c>0\), the same count gives a sharper
fraction
\[
  \frac{WL(W+1)^{L-1}p^{-J(\lceil cW\rceil-1)}}
       {(1-1/p)p^s}.
\]
In the geometric schedule the intermediate strips have
\(d\ge W/2\) and \(L=O_p(r/\log r)\). There
\(L\log_p(W+1)=O_p(r^2/\log r)=o(W)\),
while \(J(\lceil W/2\rceil-1)=\Theta_p(W)\).
Thus their independent factors can vanish on at most
\(p^{-\Omega_p(W)}\) of the primitive characters at those
overdivisible boundaries. Their high moments remain
available for a weighted estimate.

**Proposition (A missing short-tile label gives excess mass on a primitive alias).**
At \(p^{D+r}\mid N\), use a tile of at most \(\ell\) sites
starting at \(N-d\), as in the preceding root count. In
units of the first factorial of the tile the full
precision is \(Q_0=p^{r+J(d-1)}\); the specialized integer
mask sums lie in an interval of length
\(B=\ell(d+1)^{\ell-1}\).
Let \(P=p^j<Q_0\) be its coarse granularity and let
a mass-one law \(\nu\), possibly complex, use only
\(s<P\) coarse classes. The squared mass in the
primitive alias \(a\equiv1\bmod Q_0/P\) in the tile
units is at least
\[
 P\left(s^{-1/2}
              -\frac{2\pi B\|\nu\|_1}{Q_0}\right)_+^2 .
\]
In particular it exceeds one if
\(4\pi B\|\nu\|_1 P^{3/2}<Q_0\).

To prove the bound translate the specialized integer mask
interval to start at zero, which only changes Fourier
phases. Put \(v_b=\sum_{x\equiv b\bmod P}\nu(x)\) and
\(\gamma_b=\sum_{x\equiv b\bmod P}\nu(x)e^{2\pi i x/Q_0}\).
Orthogonality over the \(P\) characters in the alias gives
mass \(P\sum_b|\gamma_b|^2\).
The triangle inequality and
\(\lvert e^{2\pi i x/Q_0}-1\rvert\le 2\pi B/Q_0\)
give \(\|\gamma-v\|_2\le2\pi B\|\nu\|_1/Q_0\).
Cauchy–Schwarz gives \(\|v\|_2\ge s^{-1/2}\).
Finally \(s^{-1/2}-P^{-1/2}\ge1/(2P^{3/2})\)
since \(s\le P-1\).
To transfer the alias back to the original units,
multiply frequencies by the inverse of the tile's
embedding unit. The resulting alias is still primitive.

For a tile with \(d\) between two fixed positive
multiples of \(W\), \(\log_p Q_0=\Theta_p(W)\).
Hence an incomplete tile with
\(\ell\log_p W+\log_p\|\nu\|_1+j=o(W)\)
cannot attain the pointwise bound one on all nonprincipal
aliases. The argument applies even to the permitted
small-variation signed laws. If the tile is complete
and the representatives have equal positive weights,
the primitive lift at \(a=1\) itself has squared amplitude
at least \(\cos^2(\pi B/Q_0)\) when \(B\le Q_0/2\):
all phases lie in an arc of length \(2\pi B/Q_0\).
Its alias mass is one by transversality. Thus on this
alias the digit-path law can concentrate exponentially
strongly on a single lift. The needed bound is on the
weighted occurrence of such prefixes across the actual
sequence of tiles.

**Proposition (A short terminal band has aligned primitive lifts at every boundary).**
Fix \(0<\varepsilon<1\). Let \(x\) grow with \(r\) and
satisfy \((2x)^x\le p^{(1-\varepsilon)r}\), where
\(p=257\). Use only reserve sites of reverse distance
\(x\le d\le2x\) from \(N-1\), at any positive
\(p^r\)-divisible boundary \(N\). Write \(D=J(2x)\).
In units of \((N-1-2x)!\) the precision is
\(Q_0=p^{r+D}\).
In every primitive frequency class modulo \(p^b\) for
\(1\le b\le D+\varepsilon r/2\), there is a lift at
which every probability law on masks in the band
has squared Fourier amplitude greater than \(1/16\)
for sufficiently large \(r\).
The independent fair bits on any subpool have
squared amplitude \(1-O(1/x)\) there.
Rescaling frequencies by the factorial embedding
unit transfers the assertion to the terminal units
of a larger window.

For \(0\le j\le x\), put
\(P_j(X)=\prod_{d=2x-j+1}^{2x}(X-d)\),
\(a_j=P_j(0)\), and \(B_j=P'_j(0)\).
Here \(D\le r\) for large \(r\). Thus at
\(N=p^r u\) the actual local weights are
\(a_j+p^r u B_j\bmod Q_0\).
Fix a primitive numerator residue \(\alpha_0\)
modulo \(p^k\), where \(k=\max(b,D)\), lifting the
prescribed prefix. The phase at site \(j\) for an
integer numerator \(\alpha\) in this class is
\(a_j\theta+c_j\bmod1\), where
\(\theta=\alpha/Q_0\) and
\(c_j=\alpha_0 u B_j/p^D\).
In particular the added term may vary with
the actual boundary, but is fixed on the chosen
frequency class.

First take \(\theta\) real. Start with the phase
\(\phi_x=0\) at the last site and work backwards.
Since \(a_{j+1}=-(2x-j)a_j\), at step \(j\)
solve
\[
 -(2x-j)\phi_j
       \equiv \phi_{j+1}-c_{j+1}-(2x-j)c_j\pmod1
 \quad\text{with}\quad
 |\phi_j|\le\frac{1}{2(2x-j)}.
\]
Use the centered representative on the right, and
divide by the integer coefficient. Taking
\(\theta=\phi_0-c_0\) then gives
\(a_j\theta+c_j\equiv\phi_j\bmod1\) for every \(j\).
Round \(\theta\) to the nearest \(\alpha/Q_0\)
with \(\alpha\equiv\alpha_0\bmod p^k\), permitting
integer translates of the full period.
The phases have representatives \(\psi_j\) with
\[
       |\psi_j-\phi_j|
           \le (2x)^x p^{k-r-D}/2
           \le p^{-\varepsilon r/2}/2 .
\]
This numerator is primitive. It follows that
\(\sum_j|\psi_j|\le\tfrac12\log 2+o(1)<3/8\)
and \(\sum_j|\psi_j|^2=O(1/x)\).

Every legal mask phase lies in a single real
interval of length at most \(\sum_j|\psi_j|\).
Averaging unit circle points in this arc gives
modulus at least \(\cos(3\pi/8)>1/4\), independent
of the positive mask law. For fair bits,
\(\prod_j(1-\sin^2(\pi\psi_j))\ge
1-\pi^2\sum_j|\psi_j|^2\).
A primitive character of the local top conductor
extends to the full group when the band is embedded
at its factorial valuation. This proves the claimed
bounds for the actual weights. In particular a
single reserve of this width cannot provide a uniform
constant squared amplitude below \(1/256^2\);
the assertion concerns the maximum and leaves
open the weighted mass of the aligned lifts.

The [exact replay](verify_erdos404_short_band_alignment.py)
uses rational backward rounding at \(r=2048,\ x=512\),
checks the primitive numerator and its prescribed prefix,
and evaluates the resulting phases by literal factorial
products for five boundary parameters and three prefix lengths.
The \(u=0\) calculation is the specialization for the
overdivisible class.
