# Averaging over actual carry boundaries at prime 257

The full local lifting condition at a prescribed boundary
is the remaining obstacle in [Erdős #404](ERDOS_404_FACTORIAL_SUMS.md).
Averaging over the boundary parameter gives a different result.
Two disjoint laws on ordinary factorial layers can be composed
with a strict average loss at each layer. The normalization of
the frequency must change with the boundary. The exact factorial
recurrence determines this change.

Bado's automatic lifting applies at a nonempty valuation
layer and localizes the missing digits to carry jumps.
Howe, Huffman, Kohlmeyer and Kruer prove distribution of
factorial units at fixed moduli. Here the Fourier conductor
grows with the jump and the normalized factorial weights
retain their valuation offsets.
[Bado, Theorem 4.2](https://www.sciencepubco.com/index.php/IJAMS/article/view/38547)
· [Howe et al., Theorem 1.1](https://hexagonmath.org/pdf/2611.00310v1)

## Two Taylor labels on an ordinary layer

**Proposition (Mixed Taylor coverage on disjoint ordinary-layer sites).**
At \(p=257\), fix the ordinary anchor offsets
\(4,9,43,115,143,165,199,211,234\) in \([0,p-1]\).
List the other 248 offsets in increasing order and take
the 29 entries with indices \(i+8k\), \(0\le k<29\),
for each \(0\le i<8\). Each of the eight disjoint
templates covers
\[
  \bigl(P_I(n)\bmod p^2,\ P_I'(n)\bmod p\bigr)
       \in(\mathbb Z/p^2\mathbb Z)\times\mathbb F_p,
  \qquad
  P_I(X)=\sum_{j\in I}\prod_{i=1}^{j}(X+i),
\]
by binary masks \(I\) on that template, for every
\(n\equiv0\bmod p\). The empty product is one.

It suffices to check \(n=0\). Taylor expansion at zero
gives \(P_I(pu)\equiv P_I(0)+puP_I'(0)\bmod p^2\)
and \(P_I'(pu)\equiv P_I'(0)\bmod p\). This is a
bijection of the label space. At zero the weight
\(w_j(X)=\prod_{i=1}^{j}(X+i)\) and its derivative
have the recurrence
\(w_j(0)=j w_{j-1}(0)\),
\(w_j'(0)=w_{j-1}(0)+j w_{j-1}'(0)\),
starting with \(1,0\).
The [exact replay](verify_erdos404_mixed_taylor_layers.py)
updates an array of \(p\) cyclic bitsets of length \(p^2\),
one for each derivative class. It verifies all
16,974,593 labels for each of the eight templates.
Run the checker with CPython 3.12.3.

Choose one mask per label at zero in each of two
disjoint templates, and give these masks equal
probability. The selected laws then have uniform labels
at every start divisible by \(p\), with representatives
fixed across the boundary parameters.

## Removing a layer while averaging over a boundary digit

**Proposition (Ordinary-layer Fourier transfer averaged over an actual boundary digit).**
Consider an ordinary earliest layer, starting at an
integer \(n\equiv0\bmod p\) and ending just before
\(n+p\), with \(v_p(n+p)=1\). Suppose it uses two
independent laws on disjoint sites, each choosing one
fixed mask per mixed Taylor label with equal probability.
Fix a conductor \(p^b\) for the normalized
weights of the layer, with \(b\ge3\), and a primitive
frequency \(\beta\bmod p^{b-1}\) for the suffix after the
layer. At starts
\(n_v=n+p^{b-1}v\) for \(0\le v<p\),
sum the absolute product of the two Fourier amplitudes
over the \(p\) numerator lifts matching \(\beta\).
The average of this sum over \(v\) is at most \(1/p\).

Write \(R(X)=\prod_{i=1}^p(X+i)\) and \(G_v=R(n_v)/p\).
Each \(G_v\) is a unit. The correct numerator relation is
\(\alpha G_v\equiv\beta\bmod p^{b-1}\).
Modulo \(p^{b-1}\),
\[
 G_v=G_0+p^{b-2}vR'(n).
\]
Consequently the \(p\) lifts have the form
\(\alpha=\alpha_0-p^{b-2}\delta v+p^{b-1}z\), with
\(z\bmod p\), where \(\alpha_0\equiv\beta/G_0\bmod
p^{b-1}\) and \(\delta\) is fixed modulo \(p\).
The expansion of the inverse is valid since
\(2(b-2)\ge b-1\).

Write \(e_m(x)=\exp(2\pi i x/m)\), and let
\(P_I(n)\equiv x+py\bmod p^2\) and
\(d=P_I'(n)\bmod p\).
The mask phase is exactly
\[
  e_{p^b}(\alpha_0 P_I(n))\
  e_{p^2}(-\delta v x)\
  e_p(zx+v(\alpha_0d-\delta y)).
\]
For each \(x\) and \(s=\alpha_0d-\delta y\bmod p\),
there are \(p\) masks in the law, since \(\alpha_0\)
is a unit and there is one for each label \((x,y,d)\).
Let \(T_{x,s}\) be the sum of their base phases, so
\(|T_{x,s}|\le p\).
If \(L(v,z)\) is a layer Fourier amplitude, orthogonality
first in \(z\) and then in \(v\) gives
\[
  \sum_{v,z}|L(v,z)|^2
       =p^{-4}\sum_{x,s}|T_{x,s}|^2\le1.
\]
The factor \(e_{p^2}(-\delta vx)\) disappears after the
first orthogonality step. Cauchy–Schwarz for the two laws
now gives the stated average.

The later weights normalized by \((n_v+p)!\) are
integer polynomials in \(n_v\). Modulo \(p^{b-1}\) they
are independent of \(v\). Their phases are exactly
evaluated at \(\beta\) because the removed factor is
\(R(n_v)=pG_v\). This is why the estimate can be iterated
through the actual factorial window. If the boundary
digit cannot vary, the same \(z\)-orthogonality with the
uniform label \(x\) gives a child sum of at most one for
the two laws, including at \(b=2\).

**Proposition (Deterministic loss from two mixed Taylor differences).**
Keep the two laws of the preceding transfer. Take
\(n=n_0+p^r u\) with \(p\mid n_0\), \(p\nmid u\) and
\(r\ge2\). At conductor \(p^b\) for \(b=r+k\),
\(1\le k\le r\), take a primitive prefix
\(\alpha_0\bmod p^{b-1}\). In either law, select the
three masks with labels \((x,y,d)=(0,0,0),(0,1,0),(0,0,1)\)
at \(n_0\), writing their polynomials as \(P_0,P_1,P_2\).
Set
\[
 A_i=(P_i(n_0)-P_0(n_0))/p,\qquad
 B_i=P_i'(n_0)-P_0'(n_0),\qquad C=A_1B_2-A_2B_1 .
\]
Then \(C\) is a unit. The squared child amplitudes in
that law have sum at most
\[
  1-\frac{16}{p^5}\,
        \frac{\|\alpha_0 u C/p^k\|^2}{A_1^2+A_2^2},       \tag{2}
\]
where \(\|\cdot\|\) denotes distance to the nearest
integer. The absolute child product of the two laws
is correspondingly bounded by Cauchy–Schwarz. This
transfer holds at the prescribed boundary without
averaging over any boundary digit.

The labels give \(p\nmid A_1B_2\) and \(p\mid A_2,B_1\).
Since \(b\le2r\), the two phase differences in row
\(x=0\) relative to \(P_0\), as classes modulo one, are
\[
 \theta_i=\alpha_0 p A_i/p^b+\alpha_0u B_i/p^k .
\]
The term from a numerator lift \(p^{b-1}z\) cancels
inside this row. Eliminating the first summands gives
\(A_1\theta_2-A_2\theta_1=\alpha_0u C/p^k\bmod1\).
For centered representatives, Cauchy–Schwarz bounds
\(\|\theta_1\|^2+\|\theta_2\|^2\) below by
\(\|\alpha_0u C/p^k\|^2/(A_1^2+A_2^2)\).
The conditional law in the row has \(p^2\) equal
atoms. The two pairs with \(P_0\) give a deficit in
its squared Fourier magnitude of at least
\(4p^{-4}\sum_{i=1}^2\sin^2(\pi\theta_i)\).
The inequality \(\sin^2(\pi\theta)\ge4\|\theta\|^2\)
and the row's factor \(1/p\) in the child Parseval
sum yield (2).

At the highest conductor of an exact depth-\(r\)
jump, the layer starting at \(N-2p\) has \(b=r+1\)
and can use \(n_0=-2p\). Formula (2) gives an
\(r\)-independent positive loss there. For earlier
layers and larger \(k\), (2) can be small because
of the sizes of \(A_i\) and the phase distance.
A bound on its cumulative effect on the exceptional
frequency paths is still required.


## A density estimate at growing exact jump depths

**Theorem (Exponential density of local lifting at 257 under interior covers).**
Let \(p=257\), \(r\ge15\), \(W=p^a\) with \(2\le a<r\),
and \(D=J_p(W-1)\). Assume that for each
\(2\le j<a\) an exact size-\(j\) jump has a uniform
full local cover in a window of width \(W_j\le p^j\),
a multiple of \(p\), and that
\(\sum_{j=2}^{a-1} W_j/p^j\le1/100\).
Put
\[
 G=\sum_{\substack{\text{protected layers}\\
                    \text{before the terminal layer}}}
           v_p(\text{right boundary of the layer}).
\]
Here the protected layers are those in the union of
the smaller covering windows at all interior jumps
of size at least two. This placement, and hence \(G\),
is fixed by the offsets from \(N\) when \(p^r\mid N\).
One has \(G\le(D+1)/64\).

Among the exact-depth boundary parameters
\(u\in(\mathbb Z/p^D\mathbb Z)^\times\), the proportion
for which the local subset sums at \(N=p^r u\) can
fail to cover modulo \(p^{D+r}\) is at most
\[
             \frac{p}{p-1}\, r\,p^{\,r-D+2G}.             \tag{1}
\]
The weights are normalized by \((N-W)!\).
In particular, take \(W\) to be the least power of
\(p\) with \(W\ge4pr\). Then \(a<r\),
\(D\ge4r-1\), and the exceptional proportion is at
most \(p^{-2r}\). When \(a\le15\) the
[existing uniform covers](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes)
supply the hypotheses.

Partition the window into \(p\)-term layers, starting
at \(A=N-W\). Each interior size-\(j\) boundary is
congruent to \(A\bmod p^j\); its earlier cover fits
inside the window. Reserve their union and the nine
ordinary anchors in each untouched nonterminal layer.
By the predecessor induction for the smaller covers,
these reserved sites cover modulo \(p^D\). In detail,
an ordinary layer uses its anchors or lies entirely
inside a reserved window. At a higher jump, first
cover through the start of its reserved window using
the earlier sites, then use that window. This uses
disjoint sites at each composition even if some of
the reserved windows overlap. The resulting anchor law
selects a witness uniformly over these low residues.
It is independent of the two mixed Taylor laws in each
untouched nonterminal layer. Every such layer ends at
an ordinary boundary.

Each protected layer charges one ordinary valuation
digit plus its excess at the right boundary. The number
of protected layers is at most
\((W/p)\sum_{j=2}^{a-1} W_j/p^j\). Across all
nonterminal layers, the extra increments total at most
\(\sum_{j\ge2}\lfloor(W-1)/p^j\rfloor\le W/(p(p-1))\).
Since \(W/p\le D+1\), these bounds give \(G\le(D+1)/64\).

For a conductor \(p^\ell\) with \(D<\ell\le D+r\),
consider the sum over its primitive frequencies of
the absolute Fourier products of the independent
pair laws, leaving out the anchor factor for this
estimate. Average over all \(N\bmod p^\ell\) divisible
by \(p^r\), including classes of greater depth.
As layers are removed from earliest to latest, put
\(b=\ell-e\) for a layer whose normalized starting
valuation is \(e\).

* An untouched layer with \(b>r\) costs at most
  \(1/p\) by the averaged transfer. The top boundary
  digit and the \(p\) frequency lifts are integrated
  at this step. The remaining law uses the uniformly
  reduced boundary parameter and the suffix numerator
  \(\beta\bmod p^{b-1}\).
* For an untouched layer with \(b\le r\), the fixed
  boundary child sum costs at most one.
* A protected layer with valuation increment \(g\)
  has no pair law. Removing it costs \(p^g\):
  after division by the factor of valuation \(g\),
  multiplication by its unit part sends primitive
  numerators onto the primitive suffix numerators,
  each with \(p^g\) lifts. The suffix normalized
  weights depend only on \(N\bmod p^{b-g}\), so
  reducing \(N\) preserves the uniform law on its
  allowed residues.

All transfers apply uniformly to the fixed suffix
frequency. The terminal layer starts at valuation
\(D\). Its sum of primitive terms is at most
\(p^{\ell-D}\). Of the first \(\ell-r\) valuation
digits, at least \(\ell-r-G\) are crossed by
untouched layers with \(b>r\). Thus the averaged
primitive mass is at most
\[
 p^{\ell-D}p^G p^{-(\ell-r-G)}=p^{r-D+2G}.
\]
This bound remains valid if \(\ell-r-G<0\), by the
trivial nonnegative count of averaged layers.

The anchor law kills every nonprincipal character of
order at most \(p^D\). For the \(r\) higher shells sum
the averaged bounds above. The normalized weights
at each shell depend only on \(N\bmod p^\ell\), so
the bounds use the same uniform distribution when
lifted to the full period modulo \(p^{D+r}\).
If the sum of nonprincipal absolute Fourier amplitudes
is strictly less than one, Fourier inversion gives
positive mass at every target. Markov's inequality and
restriction to units \(u\) give (1). For a prescribed unit
class \(u\bmod p^s\), \(1\le s\le D\), conditioning
the original all-parameter average costs at most \(p^s\)
instead of \(p/(p-1)\). In particular that class has a
good completion whenever \(r p^{r-D+2G+s}<1\).

This is a full local lift for the good parameter classes.
Failure of the Fourier test may leave local coverage
undetermined. The absolute bound on the number of
exceptional classes from (1) can still grow with \(r\).
In particular, the first boundary \(N=p^r\) and
arbitrary prescribed classes are not certified by (1).
The all-boundary induction needs a separate estimate
on those classes, or a method to obtain strict loss
without averaging over the actual boundary digit.
## An obstruction to extending the boundary average pointwise

**Proposition (Integer surrogates preserve the averaged transfer but fail at the first boundary).**
Use the hypotheses and the least-power width \(W\ge4pr\)
of the density theorem at \(p=257\). There is a family
of positive integer weights on the same boundary
parameters \(N\ge p^r\) with \(p^r\mid N\) that
preserves the valuation offsets, the reserved coarse
covers, the mixed Taylor labels, and the boundary-digit
congruences used by the averaged transfer. The density
estimate holds for this family. At \(N=p^r\) its local
subset sums omit \(-1\bmod p^{D+r}\).

Write \(N_0=p^r\) and
\[
  w_j(N)=\prod_{i=1}^{j}(N-W+i),\qquad
  e_j=v_p(w_j(N)),\qquad M=p^{D+r}.
\]
The offsets \(e_j\) are independent of \(N\). At \(N_0\)
let \(z_j\) be the least positive representative of
\(w_j(N_0)\bmod p^{e_j+r-1}\).
Choose a positive integer \(\lambda_j\) so that
\(\lambda_j w_j(N_0)\equiv z_j\bmod M\).
This is possible since after division by \(p^{e_j}\)
the genuine weight is a unit. The congruence implies
\(\lambda_j\equiv1\bmod p^{r-1}\).
Set \(w_j^*(N)=\lambda_j w_j(N)\). These are positive
integers with the same valuations and the same first
\(r-1\) unit digits as the genuine weights.

Put \(Q=p^{D+r-1}\). The terms below valuation \(D\)
have total least positive representative less than
\(pQ/(p-1)\) since there are at most \(p\) per valuation.
In the last layer, pair the final \(p-1\) terms at
distances \(2i,2i-1\) from \(N_0\). In units of \(p^D\)
divide the two representatives further by \(p^{r-1}\).
They have the form \(t\) and \(\{-(2i-1)t\}\) for
\(0<t<1\). Their sum is at most \(2-1/(2i-1)\), since
on each linear interval the maximum is at its left
endpoint. Including the unpaired site gives last
layer height less than \((p-H)Q\), with
\(H=\sum_{i=1}^{(p-1)/2}(2i-1)^{-1}>2\).
Consequently the total height is below \(M-1\).
The \(w_j^*(N_0)\) reduce modulo \(M\) to exactly
these representatives, so they omit that target.

To check the transfer, write the normalized ratios
at any layer start \(i\) as
\(R_{ij}=w_j/w_i\). Then
\[
             R^*_{ij}=(\lambda_j/\lambda_i)R_{ij},
             \qquad \lambda_j/\lambda_i\equiv1\bmod p^{r-1}.
\]
They are \(p\)-integral polynomials in \(N\),
and their valuations are unchanged. They agree
with the genuine ratios modulo \(p^{r-1}\);
their derivatives also agree at that precision.
For a perturbation \(\delta\) of valuation \(h\),
the change in \(R^*_{ij}\) minus that in \(R_{ij}\)
is divisible by \(p^{h+r-1}\), since \(R_{ij}\)
has integer coefficients. In the ordinary-layer
transfer \(h=b-1\), so the perturbation formula
for a local mask is unchanged modulo \(p^b\).
For the step to the suffix, the divisor \(p\)
loses one digit and the variation of the unit
\(G^*_v\) still agrees with the genuine one
modulo \(p^{b-1}\). All normalized suffix
ratios have the required periodicity. The same
fixed mask representatives as in the genuine
transfer give uniform mixed labels. The base
phase \(e_{p^b}(\alpha_0 P_I(n))\) can be replaced
by the corresponding surrogate phase, which
has modulus one. Orthogonality therefore gives
the same average bound, and the low-conductor
transfer uses the same uniform labels.

For a reserved interior size-\(j\) cover,
\(p^j\le W/p<4pr\) and \(W_j\le p^j/100\).
Thus \(J_p(W_j-1)\le W_j/(p-1)<r/24\)
and \(j<\log_p(4pr)<r/2\) for the stated range.
Its local precision \(J_p(W_j-1)+j\) is at
most \(r-1\) and the cover is retained. The
ordinary anchors are retained at precision
one as well. This gives the same coarse-uniform
law and the same shell costs as in the density
theorem. In particular its bound (1) also
applies to the surrogates.

The construction can also use the representatives
of the [prescribed-target surrogates](ERDOS_404_TARGET_BUFFERS.md#why-the-anchored-target-still-needs-exact-high-digits)
at \(N_0\), when that proposition's anchored-witness
hypothesis holds. Indeed, divide their weights in
the window by \(p^{J_p(N_0-W)}\) and multiply by the
inverse of the unit part of \((N_0-W)!\) modulo
\(M\). These residues also agree with the
genuine normalized weights modulo
\(p^{e_j+r-1}\), as needed to choose the same type
of multipliers. Thus even the anchored-target
failure can coexist with the averaged transfer.
A proof of the exceptional classes needs information
that distinguishes the exact factorial weights from
these constant unit rescalings.
## A fixed-boundary estimate from overlapping frequency bands

**Proposition (Deterministic highest-shell savings from logarithmic shears).**
Fix \(p=257\), an exact boundary \(N=p^r u\) with
\(p\nmid u\), and a terminal width \(W<p^r\) divisible
by \(p\). Normalize by \((N-W)!\). Put \(g=J_p(W-1)\)
and \(q=r+g\), and let \(s\) be the largest valuation
of a factor in the window strictly before \(N\).
Assume \(r\ge g+s\).
Use two disjoint mixed-template laws in each of \(l\)
active nonterminal layers. Each law uses one uniform
mask per value digit \(x\), with second value digit fixed.
In \(m\) of those layers also take the derivative digit
uniformly, choosing one mask per pair \((x,d)\).
Select these \(m\) layers to end in exact size-one
carries and to have starting valuation at most \(g-2\).

Let \(H\) bound the absolute specialized value at zero
of any mask sum formed in either law. The absolute
product of the two resulting Fourier laws, summed
over primitive numerators modulo \(p^q\), is at most
\[
  (1-1/p)\,p^{\,r+g-l-m}\exp(4\pi H/p^r).                 \tag{3}
\]
In particular, one can take \(W=\Theta_p(r/\log r)\)
and obtain \(p^{r-\Omega_p(r/\log r)}\) for the highest
shell of this short terminal window at every exact
boundary, with a choice of laws using only the verified
ordinary-layer templates.

Write \(R_i(X)\) for the factorial product from the
window start to the start of layer \(i\), with boundary
variable \(X\) and specialization \(X=0\). Put
\(A_i=R_i(0)\), \(e_i=v_p(A_i)\) and
\(L_i=R_i'(0)/A_i\). The derivative ratios are sums of
cofactor reciprocals, so \(v_p(L_i)\ge-s\).
For a joint mask, write \(V(X)=\sum_i R_i(X)P_i(X)\)
with the \(P_i\) in their local layer normalizations,
and set \(V_0=V(0)\), \(V_1=V'(0)\).
We have \(q\le2r\) and \(V(N)\equiv V_0+p^ru V_1
\bmod p^q\).

At a base numerator \(a\), vary the high band
\(z\bmod p^{g+s}\) and one lower digit \(b_i\bmod p\)
for each selected layer using
\[
 \alpha=a+p^{r-s} z+
      \sum_{\text{selected }i}
       \bigl(p^{g-e_i-1}-uL_i p^{q-e_i-1}\bigr)b_i
            \pmod {p^q}.
\]
The lower positions \(g-e_i-1\) are distinct and
positive. The shear terms have valuation at least
\(r-s\), because \(e_i\le g-1\). The lower positions
sit below the high band since \(r-s\ge g\).
These choices partition the primitive numerators
into panels of \(p^{g+s+m}\) elements. In fact one can
take each base with the specified low positions and
the whole high band zero, then recover the low
digits first and the high band after subtracting
the shear.

Use the additive character \(\chi\) of \(\mathbb Q_p\)
that is trivial on \(\mathbb Z_p\) and on a class
\(a/p^h+\mathbb Z_p\) has value \(\exp(2\pi i a/p^h)\).
Writing \(e(y)=\exp(2\pi i y)\) for real \(y\), the
mask phase on a panel is its base phase times
\[
 \chi\left(\frac{zV_0}{p^{g+s}}+
       \sum_{\text{selected }i}
           \frac{b_i u(V_1-L_iV_0)}{p^{e_i+1}}\right)
   e\left(\frac{V_0}{p^r}\sum_{\text{selected }i}
                       \frac{b_i}{p^{e_i+1}}\right).
\]
The high band and shears multiply the \(p^ru V_1\)
term by an integral phase. This gives the displayed
identity including the small final factor.

The vectors from the first exponential are
orthogonal over the panel variables for distinct
mask tuples in either law. Summing \(z\) first
kills pairs with unequal \(V_0\bmod p^{g+s}\).
For an equal-value pair take the earliest layer
\(i\) with different masks. Their \(x\) digits agree
because later values have higher valuation. Thus
\(i\) is selected and its derivative digits differ.
Its value difference in local units is divisible
by \(p^2\). The next physical layer starts at
valuation \(e_i+1\), so its \(x\) digits must agree
as well by comparison modulo \(p^{e_i+2}\).
In \(V_1-L_i V_0\), the derivative of the multiplier
in layer \(i\) cancels. Its surviving difference
has valuation exactly \(e_i\).
The next layer's contribution has valuation at least
\(e_i+1\), since \(L_{i+1}-L_i\) has valuation at least
\(-1\) and the next value difference is divisible
by \(p\). For any farther layer \(j\), the same
estimate uses the largest valuation \(s_{ij}\)
between the starts. The intervening factors include
at least two multiples of \(p\), so
\(e_j-e_i\ge s_{ij}+1\), and
\(v_p(L_j-L_i)\ge-s_{ij}\). Its contribution
also vanishes modulo \(p^{e_i+1}\).
Summing the \(b_i\) digit kills the pair.

Each law has \(p^{l+m}\) equally weighted mask tuples.
By this orthogonality the Euclidean norm of the ideal
Fourier amplitude on one panel is
\(p^{(g+s-l)/2}\). For the final exponential use its power
series in \(V_0/p^r\). The multiplier
\(\sum b_i/p^{e_i+1}\) and each of its powers have
absolute value at most one. Orthogonality bounds the
Euclidean norm of the term of order \(k\) by
\(p^{(g+s-l)/2}(2\pi H/p^r)^k/k!\).
The triangle inequality and then Cauchy–Schwarz
give \(p^{g+s-l}\exp(4\pi H/p^r)\) for the absolute
product sum on a panel. Multiply by the number of
primitive panels \((1-1/p)p^{r-s-m}\) to get (3).

For the stated asymptotic, take \(W\) to be the largest
multiple of \(p\) up to \(r\log p/(2\log r)\).
Then \(H\le W!\le p^{r/2+o(r)}\). Activate all
\(l=W/p-1\) nonterminal layers for the scalar laws.
There are at least \(l-1-W/p^2\) ordinary layers
available for the derivative labels, while
\(g-l\le W/(p(p-1))\).
The net saving \(m-(g-l)\) is a positive constant
times \(W\). This estimate uses the genuine coefficient
relations across layers and gives an absolute sum on
the short highest shell at a prescribed boundary.
The bound still grows with \(r\).

For longer windows, write the specialized value as
\(V_0=p^r c+a_0\) with centered remainder \(a_0\).
The residual exponential then adds the *same* wrap
integer \(c\) to each lower-digit phase numerator
\(u(V_1-L_i V_0)\). The remaining phase only involves
\(a_0/p^r\). The short-window proof takes \(c=0\).

For \(m>0\), let \(e_*\) be the largest selected
starting valuation. Group the masks by \(c\bmod
p^{e_*+1}\). Within each class the wrap is a common
unit-modulus multiplier on the panel. The same
orthogonality estimate and power series, now
with \(|a_0/p^r|\le 1/2\), bound the norm from
a class of probability mass \(\mu\) by
\(e^\pi p^{(g+s-l)/2}\sqrt{\mu}\).
If there are at most \(C\) classes in either law,
summing their norms costs at most \(\sqrt C\)
by Cauchy–Schwarz. Hence the factor
\(\exp(4\pi H/p^r)\) in (3) can also be bounded by
\[
 e^{2\pi}\min\bigl\{p^{e_*+1},\
                  2\lfloor H/p^r+1/2\rfloor+1\bigr\}.
\]
This handles moderate wrap. For a linear width,
the class count can use up the savings. Even
though the same \(c\) shifts every numerator,
the phases have different denominators. A bound
for linear windows still needs to control the
wrapped derivative labels jointly with the
specialized values.
## Wrapped collisions in linear windows

**Proposition (Boundary-averaged collisions of wrapped Taylor labels).**
Keep the two laws and the hypotheses of the
fixed-boundary proposition, with \(m\ge1\).
Set \(h=1+\max e_i\) over the selected layers,
so \(h\le g-1\). For each law and each unit \(u\),
let \(M_i(u)\) be the collision probability of the label
\[
 \left(V_0\bmod p^{g+s},\ c+uV_1\bmod p^h\right),
 \qquad  V_0=p^r c+a_0,\quad |a_0|<p^r/2 .
\]
Then the absolute primitive product mass at conductor
\(p^{r+g}\) is at most
\[
 e^{2\pi}(1-1/p)p^{r+g}\sqrt{M_1(u)M_2(u)} .
\]
Averaging over uniform units modulo \(p^h\) gives
\[
 \mathbb E_u M_i(u)
 \le \left(1+\frac{p}{p-1}m\right)p^{-l-m}.
\]
Thus the same factor \((1+\frac{p}{p-1}m)p^{-l-m}\)
bounds the average of \(\sqrt{M_1M_2}\).
These estimates have no archimedean cutoff on \(V_0\).

For the pointwise estimate, vary a full lower band
\(b\bmod p^h\) and the top band \(z\bmod p^{g+s}\)
by taking
\[
       \alpha=a+p^{g-h}b+p^{r-s}z .
\]
These bands are disjoint and avoid digit zero.
Apart from the base phase the mask contributes
\[
 e_{p^{g+s}}(zV_0)\,e_{p^h}\big(b(c+uV_1)\big)
      \exp(2\pi i b a_0/p^{r+h}).
\]
Here \(e_k(y)=\exp(2\pi i y/k)\).
For the term of order \(j\) in the last exponential's
power series, the absolute contribution of each label
class is at most its probability times \(\pi^j/j!\).
Orthogonality over \(b,z\), followed by multiplication
by \((b/p^h)^j\) of modulus at most one, bounds the norm
of the term by
\(\sqrt{p^{g+s+h}M_i(u)}\,\pi^j/j!\).
Sum in \(j\), apply Cauchy–Schwarz to the two laws
on a panel, and multiply by the number of panels.

For the average, take a pair of distinct masks with
equal first label and let \(j\) be the earliest differing
layer. By the argument for the fixed-boundary estimate,
\(j\) is a selected layer and
\(v_p(\Delta(V_1-L_jV_0))=e_j\).
As \(v_p(\Delta V_0)\ge g+s\) and \(v_p(L_j)\ge-s\),
also \(v_p(\Delta V_1)=e_j\).
Thus the second-label collision determines at most one
class of \(u\bmod p^{h-e_j}\), of probability at most
\(\frac{p}{p-1}p^{e_j-h}\).
For a fixed first mask and all derivative digits of the
second, equality of the first label determines at most
one scalar digit vector of the second. Its first differing
scalar digit would otherwise give a nonzero difference
at that layer's valuation, below \(g+s\). The conditional
probability of matching the first label is therefore at
most \(p^{-l}\). The earlier selected derivative labels
must also agree, which costs \(p^{-m_{<j}}\), where
\(m_{<j}\) counts selected layers before \(j\).
The selected valuations increase by at least one each,
so \(e_j-h-m_{<j}\le-m\).
Sum the bound over the \(m\) choices of the first
difference and add the diagonal probability \(p^{-l-m}\).

At \(g+s=r\), the two label components are exactly
the centered low residue and high quotient of the
actual sum \(V(p^ru)\) modulo \(p^{r+h}\). More
generally each label groups \(p^{r-g-s}\) residues
of this modulus. Thus \(M_i(u)\) lies between the
actual collision probability modulo \(p^{r+h}\)
and \(p^{r-g-s}\) times that probability, by
Cauchy–Schwarz within each label class. This explains
why the averaged estimate alone cannot control a
particular unit \(u\) by recovering just the lower
Taylor labels.
