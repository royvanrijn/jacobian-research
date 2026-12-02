# Shared scales in exact bilinear tree histories

A common multiplicative scale can carry the original radical
supports through (BS1). On a pair of larger histories the common
scales can be replaced by a product relation in each paired block.
Even the normalized splits of the trees can retain all original
supports when two paired blocks are used and their orientation is
chosen appropriately. This gives a signed upper bound for histories
carrying original complete labels. It leaves open the lower bound
that would distinguish their actual three-letter incidence.

[Exact bilinear split (BS1)](ABC_AUXILIARY_BILINEAR_SPLIT.md#an-exact-integer-transformation-and-its-unit-laws)
[Support-product unit supply (MSU1–MSU2)](ABC_MULTIPLICATIVE_SPECTATOR_UNIT_SUPPLY.md#uniform-mixing-at-auxiliary-primes)
[Paired-product tree law (AT1–AT2)](ABC_SIGNED_AUXILIARY_TREE_COMPARISON.md#the-tree-estimate-and-the-law-of-shared-slots)
[Two-sided cancellation (CT1–CT2)](ABC_TWO_SIDED_AUXILIARY_TREE_CANCELLATION.md#hypotheses-and-the-two-sided-projection)

## Shared spectator scales and complete-label reconstruction

Fix \(L,H,h>0\), put \(n=X^L\), and take the height limit
at fixed \(L\). Use a fixed number \(m\) of slots, each with a
dictionary of original rows \((A_i,B_i,C_i)\) of positive integers
bounded by \(X^H\). The original caps, primitivity, and repair
conditions can be retained when present. Assume that \(B_i\)
identifies the row in its slot and
\[
                         r_i=\operatorname{rad}(B_i)\le n^h.
\]
This uniqueness applies to an induced complete-label matching.
Take an odd positive integer \(M\) fixed at the given \(L\). At a
prime \(q\), assume all original values are units, and
\(\gcd(M,q-1)=1\). Put
\[
 \mu_M(B)=H_M(B)/B,\qquad
 H_M(B)=\prod_{p\mid B}p^{\max(M,v_p(B))},\qquad
 E_i=H_M(B_i)/r_i^M.
\]
In each of a fixed set of paired blocks \(I_{1,b},I_{2,b}\),
choose spectator units \(S_i\) with
\(\prod_{I_{1,b}}S_i=\prod_{I_{2,b}}S_i\), independently of the
original rows. Here the blocks on each side partition its slots
and all blocks are nonempty. The spectators can have the uniform
law on this subgroup, or a relative density \(1+O_m(\rho)\)
against it. For the second construction, use independent
\(1+O(\rho)\) unit slots on a connecting bipartite graph for each
paired block and set \(S_i\) to the incident-slot product. The
surjective pushforward in (AT1) gives the claimed density. One
can also sample all but one \(S_i\) per component independently
and solve the product relation for the last.

Choose positive representatives for \(S_i\) when making the
integer transformation. In (BS1) set
\[
 R_i=\mu_M(B_i)S_i^M,\qquad
 B_i'=E_i(r_i S_i)^M,\qquad
 x_i=(B_i'/E_i)^{1/M}\pmod q=r_i S_i\pmod q.
                                                               \tag{SS1}
\]
The root in the field is unique. The \(T_i\) in (BS1) can
be any positive representatives of valid residues, including
choices made after the spectators. Each original additive defect
is multiplied by \(R_i\) exactly. If integer representatives are
at most \(q\le 2n^\beta\) with fixed \(\beta\), all auxiliary
integers have polynomial height at the given \(L,M\). For
\(M\ge K/L\), taking \(M\) odd and \(K>0\) fixed, the possible
\(E_i\) have a catalogue of size \(n^{H/K+o_X(1)}\) per slot.
Indeed \(E_i\le X^H\) and
\(\operatorname{rad}(E_i)^{M+1}\mid B_i\), so the support
radical is at most \(n^{H/K}\). The number of possibilities on one
such support at polynomial height is \(X^{o_X(1)}\) uniformly.
[Uniform enumeration on fixed supports](ABC_EFFECTIVE_RADICAL_BUDGET.md#fixed-supports-and-polynomial-prime-prices)

Conditional on the original rows, \(x_i\) has the uniform law,
or the same relative density bound, on the coset described by
\[
 \frac{\prod_{I_{1,b}}x_i}{\prod_{I_{2,b}}x_i}
 \equiv P_b\pmod q,\qquad
 P_b=\frac{\prod_{I_{1,b}}r_i}{\prod_{I_{2,b}}r_i}.
                                                               \tag{SS2}
\]
Let \(s=\max_{t,b}|I_{t,b}|\). If \(q>n^{2sh}\), the left
side uniquely determines the exact rational \(P_b\). Indeed a
reduced representative has positive numerator and denominator
at most \(n^{sh}\). Two distinct such rationals differ by a
nonzero cross determinant of absolute value less than \(q\).
The denominators on the construction are units.

Suppose the product \(J\) of primes dividing two or more of the
\(r_i\)'s is at most \(n^\sigma\). Given the \(P_b\)'s, record
\(J\) at a cost at most \(n^\sigma\). Every prime outside \(J\)
in a numerator or denominator belongs to exactly one original
slot in its corresponding block and side. Assign these primes to
their slots, then assign the primes in \(J\) to arbitrary subsets
of slots. There are \(X^{o_X(1)}\) such assignments for fixed
\(m,H,h,L\), since all the radical products have polynomial
height. Each assignment gives all the \(r_i\)'s, each \(r_i\)
gives \(X^{o_X(1)}\) choices of \(B_i\), and the injectivity
assumption gives the original row. In particular, the transformed
\(B_i'\) residues alone have at most
\[
                         n^{\sigma+mH/K+o_X(1)}
                                                               \tag{SS3}
\]
possible original labelled histories under these assumptions.
If the \(E_i\)'s are supplied, the exponent \(mH/K\) is absent.
For a single pair the shared support is \(\gcd(r_1,r_2)\).
For arbitrary fixed \(m\), separate bounds
\(\gcd(r_i,r_j)\le n^{\sigma_0}\) give
\(J\le n^{\binom m2\sigma_0}\).

In the balanced occurrence regime, \(h=d+\tau\) with \(d=1/3\)
and small fixed balance allowance \(\tau\). A matching has an
actual one-role radical dictionary of size \(n^{d-o_X(1)}\) in
the saturated limit by the same support enumeration. Consequently
for any fixed \(\beta>2sh\), one can choose \(\tau\) and the
cardinality allowance sufficiently small for (MSU1–MSU2).
There are good primes \(q\in[n^\beta,2n^\beta]\) on the fixed
progression with \(\gcd(M,q-1)=1\), at each fixed budget. All
three original letters are units there when all three radical
caps are at most \(n^h\). The relative density error is
\(O_m(n^{-\gamma})\) for a fixed \(\gamma>0\).
For primitive rows at height \(X/2<C\le X\) and total radical
at most \(n\), the excluded tuples \(J>n^\sigma\) have a power
loss below total exponent \(m/3\) for every fixed \(\sigma>0\)
and sufficiently small fixed \(L\), with the usual \(X^\varepsilon\)
allowance. This is the prescribed-pool argument in (NR2): select
a pair sharing mass \(>\sigma/\binom m2\), fix the first row
and discount its support on the second by (EB5). The budget
threshold may depend on \(\sigma,m\).
[Shared-prime exclusion in the height-first setting](ABC_PROJECTIVE_SUM_NUMERATOR_RADICALS.md#private-denominator-primes-and-support-records)

## Turning scale cosets into the signed tree law

Use \(r=2^\ell\) slots on each side and the constants and
recursion from (AT1). Use the \(x_i\)'s of (SS1) as the actual
leaf variables. For each node \(v\), let \(c_v\) be the product
of the \(r_i\)'s at its descendant leaves. Conditional on the
original rows, rewriting a diagram on the \(S_i\)'s amounts
to replacing \(C_{j,\pm}\) by \(C_{j,\pm}c_{j,\pm}\).
All \(H\)'s, \(p\)'s and arguments \(y\) are identical under
this replacement. The required child relation holds because
\(c_{j,\pm}\) is the product of the two factors at that child.
The modified coefficients are fixed before sampling spectators.
Thus (CT1–CT2) applies to the raw scale cosets, with additive
\(O_\ell(\rho)\) error by the one-tree norms in (AT2).
The constants and masks may be chosen as any functions of the
original history before sampling, provided the stated unit,
consistency, and mask bounds hold for each history.

For example, in the setting of (CT2) on both sides, with
parameters \(p_t,\nu_t\) for side \(t=1,2\), and any complex
weight \(F\) of the original histories with \(|F|\le1\), one has
\[
 \big|\mathbf E F\,W_1\overline{W_2}\big|
 \ll_\ell
      (p_1^2+\nu_1+q^{-1/4})(p_2^2+\nu_2+q^{-1/4})+\rho .
                                                               \tag{SS4}
\]
Here \(W_1,W_2\) are the diagram values from (AT1).
The parameters in this display are uniform upper bounds over
histories, and the expectation permits any distribution of
original histories chosen before the spectator units. This
allows weights obtained from the exact \(P_b\)'s, since these
ratios are fixed by the original history. The proof uses the
relative density on the raw scale coset.

## Reconstruction from normalized split data

At every valid node put \(z_j=-y_{j,-}/y_j\). Its two children
satisfy \(y_{j,+}-y_{j,-}=y_j\), so \(z_j\) is a unit
different from one. For any prescribed original genuine row
\((A,B,C)\), any fixed nonzero scale \(R\) modulo \(q\) and this
\(z_j\), there is a unique valid \(T\) modulo \(q\) in (BS1)
satisfying
\[
       B'/C'=z_j,\qquad
       (y_{j,+},y_{j,-})=(y_j A'/C',-y_j B'/C').
                                                               \tag{SS5}
\]
This follows by the explicit bijection in (BS2), and a positive
integer representative of \(T\) still preserves the exact
defect identity. At fixed \(R\) the same chosen row can be
used at every node, or a different original genuine row can be
used at each node. For (SS5), choose \(T\) after computing the
tree splits. The assertion is about the normalized split and
does not require the chosen \(T\)'s to be independent.

**SS6.** Take two paired blocks containing the two distinguished
leaves with addresses \(+ -\cdots-\) and \(- -\cdots-\) in
different blocks in each diagram, one distinguished leaf per
block per diagram. Assume each block has the same number of
leaves as its partner across the diagrams. The other paired
blocks may be arbitrary. Take the fixed tree constants
common to all original histories. On the valid part of the law,
the two arrays \((z_j)_j\), the constants and \(q\) admit lists
of at most \(n^{\sigma+o_X(1)}\) original histories with
\(J\le n^\sigma\), provided
\[
 q>n^{2h\max\{|I_{1,1}|+|I_{1,2}|,\ \max_{b\ge3}|I_{1,b}|\}}.
\]
The second maximum is zero if there are only two blocks.
This bound involves no repair tail catalogue.
In particular put each distinguished leaf in a singleton block
and partition the other leaves into pairs. The resulting
\(b=r/2+1\) blocks require just \(q>n^{4h}\) at any fixed
depth. They meet the hypotheses of (CT2) on both sides. For \(\ell\ge3\),
use the strict block count. At \(\ell=2\), the unique pair joins
different bottom siblings of one quartet, so the second cycle
criterion applies.
[Explicit depth-two kernel](ABC_QUARTET_MELLIN_KERNEL.md#the-quartet-coefficient-formula)

To verify the reconstruction, let \(M_v\) be the product
of the raw leaf variables below a node, and write
\[
  \frac{y_{j,+}}{y_{j,-}}
       =\frac{z_j-1}{z_j}
       =\frac{s_{j,+}H_{j,-}}{s_{j,-}H_{j,+}} .
\]
The split data therefore determine the ratio \(H_{j,-}/H_{j,+}\).
At the root, prescribe \(H_{\mathrm{root},+}=1\). The ratio
gives \(H_{\mathrm{root},-}\), hence \(p_{\mathrm{root}}\)
and both subtree products. At a child the incoming \(X\)'s
and its subtree product \(M_j\) are now known, and the ratio
gives \(M_{j,-}/M_{j,+}\). Because \(M_{j,-}M_{j,+}=M_j\),
there are at most two choices. Each choice specifies the
\(H\)'s and \(p_j\), so this continues recursively, leaving
at most \(2^{r-2}\) normalized leaf assignments per diagram.

The root prescription uses a scale freedom in the actual raw
leaf assignment. Multiply just the two leaves
\(+ -\cdots-\) and \(- -\cdots-\) by \(t\in\mathbb F_q^\times\).
Then all \(H_{j,\pm}\) and \(p_j\) are multiplied by \(t\).
To see this, the \(X\)'s at the root are unchanged. At each
child the first \(X\) is the parent's \(p\), so acquires a
factor \(t\). The second \(X\) is inherited from the selected
side of the parent. When its subtree contains a designated
leaf, that leaf always descends along its minus edges.
Thus each side has exactly one \(t\) factor, supplied by its
current \(X\) or its subtree product. The identity for the
\(H\)'s gives the identity for \(p_j\) at every node. Hence all
\(y\)'s are multiplied by \(t^{-2}\) and the \(z\)'s stay
fixed. Choosing \(t=1/H_{\mathrm{root},+}\) makes the true
leaf assignment occur on the reconstruction list.

If two such root normalizations use factors \(t_1,t_2\), the
first two block ratios in (SS2) change by \(t_1/t_2\), because
each block contains one distinguished leaf per diagram. Their
quotient is thus invariant. Each later block ratio is itself
invariant, since its leaves are unchanged. The resulting list of
vectors
\[
                   \mathcal I=(P_1/P_2,P_3,\ldots,P_b)
\]
has length at most \(2^{2r-4}\). In the first coordinate,
\[
 P_1/P_2=
 \frac{\left(\prod_{I_{1,1}}r_i\right)\left(\prod_{I_{2,2}}r_i\right)}
      {\left(\prod_{I_{2,1}}r_i\right)\left(\prod_{I_{1,2}}r_i\right)} .
\]
Each numerator and denominator has at most the number of factors
in the first two blocks of one diagram. Each later invariant has
at most the corresponding block size in factors on each side.
Thus rational reconstruction applies at the stated scale. The
same prime assignment argument as in (SS3) recovers all original
supports at price \(n^{\sigma+o_X(1)}\). Every slot lies on one
side of exactly one signed product, and \(J\) accounts for any
cancelled support. The repair tails are unused because the
inversion starts directly from the normalized tree arguments.

The valid part has relative probability \(1-O_\ell(q^{-1})\).
For the exact uniform coset the two marginal leaf arrays have
independent uniform units within each diagram. At a fixed node,
condition on outside leaves and the node's subtree product.
The inherited \(X\)'s and the status of all its ancestors are
then fixed, since all ancestor products are fixed. The product
on the plus child is uniform, so the ratio of the two child
products takes each possible value with probability at most
\(2/(q-1)\). Thus a first vanishing \(p_j\) at that node has
probability at most \(2/(q-1)\). Take a union bound and use the
relative density bound for the near-uniform law.

## Several auxiliary primes in one integer history

**SS7.** Use the singleton and pair blocks in (SS6). Take a fixed
number \(k\) of distinct good primes \(q_j\in[n^\beta,2n^\beta]\)
with \(\gcd(M,q_j-1)=1\) and put \(Q=\prod_{j=1}^k q_j\).
If \(k\beta>4h\), the two arrays of normalized split ratios at
these primes, with fixed known tree data at each prime, recover
the original histories with \(J\le n^\sigma\) at the same
\(n^{\sigma+o_X(1)}\) list size. In particular \(\beta\) may
be any fixed scale above the dictionary exponent allowed in
(MSU1–MSU2).

Choose the spectator arrays independently at the separate primes,
conditional on the original history. For each slot choose one
positive integer \(S_i\le Q\) with the prescribed residues by the
Chinese remainder theorem. The transformations (SS1) then give
the desired scale at each prime. At each internal node, a single
positive \(T\le Q\) can be chosen by the Chinese remainder
theorem from the residues prescribed by (SS5) on the valid
locus. The integer \(R\) for that node can be any positive unit
at all test primes, including an \(R\) given by (SS1). Thus all
the reductions are reductions of the same exact integer BS
identities, with polynomial auxiliary height at the given
\(L,M,k,\beta\).

At an individual prime the reconstruction up to gauge still
gives at most \(2^{2r-4}\) candidate residue vectors, even when
that prime is too small to recover the exact rational numbers.
Take their Cartesian product and combine each tuple modulo
\(Q\). The actual invariant vector is on this list of at most
\(2^{k(2r-4)}\) candidates. The original radicals are units
at every test prime. Rational reconstruction is now unique
per vector, since each numerator and denominator is at most
\(n^{2h}\) and \(Q>n^{4h}\). The prime assignment and support
bounds finish the argument. A union bound gives an exceptional
probability \(O_\ell(k n^{-\beta})\) for validity of all the
diagrams.

For \(Z_j=W_{1,q_j}\overline{W_{2,q_j}}\) let \(D_j\) denote
the right hand side bound in (SS4) at \(q_j\), including its
implied constant and the actual relative density error. The
one-prime CT1 bound with its AT2 error may also be used for
\(D_j\). Any weight \(F\) of the original histories with
\(|F|\le1\) satisfies
\[
                         \left|\mathbf E F\prod_{j=1}^k Z_j\right|
                               \le\prod_{j=1}^k D_j .
\]
Indeed the spectator arrays, and hence the diagram values,
are conditionally independent across primes before taking the
integer representatives. All tree coefficients and masks must be
fixed given the original history, before the spectators. An
individual power error \(D_j\ll n^{-\gamma_0}\) uniformly across
the chosen primes consequently gives \(O_{\ell,k}(n^{-k\gamma_0})\).
Here \(k\) is fixed before the height limit. The statement gives
an amplified signed upper bound for one actual integer history.

## The effect of discarding the paired product conditions

Consider the singleton and pair blocks, one prime, and fix
the common tree constants. Let \(E\) be the set of true
invariant vectors \(\mathcal I\) modulo \(q\) from the allowed
original histories. There are at most \(n^{2rh}\) such
vectors, since all the \(2r\) original radical supports are
integers at most \(n^h\). Under the actual law the valid
normalized split arrays admit a candidate in \(E\).
If both raw leaf arrays are instead entirely independent
uniform units, that event has probability at most
\[
                    2^{2r-4}\frac{|E|}{(q-1)^{b-1}} .
\]
In the independent law, all blocks are independent, and each
raw block ratio is a uniform unit. The \(b-1\) invariants are
therefore independent uniform units as well. Conditional on a
valid pair of normalized split arrays, every root-normalized
leaf assignment has exactly \((q-1)^2\) original gauge lifts.
All lifts have equal probability in this law. If any assignment
gives an invariant in \(E\), that conditional probability is
at least \(2^{-(2r-4)}\), by the reconstruction list size.
This proves the bound. With \(b-1=r/2\) and \(q\ge n^\beta\)
for fixed \(\beta>4h\), the probability tends to zero at a
power rate. The event has actual probability \(1-O_\ell(q^{-1})\).
Thus the arithmetic dependence persists in the normalized data
even after the common scales are suppressed.

## Coordinating the three original roles

The marked \(B\)-support can be any one of the original three
roles. For a genuine positive row \((a,b,c)\), use
\((b,a,c)\), \((a,b,c)\), or \((a,-c,-b)\) to mark \(a\),
\(b\), or \(c\), respectively. The signed version of (BS1) is
the same polynomial identity. Use \(|B|\) for the minimal
repair, and insert the known sign in the decoded residue:
\[
        x_i=(\operatorname{sgn}(B_i)B_i'/E_i)^{1/M}
              =\operatorname{rad}(|B_i|)S_i \pmod q .
\]
The auxiliary coordinates for the signed orientation may
be signed integers. The underlying original primitive row
and its three caps stay as prescribed.

An original row may occupy several slots, once for each
marked role. The prescribed repetition among slots survives
decoding, since a complete coordinate in any role identifies
its row in the original matching. In particular one can
include all three radical supports of a single genuine row
in the same statistic. Since the three original supports
are pairwise coprime, these repetitions create no within-row
shared prime in \(J\). Between different original rows \(J\)
is bounded by the shared support of those complete rows, so
the same prescribed-pool exclusion applies to independently
chosen original rows, with the multiplicity of their fixed
marked slots irrelevant to that exclusion. The local signed
upper bound still permits different masks for the marked
roles as in (CT2).

## Scope of the signed comparison

Independently chosen uniform bilinear split ratios at fixed
scales carry zero information about the original genuine rows.
In fact their law is the same for all such rows. With \(N\)
equally weighted histories, \(K\) side records and lists of
size at most \(D\), the average decoding success from such
ratios is at most \(KD/N\). To prove this, fix the ratio data.
Taking the union of the lists over the \(K\) records gives at
most \(KD\) histories and the conditional law of the original
history is uniform. This also proves the assertion for
randomized side records. If the ratio laws are \(1+O(\rho)\)
relative to a common law the bound acquires the factor
\(1+O(\rho)\).

The correlated ratios in (SS6) retain information because they
use the actual recursion on the original-root scale cosets.
Adapting the bilinear split to those ratios is consistent with
exact arithmetic. For each valid normalized split, however,
every genuine input row can realize it through a choice of
\(T\) as in (SS5). The decoration alone supplies no signed
lower bound sensitive to the genuine matching. Such a lower
bound would have to use the recovered original labels together
with the three separate residue masks, or a further arithmetic
relation coupling those labels to the spectators. The upper
bound (SS4) and the decoding theorem (SS6) supply compatible
conditions for that step, while the unrestricted abc exponent
still requires the incidence lower bound.

## A positive symmetric statistic and its Mellin overlap

**SS8.** Use two identical diagrams, with the same
paired blocks, fixed tree constants, and fixed masks.
Take the original history on each side independently
with the same law. For one diagram let \(K(v)\) be
the conditional expectation of its value \(W\) under
independent uniform leaf units with block products
fixed to \(v\). For an original history \(H\), write
\(R(H)\) for the vector of products of the marked
radicals in its blocks. With exact uniform spectator
law, the paired signed mean equals
\[
  \mathbf E_{v}\left|\mathbf E_H K(v R(H))\right|^2
    =\sum_\chi |\widehat K(\chi)|^2
                         |\mathbf E_H\chi(R(H))|^2 .
                                                               \tag{SS8}
\]
The group is the product of one unit group per block.
For the same original histories at several primes use
the product of the probe groups and the product of
their respective \(K\)'s.

In fact the common spectator block vector \(v\) is
uniform and the two arrays are independent given
that vector and the original histories. On a fixed
side, multiplication by the original radicals takes
the leaf law to the uniform law with block products
\(v R(H)\). Averaging the two independent histories
gives the squared mean. Multiplicative Parseval
gives the last expression. At several primes the
spectators are independent conditional on the same
history, so the identical argument uses its joint
radical-product vector.

This is nonnegative, but positivity at the required
power scale is a spectral-overlap question. If the
history block-product distribution is itself
\(1+O(n^{-\gamma})\) relative to the uniform law,
its contribution away from the principal character
is \(O(n^{-2\gamma})\|K\|_2^2\). The principal term
is independent of the original history law. Thus
making these original block products independently
near-uniform can erase the signal sought in the
lower bound, even when the conditional spectator
law and the label recovery both work. A transfer
needs nontrivial spectral mass aligned with the
tree kernel on the genuine three-role data.

## Tensor prices and the required Mellin overlap

Take an induced matching of \(N\ge2\) rows from (IM1), with
complete role dictionaries \(\{A_i\},\{B_i\},\{C_i\}\). Place the
three indices at a set \(S\) of three distinct Euclidean sites.
Its unweighted incidence tensor is
\[
             T=\sum_{i=1}^{N}e_{A_i}\otimes e_{B_i}\otimes e_{C_i}.
\]
The three label identifications give an invertible local change of
basis from the shared-label tensor \(\Delta_S(N)\). Every spectral
point therefore takes value \(N\) on \(T\). Under Theorem 1.1 of
the Euclidean price preprint its price is \(W(S)\log_2N\).
A derangement \(\pi\) gives the same price for the synthetic
matching \((A_i,B_i,C_{\pi(i)})\), by a permutation at the third
site. Every additive defect in this matching is nonzero, since
\(A_i+B_i=C_i\) and the \(C_i\)'s are distinct. The three
dictionaries, rolewise radical caps, and rolewise height and
repair cutoffs coincide. The role-prime coloring in (IM1)
preserves pairwise coprimality for every synthetic row.
Attaching a deterministic radical record to the basis label at
its own site also preserves the price, since the local embedding
has a left inverse. The product of the three independent
role-sum vectors has price zero, so a price comparison with that
product detects the shared row index even for the derangement.
[Induced matching and role-prime coloring (IM1)](ABC_OCCURRENCE_INDUCED_ADDITIVE_MATCHINGS.md#extracting-an-exact-induced-matching-under-all-three-caps)
· [OpenAI, Euclidean geometry in the asymptotic spectrum of tensors, Theorem 1.1 and §1.1](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)

Over \(\mathbb C\), the full cyclic addition tensor on
\(\mathbb Z/Q\mathbb Z\) is itself locally equivalent to
\(\Delta_S(Q)\). If \(\zeta\) is a primitive \(Q\)-th root of unity
and \(u_j=\sum_x\zeta^{jx}e_x\), character orthogonality gives
\[
      \sum_{a+b=c\bmod Q}e_a\otimes e_b\otimes e_c
       =Q^{-1}\sum_{j=0}^{Q-1}u_j\otimes u_j\otimes u_{-j}.
\]
The vectors \(u_j\) form a basis, so both a matching of size \(Q\)
and this tensor with \(Q^2\) incidences have the same prices.
In particular, restricting the cyclic tensor to three injective
residue dictionaries supplies a price upper bound
\(W(S)\log_2Q\). Comparison with the price of an induced
matching at this modulus recovers the dictionary bound \(N\le Q\).

For (SS8), let \(\mu\) be the law of \(R(H)\) on the product \(G\)
of the block unit groups, using the product over test primes if
applicable. Write \(\widehat\mu(\chi)=\sum_{x\in G}\mu(x)\chi(x)\)
and use the normalized Fourier transform for \(K\). The characters
evaluate actual radical labels. For a history of \(u\) independent
uniform rows from the matching, each \(\widehat\mu(\chi)\) is a
normalized evaluation of \(T^{\otimes u}\) against a product of
linear forms at its role indices. At a role index each form sends
the basis label to the product of the relevant block characters of
its radical, including each prescribed repetition of the role.
This follows by expanding \(\chi(R(H))\) into characters of the
individual marked slot radicals.

Before taking block products, three separate injective radical
residue labels in a group \(G_0\) give the matching law total
squared Fourier mass \(|G_0|/N\). Choosing the three labels
independently gives mass \(|G_0|/N^3\). Both formulas follow from
Parseval applied to uniform measures on supports of the stated
sizes. The comparison for (SS8) weights the actual joint moments
by \(|\widehat K(\chi)|^2\). For example, with exact uniform
spectators at \(k\) primes, sparse masks of size \(n^{d+o(1)}\),
prime exponents \(\beta_j\ge4d\), and the (CT2) cycle hypotheses
on both sides, the upper bound is \(n^{-2kd+o(1)}\). The masks,
dictionary and reconstruction assumptions must hold
simultaneously. A lower bound \(n^{-2kd+\delta}\) for the weighted
nonprincipal mass on a putative occurrence cohort, for some fixed
\(\delta>0\), would contradict this upper bound. The powers here
use the counting allowances of the centered-mask estimates.

The average over character twists reduces to a collision probability.
Multiply each diagram by \(\eta\) of its own actual block-product
vector, with \(\eta\) a character of \(G\). In the paired mean the
auxiliary factor cancels, leaving the original-history weight
\(\eta(R(H_1)R(H_2)^{-1})\) permitted by (SS4) and (SS7).
Formula (SS8) with \(K\) replaced by \(\eta K\) gives
\[
 S_\eta(\mu)=\sum_\chi|\widehat K(\chi)|^2
                           |\widehat\mu(\chi\eta)|^2,\qquad
 \mathbf E_{\eta}S_\eta(\mu)=\|K\|_2^2\sum_{x\in G}\mu(x)^2 .
\]
The last equality uses character orthogonality on \(G\).
Moreover \(S_\eta(\mu)\le\|K\|_2^2\) for each twist. Taking the
same deterministic original history on both sides attains
\(\|K\|_2^2\), which (SS4) and (SS7) already bound at the
signed upper-bound scale in this fixed-mask setting.

At the reconstruction depths in (SS7), the collision factor in
this average is \(N^{-u}n^{o_X(1)}\). More generally it suffices
that \(Q>n^{sh}\), where \(s\) bounds the number of marked slots
in a block. Each exact block product is then determined by its
residue vector. Factoring it leaves at most \(2^s\) possible
assignments per prime to the slot radicals, and the number of
prime factors is \(O(\log X/\log\log X)\) at fixed \(L\).
The fixed-support enumeration recovers each marked complete
letter up to \(X^{o_X(1)}\) choices. Each independent row appears
in a marked slot and is determined by its complete letter in
that slot. Thus a block-product value has \(n^{o_X(1)}\) possible
histories out of \(N^u\) equally likely ones. The collision
probability is between \(N^{-u}\) and \(N^{-u}n^{o_X(1)}\).
Any gain over this averaged test must come from an estimate
that locates the actual incidence moments at frequencies where
the permitted kernel has sufficient mass.
To use a tensor network price for that step, the proposed
network comparison would need to retain the arithmetic linear
forms and bound their weighted evaluations. The current tree
comparison gives a signed scalar upper bound, and the recovery
argument gives a bounded list of original labels.

## Small multiplicative moments on exact additive matchings

Exact additive incidence by itself allows an induced matching whose
multiplicative moments are uniformly small. This remains true for
primitive integer lifts on which the radicals equal the complete
letters. The lifts in this comparison use a height-scale radical
budget. They isolate the need for the original small-radical caps in
a lower bound for (SS8).

### A finite-field matching with uniform moment bounds

Let \(q_1,\ldots,q_k\) be distinct odd primes, with \(k\) fixed, put
\(Q=\prod_j q_j\) and \(U=(\mathbb Z/Q\mathbb Z)^\times\). Suppose
\(N\) tends to infinity and \(Q/N^3\) tends to infinity. There is an
induced matching \(E_i=(a_i,b_i,c_i)\) of \(N\) unit rows in
\(\mathbb Z/Q\mathbb Z\), with \(a_i+b_i=c_i\). All three marginal
maps are injective and their three images are disjoint. For its
uniform law \(\rho\) on \(U^3\), every
nonprincipal character \(\boldsymbol\chi\) has
\[
  \left|\widehat\rho(\boldsymbol\chi)\right|
    \le \epsilon,\qquad
  \epsilon=O\left(\sqrt{\frac{\log(4Q)}{N}}+
                       \max_j\frac{\sqrt{q_j}}{q_j-2}\right).
  \tag{SS9}
\]
If \(\min_j q_j/N^3\) tends to infinity, the matching can be
induced with injective, disjoint marginal dictionaries modulo
each \(q_j\) separately.

For one prime \(q\), sample \(c\) uniformly from
\(\mathbb F_q^\times\) and \(x\) uniformly from
\(\mathbb F_q\setminus\{0,1\}\), independently. Set
\((a,b,c)=(cx,c(1-x),c)\). This is uniform on the unit additive
triples, and each individual letter is uniform on the units.
The mean of \(\chi_1(a)\chi_2(b)\chi_3(c)\) is zero if
\(\chi_1\chi_2\chi_3\ne1\). Otherwise it is
\(J_q(\chi_1,\chi_2)/(q-2)\), with \(J_q\) as in (MF1).
When the triple of characters is nonprincipal and their product
is principal, at least one of the first two is nonprincipal.
The Jacobi bound in (MF1) gives absolute value at most
\(\sqrt q/(q-2)\). The product law over the primes has the
same marginal uniformity and nonprincipal mean bounded by the
maximum in (SS9).
[Jacobi sums and their absolute values (MF1)](ABC_MODULAR_JACOBI_INCIDENCE.md#jacobi-sums-and-the-removal-of-bounded-order-modes)

Draw \(N\) independent rows from the product law. For each fixed
character of \(U^3\), its empirical mean deviates from its model
mean by more than \(s>0\) with probability at most
\(4\exp(-Ns^2/4)\). Indeed the real and imaginary parts lie in
\([-1,1]\). The log moment-generating function of either centered
part has zero value and derivative at zero, and second derivative
at most \(1\), by the variance bound for a variable in \([-1,1]\)
under each exponential tilt. Exponential Markov on both tails
at threshold \(s/\sqrt 2\) gives the displayed probability. A
union bound over \(|U|^3\le Q^3\) characters proves the moment
claim with probability \(1-o(1)\).

A coincidence between any two letters from distinct rows has
probability \(1/|U|\). Within one row the only possible equality
is \(a=b\), of probability \(\prod_j(q_j-2)^{-1}=O(1/|U|)\)
for fixed \(k\). A cross equality \(a_i+b_j=c_\ell\) among three
different indices has probability at most \(1/|U|\), by fixing
the first two coordinates. With exactly two distinct indices it
reduces to a coincidence in one role by \(a_i+b_i=c_i\). Thus the
probability of any such event is \(O(N^3/|U|)=o(1)\). Applying the
same argument at each prime gives the last assertion when the
stronger hypothesis holds. Both tests can therefore hold on the
same sample.

### Observing fixed products of marked letters

Take \(u\) independent uniform draws from this matching. Each
marked slot observes one specified role of one draw. Group the
slots into a fixed number of nonempty blocks and record the
product of the observed units in each block. This includes
repetitions of a role in different slots. Let \(G\) be the product
of the block unit groups, \(\mu\) the resulting block-product
law, and \(\Gamma\subseteq\widehat G\) the characters whose
pullback through the product map from \((U^3)^u\) is trivial.
Then for every function \(K\) on \(G\),
\[
  0\le \sum_{\chi}|\widehat K(\chi)|^2|\widehat\mu(\chi)|^2
             -\sum_{\chi\in\Gamma}|\widehat K(\chi)|^2
       \le \epsilon^2\|K\|_2^2.
  \tag{SS10}
\]
In fact the pullback of a character factors into one triple
of characters per independent row draw. The corresponding
moment is the product of those row moments. If any triple is
nonprincipal, its moment is at most \(\epsilon\) and the other
moments have absolute value at most one. Every moment in
\(\Gamma\) equals one for any original row law, because its
character is identically one after pullback. This proves (SS10)
by Parseval. In particular it holds for a kernel chosen from the
actual dictionaries. When each observed role of each draw occurs
at most once, the product map is onto, and \(\Gamma\) consists
only of the principal character.

At the scales \(N=n^{d+o(1)}\) and \(q_j\asymp n^{\beta_j}\) with
\(\beta_j\ge4d>0\), (SS9) gives
\(\epsilon^2\le n^{-d+o(1)}\). On these modular matchings the
part of (SS8) that can depend on the row law is therefore
at most \(n^{-d+o(1)}\|K\|_2^2\), for every kernel at once.
If the masks and block layout satisfy the two-sided (CT2)
upper bound with \(\|K\|_2^2\ll n^{-2kd+o(1)}\), that part
is at most \(n^{-(2k+1)d+o(1)}\).
The depth-two kernel with the disjoint modular dictionaries also
satisfies the upper bound \(\prod_j O(q_j^{-1/2})\) in (QK4).
Here the signed kernel bounds use the unit leaf law, while the
decoder requires the small-radical hypotheses.
[Squared norm of the quartet kernel](ABC_QUARTET_MELLIN_KERNEL.md#squared-norm-with-disjoint-residue-masks)

### Primitive squarefree integer lifts

Fix \(\delta>0\) and assume \(Q\le X^{1/2-\delta}\). Each
unit row modulo \(Q\) can be lifted to a positive primitive
integer row \((A,B,C)\) with \(A+B=C\), all letters squarefree,
\(A\in[X/5,X/4]\), and \(B\in[X/3,X/2]\). In particular
\(X/2<C\le X\). The lifts can be made separately since a
modular induced matching remains induced on any exact integer
representatives.

To prove this choose a sufficiently large fixed \(P\), set
\(D=\prod_{p\le P,\ p\nmid Q}p^2\), and impose
\(A\equiv B\equiv1\bmod D\) in addition to the given
residues modulo \(Q\). This removes square factors and common
prime factors at the primes \(p\le P\), since \(C\equiv2\bmod p^2\)
for those not dividing \(Q\). The primes of \(Q\) divide
none of the three letters. There are \(\asymp T^2\) candidate
pairs, where \(T=X/(QD)\). For \(p>P\) with \(p\nmid Q\) and
\(p\le\sqrt X\), candidates with \(p^2\) dividing a specified
letter number \(O(T(T/p^2+1))\), by fixing one letter and
applying the Chinese remainder theorem to the other.
Candidates with \(p\) dividing both \(A\) and \(B\) number
\(O((T/p+1)^2)\). The sum of the three square-factor counts
and common-factor counts for these primes is at most
\[
  O\left(T^2\sum_{p>P}p^{-2}
          +T\sqrt X + T\log X+\sqrt X\right).
\]
Primes above \(\sqrt X\) cannot be square factors. Each
\(A\) has at most one prime factor \(p>\sqrt X\). For each
such \(A\) there are \(O(T/\sqrt X+1)\) choices of \(B\)
divisible by that prime. This adds \(O(T^2/\sqrt X+T)\)
to the exclusions. With a fixed sufficiently large \(P\)
the first error is a small fraction of \(T^2\), and the
others are \(o(T^2)\) because \(T/\sqrt X\) tends to
infinity at a power rate. This leaves an admissible pair.

For these lifts \(\operatorname{rad}(W)=W\) in every role.
Consequently (SS9) and (SS10) hold for the actual radical
residues, with exact integer additive incidence and the same
height shell. At fixed probe exponents, the restriction on
\(Q\) is compatible with sufficiently small fixed \(L\) in
\(n=X^L\). The squarefree lifts have large original radical
budgets. The construction leaves open a weighted lower bound
that uses the original small-radical hypotheses.
