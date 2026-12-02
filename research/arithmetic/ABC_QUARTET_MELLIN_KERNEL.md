# The exact three-block Mellin kernel for a quartet

The depth-two tree with the two minus leaves held separately and
the two plus leaves in one block has an explicit Mellin expansion.
A sign symmetry restricts its support. The expansion also isolates
the contribution of the overlap between the two residue masks in
a bottom pair. Disjoint dictionaries give a squared kernel norm
of order at most \(q^{-1/2}\) in the stated sparse regime.

## Exact support and the quadratic gates

Use the finite-field tree recursion of Lemma 6.1 and equation
\(\mathrm{(6.2)}\) (source label \(\mathtt{eq:src36}\)) in the
inverse Goldbach manuscript. In particular, a vanishing internal
\(p_j\) sets the diagram value to zero. Write \(U=\mathbb F_q^\times\)
for an odd prime \(q\), and \(\eta\) for its quadratic character.
All characters, including the principal character, have value zero
at zero.
[Primary tree recursion, difference formula and density proof](https://github.com/openai/math/blob/main/preprints/the-additive-indecomposability-of-the-primes-September-24-2026/build/sections/06-tree.tex)
[Repository tree conventions](ABC_SIGNED_AUXILIARY_TREE_COMPARISON.md#the-tree-estimate-and-the-law-of-shared-slots)

At any positive depth, multiply the raw leaves by signs of total
product \(+1\). At the root, \(H_+H_-\) is unchanged because it is a
constant times the total leaf product. Thus \(H_+,H_-\) acquire the
same sign, \(p_j\) acquires that sign too, and all three arguments
\(y_j,y_{j,+},y_{j,-}\) are unchanged on valid points. If \(p_j=0\),
it stays zero. At an internal child whose parent split is valid,
its argument is unchanged by the verified formula at its parent.
The defining product \(H_+H_-\) at that child therefore stays
unchanged. This repeats the same argument through every level.
In a block-product kernel \(K(v)=\mathbf E(W\mid v)\), any sign
vector on the blocks of total product \(+1\) is obtained by changing
one leaf per negated block. This is a measure-preserving bijection
between the appropriate conditional fibres. Consequently
\[
  \widehat K(\chi)=0\quad\text{unless all }\chi_b(-1)\text{ coincide}.
\]
Indeed the annihilator of the even-sign subgroup consists precisely
of the character tuples with common parity.

There is also an exact description of the image of the raw leaf
variables. An array of unit arguments with \(y_j=y_{j,+}-y_{j,-}\)
at every internal node is realized precisely when at each such node
\[
 \eta(s_j s_{j,+}s_{j,-} y_j y_{j,+}y_{j,-}/D')=1.
\]
To see this, the argument ratio and product determine
\[
 H_+H_-=\frac{s_j}{D'y_j},
 \qquad
 H_+^2=\frac{s_js_{j,+}y_{j,-}}{D's_{j,-}y_jy_{j,+}} .
\]
The latter admits a unit square root exactly under the stated gate.
Recover \(H_-\) from the product and \(p_j\) from the recursion.
The difference \(y_j\ne0\) guarantees \(p_j\ne0\). The raw child
products are \(H_\pm/(X_\pm C_\pm)\). At an internal child their
product from its own two child products agrees with the inherited
one by the consistency identity for \(C\) and its incoming \(X\)'s.
Each independent node sign choice therefore works through to the
leaves. A valid array at a tree with \(r\) leaves has exactly
\(2^{r-1}\) raw preimages, and these form one even-sign orbit
because that subgroup acts freely and preserves the array.

## The quartet coefficient formula

Take depth two, set all unit data equal to one, and number the raw
leaves \(x_1,x_2,x_3,x_4\) in order \(++,+-,-+,--\). Use blocks
\((x_2),(x_4),(x_1,x_3)\), with block products \(v_1,v_2,v_3\).
This is the depth-two singleton and pair partition in (SS6).
Its moving pair joins different bottom sibling pairs of one
quartet, so (CT2) applies by its second cycle criterion.
[Shared-scale reconstruction and blocks](ABC_SHARED_SCALE_BILINEAR_TREE_HISTORIES.md#reconstruction-from-normalized-split-data)
[Cross-pair criterion and proof](ABC_TWO_SIDED_AUXILIARY_TREE_CANCELLATION.md#a-stronger-projection-for-specific-cycle-shapes)

Let \(z_i\) be the leaf arguments, \(d=z_1-z_2\), \(e=z_3-z_4\),
and \(y=d-e\). The three gates are
\(\eta(yde)=\eta(dz_1z_2)=\eta(ez_3z_4)=1\).
The unit data give
\[
 v_1^2=z_1/(dz_2),\qquad v_2^2=z_3/(ez_4),\qquad v_1v_2v_3=y^{-1}.
\]
For example, at the left bottom pair \(H_-=x_2\) and
\(H_+H_-=1/d\). Taking the ratio \(z_1/z_2=H_-/H_+\)
gives the first identity. At the root,
\(H_+H_-=x_1x_2x_3x_4\), which gives the third.

Use masks \(g_i\) vanishing at zero with probability \(L^2\) norm
at most one. Set
\(W=g_1(z_1)\overline{g_2(z_2)}g_3(z_3)\overline{g_4(z_4)}\)
at valid points. For a common-parity character triple choose
\(\psi_i\) with \(\chi_i=\chi_3\psi_i^2\), \(i=1,2\).
A product-pair convolution for \(\theta\in\widehat U\) is
\[
 C_{j,\theta}(u)=\mathbf E_{z\in\mathbb F_q}
   g_{2j-1}(z)\overline{g_{2j}(z-u)}
                \overline{\theta(z)}\theta(z-u),\qquad j=1,2 .
\]
For \(\varepsilon=(\varepsilon_0,\varepsilon_1,\varepsilon_2)\in\{0,1\}^3\)
put \(\theta_j=\psi_j\eta^{\varepsilon_j}\) and
\[
 A_j(u)=C_{j,\theta_j}(u)\theta_j(u)\eta^{\varepsilon_0}(u).
\]
Here a zero power of \(\eta\) is the principal character on \(U\).
With the normalized Mellin convention,
\[
 \widehat K(\chi)=\left(\frac q{q-1}\right)^4
  \sum_{\varepsilon\in\{0,1\}^3}
    \mathbf E_{d,e\in\mathbb F_q}
      A_1(d)A_2(e)(\chi_3\eta^{\varepsilon_0})(d-e).
 \tag{QK1}
\]
Indeed \(\widehat K(\chi)=\mathbf E_{x\in U^4}W\overline{\chi(v)}\).
For a valid quartet the character factor becomes
\[
 \chi_3(y)\psi_1(d)\psi_2(e)
 \overline{\psi_1(z_1)}\psi_1(z_2)
 \overline{\psi_2(z_3)}\psi_2(z_4).
\]
Expand the three gate factors \(1+\eta\) on the unit locus. Their
product is eight exactly on an admissible array, accounting for
the eight raw preimages. Zero arguments contribute zero by the
mask and character conventions. Sum the first leaf of each pair
at fixed difference, and convert the four counting sums to
probability averages. This proves (QK1), including its normalization.

## Individual frequencies

Let \(p=\max_{i,a}|\widehat{g_i}(a)|\) and
\(\nu=\max_{i,a,\lambda\ne1}|\widehat{g_i\lambda}(a)|\),
where the hats on functions of \(\mathbb F_q\) are normalized
additive transforms. Put \(P=\max(p,\nu)\). The additive transform
of \(C_{j,\theta}\) is the product of the transforms of
\(g_{2j-1}\overline\theta\) and the conjugate transform of
\(g_{2j}\overline\theta\). Thus its additive Fourier counting
\(L^1\) norm is at most one, and \(\|C_{j,\theta}\|_2\le P\).

A nonprincipal root character in (QK1) has additive transform of
modulus \(q^{-1/2}\) on nonzero frequencies and zero at frequency
zero. This is the elementary Gauss identity used in the proof
of the primary tree estimate, source label
\(\mathtt{eq:tree-Gauss-convolution}\). Convolution Parseval and
Cauchy--Schwarz give \(q^{-1/2}P^2\) for such a term in (QK1).
When the root character is principal, the term separates into
\((\mathbf E A_1)(\mathbf E A_2)\) with error at most
\(q^{-1}P^2\), the removed diagonal \(d=e\). A nonprincipal
character multiplier of \(C_{j,\theta_j}\) in \(A_j\) bounds
\(|\mathbf E A_j|\) by \(q^{-1/2}\), using the Fourier counting
\(L^1\) norm. A principal multiplier instead gives
\[
 \mathbf E A_j=
   \widehat{g_{2j-1}\eta^{\varepsilon_0}}(0)
   \overline{\widehat{g_{2j}\eta^{\varepsilon_0}}(0)}
   -q^{-1}C_{j,\theta_j}(0),
 \qquad \theta_j=\eta^{\varepsilon_0}.
\]
In particular its absolute value is at most \(P^2+q^{-1}\).

It follows that \(|\widehat K(\chi)|\ll q^{-1/2}P^2\) when
\(\chi_3\notin\{1,\eta\}\), and
\(|\widehat K(\chi)|\ll q^{-1/2}P^2+q^{-1}\) outside the two
exceptional triples \((1,1,1)\), \((\eta,\eta,\eta)\).
For \(\chi=(\eta^a,\eta^a,\eta^a)\), \(a=0,1\), the only term
with all three multipliers principal has
\(\varepsilon_0=\varepsilon_1=\varepsilon_2=a\) when
\(\psi_1=\psi_2=1\). Writing \(m_i=\widehat{g_i\eta^a}(0)\) gives
\[
 \widehat K(\chi)=
 \left(\frac q{q-1}\right)^4 m_1\overline{m_2}m_3\overline{m_4}
     +O(q^{-1/2}P^2+q^{-1}).
 \tag{QK2}
\]
All implicit constants in this quartet analysis are absolute.

At centered unit dictionaries of sizes \(s_i=n^{d+o(1)}\) and
\(q\asymp n^\beta\) with \(\beta\ge4d\), (QK2) gives the uniform bound
\[
                  \sup_\chi|\widehat K(\chi)|^2
                         \ll n^{-\beta-2d+o(1)} .
\]
In fact \(P^2\ll n^{-d+o(1)}\). At the principal exceptional
triple each \(|m_i|\ll\sqrt{s_i}/q\) since the dictionary omits
zero. At the quadratic triple each \(|m_i|\ll\sqrt{s_i/q}\)
by (AT3). Both products and the \(q^{-1}\) error fit within the
\(q^{-1/2}P^2\) upper scale \(n^{-\beta/2-d+o(1)}\).
As every history character moment has modulus at most one,
a subset of characters carrying weighted mass at least
\(n^{-2d+\delta}\) must contain at least
\(n^{\beta+\delta-o(1)}\) modes. For \(k\) independent probe
primes the coefficient bound multiplies, so a subset carrying
mass \(n^{-2kd+\delta}\) has at least
\(n^{\sum_{j=1}^k\beta_j+\delta-o(1)}\) modes. This gives
a necessary size for the support of a character-based lower bound.

## Squared norm with disjoint residue masks

For either pair \(j\), one has
\[
 \|K\|_2^2\ll q^{-1/2}+
  \max_{\xi\in\{1,\eta\},\,a\in\mathbb F_q}
       |\widehat{g_{2j-1}\xi}(a)|^2
       |\widehat{g_{2j}\xi}(a)|^2 .
 \tag{QK3}
\]
To prove this, choose one \(\psi_i\) per coset modulo \(\{1,\eta\}\).
In (QK1) sum squares over all \(\chi_3\) for fixed \(\psi_1,\psi_2\).
For each of the eight terms, multiplicative Parseval gives
\((q-1)/q\) times
\(\mathbf E_y\mathbf 1_{y\ne0}|\mathbf E_d A_1(d)A_2(d-y)|^2\).
Dropping the nonzero condition and applying additive Parseval
bounds this by \(\sum_a|\widehat A_1(a)|^2|\widehat A_2(-a)|^2\).
For one pair the bound \(\sum_\theta\|C_{i,\theta}\|_2^2\le2\)
suffices. For \(u\ne0\), this follows by orthogonality using
injectivity of \(z\mapsto z/(z-u)\) on its unit domain and
\(\|g_i\|_2\le1\). The \(u=0\) contribution is at most one by
Cauchy--Schwarz.

For the other pair, adapt the affine-action estimate in the
primary source at \(\mathtt{eq:src42}\) with its two masks kept
distinct. Write them as \(f,g\), and fix \(\xi\in\{1,\eta\}\).
Let \(h(u,t)=f(x)\overline{g(z)}\) with \(x-z=u\), \(x/z=t\),
and set \(h=0\) off the unit locus and at \(u=0,t=1\).
Its Mellin coefficient at \(u\ne0\) is
\(q C_\theta(u)/(q-1)\). Parseval in \(\lambda\in U\) gives
\[
 \sum_\theta
  |\widehat{C_\theta\,\theta\,\xi}(a)|^2
   = \left(\frac{q-1}{q}\right)^2
   \mathbf E_{\lambda\in U}
     |\mathbf E_{u\in\mathbb F_q}
        h(u,\lambda u)\xi(u)e_q(-au)|^2 .
\]
Set \(t=1/\lambda\) and \(r=1/z\). The relation
\(x=z^2/(z-1/\lambda)\) gives \(1/x=r-r^2t\).
Define \(F(r)=(f\xi)(1/r)e_q(-a/r)\) and
\(G(r)=(g\xi)(1/r)e_q(-a/r)\), with \(F(0)=G(0)=0\).
The inner coefficient becomes \(\overline{\xi(\lambda)}TF(t)\),
where \(TF(t)=\mathbf E_r\overline{G(r)}F(r-r^2t)\).
The proof in the primary source applies with this \(G\) in the
operator coefficients, regardless of the choice of \(F\).
In detail the identity coefficient of \(T^*T\) is at most \(1/q\).
Each nonidentity affine transformation in \(T^*T\) has at most
two ordered representations, since its slope fixes at most two
ratios of the two \(r\)'s and, for each ratio other than one, its
translation recovers the first \(r\). Thus the sum of squares of
the affine coefficients is at most \(3/q^2\).
Additive Fourier Parseval bounds the mean-zero operator norm of
\(T^*T\) by \(\sqrt3q^{-1/2}\). Both subspaces of constants and
mean-zero functions are invariant, and \(T1=\overline{\mathbf E G}\).
Therefore
\[
 \mathbf E_{t\in\mathbb F_q}|TF(t)|^2
  \leq |\widehat{f\xi}(a)|^2|\widehat{g\xi}(a)|^2
          +\sqrt3q^{-1/2}.
\]
The bound persists up to \(q/(q-1)\) on \(U\). This proves the
required uniform estimate in (QK3), using \(\theta_j\) as a
subset of characters in each branch.
[Primary uniform Mellin estimate and its affine-operator proof](https://github.com/openai/math/blob/main/preprints/the-additive-indecomposability-of-the-primes-September-24-2026/build/sections/06-tree.tex)

For centered masks from (AT3) whose dictionaries in one bottom
pair are disjoint, the product in (QK3) at \(\xi=1\) is \(O(q^{-1})\).
Indeed each Fourier modulus squared is at most \(1/s\) inside
its reflected dictionary of size \(s\), and at most \(2s/q^2\)
outside it. At most one of the two inside bounds is ever used.
For \(\xi=\eta\) the product is at most \(\nu^4\), which is
\(O(q^{-1/2})\) if all dictionary sizes are at most \(q^{3/4}\)
and \(q/2\). Hence
\[
                         \|K\|_2^2\ll q^{-1/2}.
 \tag{QK4}
\]
This bounds the (SS8) statistic for any history distribution of
the block products, and the same bound holds for every permitted
character twist. Independent probe primes multiply these upper
bounds. At masks of size \(n^{d+o(1)}\) and \(q\asymp n^\beta\)
with \(\beta>4d\), (QK4) improves the \(n^{-2d+o(1)}\)
squared-kernel bound from (CT2) for this geometry and these masks.

Role-prime coloring in (IM1) makes different complete-letter
dictionaries disjoint over the integers after omitting the
occurrences of \(1\). Distinct values across these dictionaries
remain distinct modulo all but a proportion
\(n^{2d-\beta+o(1)}\) of primes \(q\asymp n^\beta\): each nonzero
cross difference of polynomial height has \(O(1)\) prime divisors
in this range, and there are at most \(n^{2d+o(1)}\) differences.
Choose two different roles for one bottom pair. This realizes the
disjointness condition at almost all these prime scales when
\(\beta>2d\), under the size and other local hypotheses of (SS8).
The nonprincipal overlap lower bound still requires arithmetic
information about the history law on the Fourier support.
[Role-prime coloring](ABC_OCCURRENCE_INDUCED_ADDITIVE_MATCHINGS.md#extracting-an-exact-induced-matching-under-all-three-caps)
[Centered masks and good prime scales](ABC_SIGNED_AUXILIARY_TREE_COMPARISON.md#sparse-residue-masks-give-a-polynomial-local-input)
