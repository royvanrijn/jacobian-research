# Radical ratios detect the genuine additive matching

The three exact radical ratios of two independently chosen rows distinguish
the original additive matching from both independent role sampling and a
derangement of the target labels. The separation occurs in the squared
Mellin moments. Under the separation thresholds below it occurs at a
character that is nonprincipal on all three roles. The signed tree comparison can accept the ratio test as a bounded
weight. A lower bound against the actual tree kernel requires spectral
information beyond the success probability of that test. The detector
is built from the given genuine matching, and the false-acceptance
bounds concern the specified comparison laws.

## Exact ratio separation

Let \(N\ge 2\) and let \(E_i=(A_i,B_i,C_i)\) be positive primitive rows
with \(A_i+B_i=C_i\). In each role \(W\in\{A,B,C\}\) assume the values
\(r_{i,W}=\operatorname{rad}(W_i)\) are distinct and in \([R_0,H]\), where
\(1\le R_0\le H\). Let \(J_0\ge 1\), and let \(0\le\eta\le1\). Suppose at
most \(\eta N^2\) ordered pairs of distinct indices have
\(\gcd(r_{i,W},r_{j,W})>J_0\) in at least one role. Put
\(T=HJ_0/R_0\). Take a modulus \(Q>H^2\) coprime to all the radicals
and put \(U=(\mathbb Z/Q\mathbb Z)^\times\), \(G=U^3\). The two integers
in a reduced ratio are at most \(H\). Their congruence with
another such ratio forces equality, since the nonzero cross
determinant would have absolute value less than \(H^2\).

Write \(R_i=(r_{i,A},r_{i,B},r_{i,C})\) in \(G\), and let \(\mu\) be the
uniform law of \(R_i\). Let \(\nu\) sample independently from the three
role dictionaries. For any law \(\alpha\) on \(G\), write
\(\Lambda_\alpha\) for the law of \(xy^{-1}\) with independent
\(x,y\sim\alpha\), and put \(\lambda=\Lambda_\mu\). Let \(D\) consist of
the three-coordinate ratios \(R_iR_j^{-1}\) from distinct indices whose
three gcds are at most \(J_0\). Every coordinate of a point in \(D\)
differs from the identity by injectivity and \(Q>H^2\).

For \(z\in G\), let \(m_W(z)\) count ordered pairs realizing its
coordinate in role \(W\). Fixing the denominator label shows
\(m_W(z)\le N\). If \(z\in D\), its reduced rational numerator is at
least \(R_0/J_0\) in each role. Every other pair with the same ratio
comes from the same rational by multiplication by a positive integer,
and therefore \(m_W(z)\le T\). It follows that
\[
 \lambda(D)\ge 1-N^{-1}-\eta,\qquad
 \Lambda_\nu(D)\le T^3/N^4 .
\tag{MR1}
\]
Indeed \(\Lambda_\nu(z)=m_A(z)m_B(z)m_C(z)/N^6\) and
\(|D|\le N(N-1)\).

A derangement \(\pi\) of the row indices gives the law \(\mu_\pi\)
uniform on
\((r_{i,A},r_{i,B},r_{\pi(i),C})\). Write
\(\lambda_\pi=\Lambda_{\mu_\pi}\). The synthetic complete rows
\((A_i,B_i,C_{\pi(i)})\) have nonzero additive defect since
\(C_i\ne C_{\pi(i)}\). If the dictionary prime pools for the roles
are disjoint, the synthetic rows are also pairwise coprime within
each row. All three role dictionaries and their separate caps are
preserved.

For a uniformly random derangement and distinct \(i,j\), the chance of
any prescribed distinct images is at most \(6/N^2\). There are at most
\((N-2)!\) extensions of the assignment and at least \(N!/3\)
derangements. The latter bound follows from the alternating
inclusion-exclusion sum \(N!\sum_{k=0}^N(-1)^k/k!\), including \(N=2\).
Thus for each nonidentity ratio in the support of \(\lambda\),
\[
 \mathbb E_\pi\lambda_\pi(z)
 \le \frac{6\min(m_A(z),m_B(z))m_C(z)}{N^4}.
\]
The two unpermuted roles require a common ordered index pair and
each such pair requires one of \(m_C(z)\) ordered images. In particular
\(\mathbb E_\pi\lambda_\pi(D)\le 6T^2/N^2\). All the ratio laws
\(\lambda,\lambda_\pi\) have identity mass \(1/N\).
Away from the identity and \(D\), the remaining mass of \(\lambda\) is
at most \(\eta\). It follows that
\[
 \mathbb E_\pi\bigl(\langle\lambda,\lambda_\pi\rangle-N^{-2}\bigr)
 \le 6\eta/N^2+6T^2/N^4,
\]
where the inner product is the counting sum on \(G\). Dividing each of
these two nonnegative random quantities by its own upper bound and
averaging their sum yields a single derangement with both estimates
\[
 \lambda_\pi(D)\le 12 T^2/N^2,\qquad
 \langle\lambda,\lambda_\pi\rangle
 \le N^{-2}+12\eta/N^2+12T^2/N^4 .
\tag{MR2}
\]

In the balanced abc application, the exact induced matching and its
distinct radicals in each role are supplied by (IM1). If
\(N\ge n^{d-\varepsilon/2}\) for the balanced exponent \(d\) at
the small-budget endpoint, every role can be required to have
radical at least \(n^{d-\varepsilon}\) for a fixed
\(\varepsilon>0\). At most \(3n^{d-\varepsilon}\) rows are lost
because the radicals are distinct in each role. In the shell
\(X/2<C\le X\) with total radical at most \(n=X^L\), the
prescribed-pool count (EB5) bounds the exceptional pair proportion
by \(n^{-\kappa}\) for some \(\kappa>0\). Fix the first row and
price its prime pool at zero. A role gcd above \(J_0=n^\sigma\)
with fixed \(0<\sigma<1\) places more than \(\sigma L\) of the
other row's radical cost in this pool. The bound for the other
row is \(n^{(1-\sigma)/3+\varepsilon'}\) for any
\(\varepsilon'>0\), at sufficiently small fixed \(L>0\), with
an arbitrarily small additional power allowance at the height
limit. Divide by the matching size to obtain the asserted power
saving when its deficit from \(1/3\) and the allowances are small
in terms of \(\sigma\).
With \(H=n^h\), one has \(T=n^{h-d+\varepsilon+\sigma}\).
In particular (MR1) and (MR2) give vanishing false acceptance
when \(T=o(N)\) in this application.
[Exact induced matching and radical labels (IM1)](ABC_OCCURRENCE_INDUCED_ADDITIVE_MATCHINGS.md#extracting-an-exact-induced-matching-under-all-three-caps)
· [Prescribed-pool exclusion (EB5)](ABC_EFFECTIVE_RADICAL_BUDGET.md#fixed-supports-and-polynomial-prime-prices)

## Positive squared Mellin separation

For a probability mass \(\alpha\) use
\(\widehat\alpha(\chi)=\sum_x\alpha(x)\chi(x)\). For a function
\(f\) use \(\widehat f(\chi)=|G|^{-1}\sum_x f(x)\overline{\chi(x)}\).
Write \(u_\chi=|\widehat\mu(\chi)|^2\) and
\(v_\chi=|\widehat\mu_\pi(\chi)|^2\), so these are the
transforms of \(\lambda,\lambda_\pi\) in the probability convention.
By Parseval,
\[
 |G|^{-1}\sum_\chi u_\chi(u_\chi-v_\chi)
 =\|\lambda\|_{\ell^2(G)}^2-\langle\lambda,\lambda_\pi\rangle .
\]
The first term is at least \(N^{-2}+(1-1/N)N^{-2}\).
Its contribution at the identity is \(N^{-2}\), and each positive
nonidentity mass is an integer multiple of \(1/N^2\) and so
has square at least that mass divided by \(N^2\).
The second term has the upper bound in (MR2).

Let \(\mathcal P\) be the characters nonprincipal in each of the
three coordinates. On a coordinate plane of characters, where
one coordinate is principal, the sum of \(u_\chi\) is
\(|U|^2/N\) by Parseval on the other two roles and their joint
injectivity. Since \(u_\chi,v_\chi\in[0,1]\), we obtain
\[
 |G|^{-1}\sum_{\chi\in\mathcal P}u_\chi(u_\chi-v_\chi)
 \ge \frac{1-1/N-12\eta-12(T/N)^2-3N/|U|}{N^2}.
\tag{MR3}
\]
If the numerator on the right is some \(c>0\), one of these
characters has \(u_\chi-v_\chi\ge c/N\). This follows by using the
total weight sum \(\sum_\chi u_\chi=|G|/N\).

In fact the set
\[
  \mathcal A=\{\chi\in\mathcal P:u_\chi-v_\chi\ge c/(2N)\}
\]
has at least \(c|G|/(2N^2)\) characters. The contribution from
its complement to the counting sum in (MR3) is at most
\((c/(2N))\sum_\chi u_\chi=c|G|/(2N^2)\). On \(\mathcal A\),
each summand is at most one.

The ratio detector also gives an explicit Fourier function.
With \(f=\mathbf 1_D\), the difference in acceptance in (MR1) and
(MR2) equals \(\sum_\chi\widehat f(\chi)(u_\chi-v_\chi)\), and
\[
 \sum_\chi |\widehat f(\chi)|\le \sqrt{|D|}\le N .
\]
Here Cauchy–Schwarz on the character set and Parseval give the
first inequality. If \(D\) is nonempty, Fourier inversion at a
point of \(D\) also gives \(\sum_\chi|\widehat f(\chi)|\ge1\).

## Inserting the ratio test into the signed tree comparison

Take depth four with 16 leaves on each side and a paired block
partition with six singleton blocks and five pairs. Three singletons
mark the three roles of one original row. The two distinguished
leaves for (SS6) can be assigned to two other singleton blocks.
There are 11 blocks, fewer than \(3\cdot16/4\), so (CT2)
applies with its stated mask hypotheses. Use the same fixed
anchor data and masks on both sides in the other slots. The
three actual block-product ratios in (SS2) then reduce to the
three ratios defining \(D\). One can use one auxiliary prime
above \(H^2\), or a product of admissible auxiliary primes
above \(H^2\) in the conditional experiment of (SS7).
The other slots can have shared prime factors for this calculation,
since the signed upper estimate uses no low-shared-support
hypothesis. The normalized-split algebra in (SS6) gives a list of
candidate ratios. Reconstruction across probes uses its stronger
product-modulus condition \(Q>n^{4h}\) when \(H=n^h\).
The insertion in (MR4) below uses the original-history weight
directly.

The same three block-product ratios can be inserted at depth two
using the quartet partition. Use one of the two moving leaves for
role \(C\) and fix the other to the same anchor on both sides.
The two singleton slots mark \(A\) and \(B\). The anchor cancels
from the paired product ratios. In this experiment the three
selected blocks are all the blocks, and the pointwise quartet
bounds apply with their stated unit data and masks. This assembly
uses the original-history weight directly, without a normalized
split reconstruction of all three ratios.
[Exact quartet expansion](ABC_QUARTET_MELLIN_KERNEL.md#the-quartet-coefficient-formula)

Let \(K\) be the fixed tree kernel on the full product of block
unit groups, including the product across tests when using several
primes. For the ratios under consideration the coordinates on the
other blocks equal the identity. Sum the nonnegative values
\(|\widehat K|^2\) over the characters on those other blocks.
Write \(b_\chi\) for the resulting weights on \(\widehat G\) and
\(B=\sum_\chi b_\chi=\|K\|_2^2\). The conditional signed kernel on
the three selected ratios is
\[
 C_K(z)=\sum_\chi b_\chi\chi(z).
\]
This follows by expanding the correlation of the two translations
of \(K\) as in (SS8). The signed expectation without a ratio
weight is \(S_\mu=\sum_\chi b_\chi u_\chi\).
The bounded pre-spectator weight \(F=f(R_iR_j^{-1})\) is allowed
in (SS4) and (SS7). With this weight the same expectation is
\[
 \sum_z\lambda(z)f(z)C_K(z)
 =\sum_{\chi,\xi}b_\chi\widehat f(\xi)u_{\chi\xi}.
\tag{MR4}
\]
For the deranged law, the right side is a formal comparison with
the same kernel and \(v\) in place of \(u\), whether or not the
synthetic complete triples are eligible for the arithmetic
construction.

For fixed masks and histories, the largest absolute expectation over
pre-spectator weights of modulus at most one supported on \(D\) is
\[
                     \sum_{z\in D}\lambda(z)|C_K(z)|.
\]
For each ratio, choose the weight to be the conjugate of
\(C_K(z)/|C_K(z)|\), with weight zero when \(C_K(z)=0\).
The triangle inequality gives the upper bound and this choice
attains it. Thus the weight can remove the conditional phases.
A lower bound still requires kernel magnitude on accepted ratios.

A simultaneous character twist on the selected block coordinates
translates \(b_\chi\), as in (SS8). Given the witness character in
(MR3), a twist can align any chosen coefficient \(b_{\chi_0}\) with
that character and gives the unweighted lower bound
\(c b_{\chi_0}/N\) from this one coefficient. The bound being
certified in this way is at most \(cB/N\). For the signed difference
from the deranged law, other coefficients can compensate for the
positive contribution from the witness character.

Equation (MR4) displays the required extra input. A detector can have
acceptance near one while the conditional signed weights cancel
throughout its support. The positive-definite correlation
\(C(z)=B\mathbf 1_{\{1\}}(z)\), obtained by translating a point
mass, has any prescribed positive mass \(B\) at the identity
and vanishes throughout \(D\). This example concerns arbitrary
correlations of translations.
One coefficient-by-coefficient transfer from the detector to
the two unweighted signed expectations would use a constant
\(L_f\) satisfying \(|\widehat f(\chi)|\le L_f b_\chi\) for all
\(\chi\). It gives
\[
 \big|\lambda(D)-\lambda_\pi(D)\big|
 \le L_f(S_\mu+S_{\mu_\pi}),\qquad L_f\ge 1/B
\]
when \(D\) is nonempty and \(B>0\). If a needed coefficient lies
outside the support of \(b\), no finite such constant exists.
The lower bound on \(L_f\) follows by summing
\(|\widehat f(\chi)|\le L_f b_\chi\). Thus this transfer
alone yields a lower bound at most on the scale of the kernel
mass already controlled by the signed upper bound. The open
incidence step needs an estimate that uses the actual phases
or the shape of the admissible kernel on the arithmetic modes.

The corresponding lower bound in the inverse Goldbach argument
starts instead from the empirical additive-phase mean (7.2).
Its Proposition 5.1 uses large-prime coverage and a collision
budget to supply that mean. Proposition 7.1 then compares the
amplified coefficients in the two specified environments,
with their prime priors and support conventions. Those are
different hypotheses from the ratio-test acceptance in (MR1).
[Inverse Goldbach manuscript, Proposition 5.1, §7.1 and Proposition 7.1](https://github.com/openai/math/blob/main/preprints/the-additive-indecomposability-of-the-primes-September-24-2026/paper.pdf#page=35)
· [Two-sided cycle bounds (CT2)](ABC_TWO_SIDED_AUXILIARY_TREE_CANCELLATION.md#a-stronger-projection-for-specific-cycle-shapes)
· [Shared-scale comparison and Mellin identity (SS4, SS7–SS8)](ABC_SHARED_SCALE_BILINEAR_TREE_HISTORIES.md#a-positive-symmetric-statistic-and-its-mellin-overlap)
