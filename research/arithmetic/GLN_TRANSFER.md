# What the GLn results would give our prime sums and periods

Two applications use the same statement about pieces of Galois
representations. For the Ramanujan form it gives control at the large
frequencies in the [weighted comparison](HECKE_WEIGHTED_BANK_COMPARISON.md).
For a threefold with exact real multiplication it gives the joint law of
all three traces over arbitrary number fields. **Both applications below
are conditional.** The [growth estimate (H.17)](SQUARED_HECKE_EIGENVALUE_PAIRS.md#7-a-rough-mean-contour-calculation-with-an-explicit-analytic-input)
already follows from classical Rankin–Selberg theory.

## The precise outside input

Use [constantterm/gln at 9924a353](https://github.com/constantterm/gln/tree/9924a353b78b2920c20fdf585ae0e302d6206451).
The first conjunct of `Results.purity_and_riemann_hypothesis` in
[Challenge.lean, lines 37643–37645](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L37643-L37645)
is `MainClauses.IntegralRep.Main`. The following is the part used here.
See [definitions, lines 18431–18597](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18431-L18597)
and [projections, lines 18669–18678](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18669-L18678).

* Use continuous finite-dimensional \(\overline{\mathbf Q}_\ell\)
  representations over a number field, unramified outside finitely
  many places. Frobenius acts by the residue-field power. For the ambient
  representation \(\rho\), `IsIntegral` asks for **integer traces**
  bounded by \(C(Nv)^\theta\) at a natural-density-one set of places.
  A lattice or algebraic-integer traces alone would be insufficient.
* Each constituent of \(U\) must occur in \(\rho\) and its Frobenius
  eigenvalues must be Weil integers of one weight \(w\) at **every**
  `IsGood` place for \(\rho\). This excludes primes over \(\ell\),
  rational primes dividing the base discriminant and rational primes
  with ambient ramification anywhere above them. Take \(S\) finite
  with all remaining places good for \(\rho\) and unramified for \(U\).
* Assume the unramified polynomial and series clauses of `Basics` and
  the partial Euler product clause of `RiemannForPieces`. For a chosen
  embedding of the coefficient field into the complex numbers, shift the partial product by \(w/2\) into unitary
  normalization. For even \(w\), multiply by \((s-1)^m\), where \(m\)
  counts the cyclotomic power \(w/2\) among the composition factors of
  \(U\). For odd \(w\) that count is zero. The result is holomorphic on
  \(\Re s>0\), with zeros only on \(\Re s=1/2\).
  The definition agrees with the Euler product initially on \(\Re s>1\).
  We use no uniform bound on the implicit constant in its zero count.

The [comparator configuration](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/comparator.json)
compares statement stubs with `Results.All`. The [solution](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Main.lean)
uses [IntegralRepresentations.Main](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/IntegralRepresentations/Main.lean).
Its [assembly](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/IntegralRepresentations/Assembly.lean#L33-L52)
passes the single-constituent result to [pieces](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/IntegralRepresentations/RiemannHypothesis.lean#L171-L180),
which combines the Euler factors along a composition series. This step
lets us put nonintegral individual twists inside an integral representation.

The SHA-256 digests of the pinned challenge and configuration match
[Andrew Sutherland's independent check](https://math.mit.edu/~drew/gln/)
(\(29\) December 2026, 06:34 UTC report). It records passes for challenge
export, con-leche comparison, con-leche and nanoda. Comparator and Lean
paranoid were running. Two con-ron runs gave no verdict. The report
documents build adjustments. We checked the statement, selected proof
steps and these two input hashes. We did not rebuild or replay the
library, audit its full foundations or formalize the identifications
below. No existing research claim acquires an assurance flag.

## Weighted primes for Delta

**Proposition (Delta prime sums conditional on the pieces statement).**
Put \(b(p)=\tau(p)^2/p^{11}\) and \(L=\log X\). For each fixed \(B>0\),
uniformly for \(P\ge 3,\ P,q,3+|t|\le X^B\), intervals
\(I\subset[P,2P]\) and characters \(\eta\bmod q\),
\[
 \sum_{p\in I} b(p)\eta(p)p^{it}
   =\mathbf1_{\eta\ {\rm principal}}\int_I\frac{u^{it}}{\log u}\,du
       +O_B(\sqrt P\,L^4).                                      \tag{1}
\]
The same estimate holds with \(b=1\). Consequently the
\(\lambda_\Delta(p^2)\) sum in (H.16) has zero main term.

**Why complex characters qualify.** Choose Deligne's two-dimensional
representation \(V\) with arithmetic Frobenius polynomial
\(T^2-\tau(p)T+p^{11}\) for \(p\ne\ell\). This uses the dual when
starting with geometric Frobenius on cohomology.
[Deligne, exposé 355, introduction and §§4–5](sources/deligne-modular-355.pdf).
The roots have modulus \(p^{11/2}\) in every complex embedding by
the classical Ramanujan bound. For primitive \(\eta\) of conductor \(r\),
take the regular representation \(E\) of the cyclotomic quotient
\((\mathbf Z/r)^\times\), and set
\[
  \rho=(V\otimes V)\otimes E,\qquad
  U=(V\otimes V)\otimes\eta .
\]
Choose the character over \(\overline{\mathbf Q}_\ell\) giving the
specified complex values. It is a summand of \(E\). Outside \(r\ell\)
the ambient trace is \(\varphi(r)\mathbf1_{p\equiv1\bmod r}\tau(p)^2\),
an integer bounded by \(4\varphi(r)p^{11}\). The eigenvalues on \(U\)
are products of two roots times a root of unity, of weight 22.
At a good place for \(\rho\), inertia acts trivially on \(V\) since
\(p\ne\ell\), hence also on \(E\). This verifies the weight at all
required places. Take \(S\) to contain just the primes of \(r\ell\).

After shifting by 11, the partial product is precisely the
[Rankin–Selberg numerator \(B_\eta\) of (H.17a)](SQUARED_HECKE_EIGENVALUE_PAIRS.md#7-a-rough-mean-contour-calculation-with-an-explicit-analytic-input)
up to a deleted factor at \(\ell\). The roots at unramified primes are
\(\eta(p)\) times \(\alpha_p^2,1,1,\beta_p^2\) in unitary normalization.
The deletion multiplies by a polynomial in \(\ell^{-s}\) nonzero on
\(\Re s>0\). By analytic continuation and the known pole of \(B_\eta\),
the regularization
\[
 D_\eta(s)=((s-1)/(s+1))^{\mathbf1_{\eta=1}}B_\eta(s)
\]
has no zeros on \(\Re s>1/2\). At one this uses the nonzero principal
residue, or the absence of a zero of the pole-cleared function in the
nonprincipal case. The weight-zero choice \(\rho=E,\ U=\eta\) gives
the same conclusion for \(L(s,\eta)\).

**Uniformity in the height.** Write \(d=1/\log(3P)\). In the disk about
\(2+iv\) of radius \(3/2-d/4\), take a logarithm of \(D_\eta\) with
bounded value at the center by the Euler product. Equation (H.17a)
bounds its real part above by \(O(\log(r(3+|v|)))\).
Borel–Carathéodory at radius \(3/2-d/2\) and Cauchy's derivative
bound give, for \(1/2+d\le\sigma\le 2\),
\[
 |D'_\eta/D_\eta(\sigma+iv)|\ll d^{-2}\log(r(3+|v|)).
\]
This uses a conductor bound with fixed degree four. The dimension of
the auxiliary representation \(\rho\) never enters the estimate.

Apply truncated Perron to \(-B'_\eta/B_\eta(s-it)\) at a half-integer
\(Z\asymp P\), on \(1+d\) with height \(T=2(P^2+|t|)\). The coefficients
have absolute value at most \(4\Lambda(n)\). Near \(Z\) the truncation
error is bounded by summing \(O(P\log P/(T|n-Z|))\). Outside
\([Z/2,2Z]\) absolute convergence gives \(O(Pd^{-2}/T)\).
Shift to \(1/2+d\). For large \(P\) the new vertical line stays a
fixed distance from the possible pole at \(1+it\), whose contribution
is \(\mathbf1_{\eta=1}Z^{1+it}/(1+it)\). The vertical integral costs
\(O_B(\sqrt P L^3\log(2T))\) and the horizontal edges \(O_B(PL^3/T)\).
Bounded \(P\) is trivial. Prime powers of exponent at least two cost
\(O(\sqrt P\log^2 P)\). Moving to real endpoints changes the main term
by \(O(1)\). Subtract endpoints and partially sum against \(1/\log u\).
Deleting primes of a larger modulus costs \(O(\log(2q))\) in the
sum without logarithmic weights. This proves (1), including the degree-one case
by the same argument. Keeping \(p^{it}\) inside Perron avoids a
factor \(1+|t|\) in the error.

For the [fixed-shift frequency calculation](../../results/pointwise-binary-splitting-semigroups/fixed-shift-comparison.tex),
take \(P\ge\exp(cL^{1/8})\), \(q\le L^C\), \(|t|\le X^2\).
After imposing the fixed bank class and a reduced class modulo \(q\),
inserting a smooth dyadic weight with derivatives bounded by powers
of \(L\) and dividing by \(P\), the bound becomes
\[
 O_j\big(L^{C_j}(1+|t|)^{-j} + P^{-1/2}L^{C'}\big).
\]
Use character orthogonality at the least common multiple, partial
summation for the weight and \(j\) integrations by parts in the
principal integral. Thus the individual prime factor saves any fixed
logarithmic power above a sufficiently large logarithmic height.
The next step for `GAP-HECKE-WEIGHTED-FULL-COMPARISON` is to bound
the **weighted** cofactor second moment after extracting that prime,
including repeated labels and the discarded tails. The bounded-cofactor
argument and (1) alone leave this, the positive record envelopes and
the model evaluation open.

There is also a sharp limit to replacing the spectral exponent by zero
in the [other approach, (H.15h)](SQUARED_HECKE_EIGENVALUE_PAIRS.md#a-hyperbolic-truncation-beyond-the-crt-range).
At \(r=\omega,\gamma=0\) the last exponent becomes
\(-1/4+5\omega+\theta\max(0,(1-22\omega)/2)\). The term containing
\(\theta\) already vanishes at \(\omega=1/20\). Even granting
\(\theta=0\) in that estimate leaves the same endpoint for this choice
of amplifier. The signed sum in (H.15i) remains open.

## Three real multiplication traces

**Proposition (Joint law conditional on the pieces statement).**
Let \(A/K\) be an abelian threefold over a number field with full
geometric endomorphism algebra a totally real cubic field \(F\), all
endomorphisms defined over \(K\). At good absolute degree-one places
with \(p=Nv\) completely split in \(F\), put
\(x_i=\sigma_i(a_v)/(2\sqrt p)\) for the three real embeddings and
the usual relative Frobenius trace. Then the limiting distribution in
this set is the product of three copies of
\(\mu(dx)=2\sqrt{1-x^2}\,dx/\pi\) on \([-1,1]\).

Pass to \(M=KF^{\rm nor}\). Outside ramification an absolute degree-one
prime of \(K\) has an absolute degree-one prime above it in \(M\)
exactly for this splitting condition. Indeed the relative Frobenius
in \(\mathrm{Gal}(M/K)\) is determined by its restriction to
\(F^{\rm nor}\), the rational Frobenius at \(p\). Each selected prime
then contributes \([M:K]\) copies of the same trace tuple. The primes
of \(M\) of higher absolute degree have count \(O_M(\sqrt X)\) up to
norm \(X\). It is enough to prove the product law over \(M\).

Take a large auxiliary \(\ell\) split in \(F\), unramified in \(M\)
and away from the order index, exceeding the bound in
[Lombardo, Theorem 1.4](https://arxiv.org/pdf/1411.1703) over \(M\).
Write \(V=V_\ell A=\bigoplus_i V_i\) over
\(\overline{\mathbf Q}_\ell\). The image contains the product of
the three integral special linear groups, Zariski dense in
\(\mathrm{SL}_2^3\). Use arithmetic Frobenius on the Tate module.
Given any fixed nonzero triple of nonnegative integers \(m_i\), take
\[
 w=\sum_i m_i,\qquad
 \rho=V\oplus V^{\otimes w},\qquad
 U=\bigotimes_i\operatorname{Sym}^{m_i}V_i .
\]
The ambient trace is the sum of an integer and its \(w\)-th power at
good reductions away from \(\ell\), with the required polynomial bound
by Weil. Including \(V\) ensures that every `IsGood` place for \(\rho\)
has good reduction by Néron–Ogg–Shafarevich. The indicated \(U\) is
a summand by symmetrization, with Weil-integer roots of weight \(w\).
It restricts to a nontrivial irreducible representation of the derived
product, so has no cyclotomic constituent. In particular there is no
pole to remove. At each good place of \(M\) away from \(\ell\), use
the relative Frobenius polynomial \(X^2-a_vX+Nv\) and put
\(x_i(v)=\sigma_i(a_v)/(2\sqrt{Nv})\). The determinant on each
rank-two factor is cyclotomic by the polarization pairing, since the
Rosati involution acts trivially on \(F\). Thus the two normalized
roots on each factor have product one and sum \(2x_i(v)\).
The trace on \(U\) after division by \((Nv)^{w/2}\) is
\(h_v=\prod_i U_{m_i}(x_i(v))\), with \(U_j\) the Chebyshev polynomial
of the second kind. Label the embeddings using the chosen complex
embedding of the coefficient field. All permutations give the same law.

Write \(C=\prod_i(m_i+1)\), and let \(Z(s)\) be the shifted partial
product for \(U\). By the pieces hypothesis \(-Z'/Z\) is holomorphic
across \(\Re s=1\). Its prime-power terms of exponent at least two
converge absolutely on \(\Re s>1/2\), since each normalized power
trace is bounded by \(C\). Hence
\(\sum_{v\notin S} h_v\log Nv\,(Nv)^{-s}\) extends across the line.
Add \(C\) times the corresponding prime series with coefficient one.
The coefficient-one series has a simple pole of residue one and
otherwise analytic boundary by the zero-free line for \(\zeta_M\).
This also follows by using the trivial representation in the pieces
statement and removing the absolutely convergent higher powers.
The resulting coefficients are nonnegative. Apply
[Wiener–Ikehara, Korevaar Theorem 5.1](sources/korevaar-wiener-ikehara-2006.pdf)
to their right-continuous cumulative sum through \(Nv\le e^t\),
which vanishes for \(t<0\). Subtracting the constant contribution gives
\(\sum_{Nv\le X,\ v\notin S} h_v\log Nv=o(X)\). Partial summation and
the prime ideal theorem give limiting mean zero. These products and
the constant span the polynomials, dense on the cube, and
\(\int U_j\,d\mu=0\) for \(j>0\). This proves the assertion.

For \(T=\prod|x_i|\), \(D=\prod(1-x_i^2)\), this yields the following
orders of the **limiting** probabilities, as \(u\downarrow0\),
\[
 \Pr(T\le u)\asymp u\log^2(1/u),\qquad
 \Pr(D\le u)\asymp u^{3/2}\log^2(1/u).                          \tag{2}
\]
Indeed the one-coordinate distribution functions are comparable on
\([0,1]\) to \(z\) and \(z^{3/2}\), respectively, by integrating the
density near zero and the two edges. Their independent quantiles are
therefore comparable to \(Y_i\) and \(Y_i^{2/3}\) for independent
uniform \(Y_i\). The product of three uniforms has distribution
\(z(1+\log(1/z)+\tfrac12\log^2(1/z))\), by integrating the density
of the sum of three independent exponential variables.

At one failure \(T=|b_v|/(8\sqrt p)\), \(D=d_v/(64p^2)\) in the
[cofactor notation](../foundations/extended-geometry/CM_NEWTON_SATO_TATE_COFACTOR_BULK.md).
Taking any fixed small threshold first and then sending it to zero
excludes sub-Weil cofactors in relative density over arbitrary \(K\)
under the hypothesis. The existing pairwise result over totally real
bases retains its own **quantitative discrepancy**. Here (2) gives no
uniform rate for varying \(u\), and no distribution conditioned on
failure. The [trace-dual test](../foundations/extended-geometry/CM_NEWTON_SPLIT_TRACE_FOURIER_CRITERION.md)
needs a prime-dependent additive character of frequency \(p^{1/6}\).
Locally realizable one-failure traces are already \(O(p^{-1/6})\)-dense.
The full-size cofactor case in `GAP-CM-THREE-BALANCED-PAIR-DENSITY`
survives the fixed-mode argument.

## Other possible transfers

* **Gaussian periods.** The [line-system and reduction statements](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L35722-L35790)
  of `Results.p_curvature_theorem` give a concrete test for
  `GAP-GAUSSIAN-REGULAR-TRANSCENDENTAL`. For a number-field system
  \(qY'=AY\) with integral polynomial data and \(q\ne0\), start at
  \(H_0=I\) and form \(H_{j+1}=qH_j'-jq'H_j+H_j A\), so
  \(q^jY^{(j)}=H_jY\). The zero condition is coefficientwise
  divisibility of \(H_p\) by \(p\) for every sufficiently large rational
  prime. Under that theorem, a transcendental regular actual Gaussian
  period would force infinitely many failures of this test on its
  minimal system. Clear Laurent poles by a rational gauge first.
  Our [regular core](../moments/vanishing/GAUSSIAN_G_FUNCTIONS_AND_GLOBAL_REGULAR_CORE.md)
  gives density-one **nilpotence** when the selected action vanishes.
  Even cofinite nilpotence allows nonzero curvature. For example
  \(q=1-t,\ A=\left(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\right)\)
  gives \(H_p=(p-1)!A\) and the solution
  \((-\log(1-t),1)^t\). This illustrates the difference for connections
  and makes no Gaussian realization claim. A full polynomial solution
  matrix with nonzero determinant modulo almost every prime ideal
  would meet `ReductionForm`. A single reduced vector would not suffice.
* **Plane Keller slices.** The [proper section statement](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L29493-L29501)
  identifies rational points with geometric conjugacy classes of sections
  on smooth proper geometrically connected curves of genus at least two
  over number fields. Our [slice restrictions](../jacobian/monodromy-theory/PLANE_SLICE_DIFFERENTIALS.md)
  concern \(\mathbf C(B)\), include genus one, and constrain pole orders.
  Even after number-field specialization to a higher-genus curve the
  theorem would need a section or a way of excluding sections. It gives
  no specialization back to the generic slice.
* **Arithmetic Keller fibres.** On a fixed [degree-ten \(A_{10}\) fibre](../jacobian/monodromy-theory/FIXED_KELLER_MAP_ALTERNATING_FAMILY.md),
  the nine-dimensional permutation representation modulo constants has
  no invariants by transitivity. The [Artin clause](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L22706-L22714)
  would give an entire \(L\)-function for this representation. At good
  primes its trace counts fixed roots minus one. This describes a given
  specialization, leaving the generic group and local-to-global
  constructions to the existing proofs.
* **Eisenstein prime ideals.** If the [unitary isobaric statement](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L22044-L22065)
  is identified with the angular Hecke factors, the
  [one-variable window argument](EISENSTEIN_HECKE_TRANSFER_AUDIT.md#uniform-prime-ideal-windows-conditional-on-the-78-theorem)
  permits \(\beta=1/2\) in place of \(7/8\), giving the sufficient
  budget \(H\eta\ge X^{1/2+\delta}\) for smooth windows of angular
  aperture \(\eta\) at fixed ray modulus and polynomial \(\eta^{-1}\).
  This requires the infinity-type identification in addition to finite
  order characters. The central shell still needs cancellation between
  quaternionic degrees.
