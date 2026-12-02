# A second prime pool for fixed-shift quadratic indicator correlations

The fixed-shift quadratic-indicator pair asymptotic (QP.10)–(QP.11),
including Connors–Keating and the five Smilansky forms, follows with
the stated weighted-dilation input G and classical Dirichlet estimates.
The same applies to the mixed square–hexagonal pair. This route replaces
the fixed zero-free half-plane ZF by centering the endpoints on integers
divisible by a prime from a second pool. Equation (C.2) for the original
centered coefficients remains open.

## 1. Reciprocal energy and the integer cofactor weights

In the notation of [the fixed-shift energy proof](../../results/pointwise-binary-splitting-semigroups/fixed-shift-comparison.tex),
write the prime and cofactor coefficients as \(a_p,b_m\), with
\(|b_m|\ll L^C\), and set \(Y=PR\). For \(s=t+\sigma+\nu\) a
smooth window \(W((s-S_0)/T)\) gives the exact energy expansion
\[
 \frac{T}{P^2R^2}\sum_{p,p',m,m'} a_p\overline{a_{p'}}b_m
     \overline{b_{m'}} e^{i S_0\log(pm/p'm')}
     \widehat W_+\bigl(T\log(pm/p'm')\bigr),
\]
where \(\widehat W_+(u)=\int W(v)e^{iuv}\,dv\). For \(p\ne p'\), the
gap \(d=pm-p'm'\) imposes \(m\equiv dp^{-1}\pmod{p'}\) and
\(m'=(pm-d)/p'\). This is a reciprocal congruence with a signed
cofactor weight on each solution. For each fixed \(d,p,p'\) the
progression contains \(O(R/P+1)\) choices. Set \(\Delta=Y/T\).
The absolute contribution of \(|d|\le H\) for unequal primes is
\(O(L^C(H+1)/\Delta)\). The same count and rapid kernel decay
remove \(|d|\ge\Delta L^A\) to arbitrary logarithmic precision
by taking \(A\) large. Equal primes contribute \(O(L^C/P)\) by the
ordinary cofactor mean value. Throughout \(T\ll xL^{O(1)}\),
\(\Delta/P^B\to\infty\) for every fixed \(B\). The estimate therefore
requires control of signed cofactor correlations over large additive
gaps and many lifts of each reciprocal residue.

Axiom's [reciprocal Type II fourth-moment lemma](https://github.com/AxiomMath/LeanEval-solutions/blob/0d9be0a3aaad5d3c5479e7ea883224f9e040e07c/stacks/LeanEval/Chowla/ChowlaDraft/ReciprocalTypeII.lean#L22-L38)
sums a primitive additive character on a finite polynomial quotient by
a monic squarefree modulus. Orthogonality bounds its fourth moment by
the [energy of two sums of inverses in that quotient](https://github.com/AxiomMath/LeanEval-solutions/blob/0d9be0a3aaad5d3c5479e7ea883224f9e040e07c/stacks/LeanEval/Chowla/ChowlaDraft/ReciprocalEnergyMonic.lean#L38-L92).
Bagshaw–Shparlinski [Theorem 2.2](https://arxiv.org/pdf/2112.02257#page=4)
counts these collisions for degree balls modulo an irreducible.
Bourgain–Garaev [Theorem 2](https://arxiv.org/pdf/1309.1124#page=2)
counts inverse sums of integer primes in residue rings. These collision
counts leave the cofactor weights and real logarithmic kernel in the
displayed expansion to be estimated. Axiom's
[Kummer character sum lemma](https://github.com/AxiomMath/LeanEval-solutions/blob/0d9be0a3aaad5d3c5479e7ea883224f9e040e07c/stacks/LeanEval/Chowla/ChowlaDraft/KummerTwistCharacterSum.lean#L94-L100)
deduces finite character cancellation from twist point counts.
Sawin–Shusterman [Appendix A.2, Proposition A.4](https://arxiv.org/pdf/1808.04001#page=39)
provides finite Kloosterman completion.
The [Petrow–Young Weyl bound](https://annals.math.princeton.edu/wp-content/uploads/annals-v192-n2-p03-s.pdf#page=3),
Corollary 1.3, bounds the value of \(L(1/2+it,\chi)\) for primitive
characters of cubefree conductor. The prime polynomial in this
argument instead requires control of the logarithmic derivative on
a contour near one.

A version of (C.2) for arbitrary bounded cofactors would imply
arbitrary logarithmic pointwise prime savings. For modulus one and
a nonnegative smooth cofactor cutoff of positive mass, take the
coefficient \((m/R)^{-is_*}\). After removing \(R^{is}\), its
polynomial has modulus bounded below on a fixed neighborhood of
\(s_*\). This test can retain the selected-bank exclusion. Its
reciprocal mass is bounded, so fixed-order Bonferroni gives positive
density on the cutoff interval. The error in the reciprocal sum
decreases factorially in the truncation order, and counting residues
for the fixed-order divisors costs only \(x^{o(1)}\) points.
The derivative of \(P^{-is}P_r(s)\) is bounded by an
absolute constant for bounded prime weights on \(p\asymp P\).
A prime value of modulus \(v\) at \(s_*\) consequently contributes
\(\gg v^3\) on a one-sided interval of length \(\gg v\), including
at the ends of the height range. Thus cofactor norms alone would
require pointwise prime cancellation of the original strength.

## 2. Restricting and centering the endpoints

Use the notation of [the quadratic-indicator proof](QUADRATIC_CHARACTER_INDICATOR_PAIRS.md),
including \(a=n_S\), \(v=n/a\), \(y=\exp(L^{2/5})\),
\(E=\exp(\sqrt L)\), and \(V=\prod_{p\le y}(1-1/p)\). For its fixed
even common comparison modulus \(L_0\), take
\[
 \mathcal Q=\{\ell\equiv1\bmod L_0:
                e^{L^{4/5}}\le\ell\le e^{L^{9/10}},\ \ell\ {\rm prime}\},
 \qquad A(s)=\prod_{\ell\in\mathcal Q}(1-\ell^{-s}),\qquad \rho=A(1).
\]
These primes are split for both endpoints and lie above all the
small-record and bad primes. Mertens in the fixed class gives
\(\rho\asymp L^{-1/(10\varphi(L_0))}\). Write \(I_{\mathcal Q}(n)\)
for the indicator of having a prime divisor in this pool.

For each endpoint replace \(f\) by \(f^+(n)=I_{\mathcal Q}(n)f(n)\).
With \(F_R(s)=(s-1)^{-1/2}H_R(s)\) as in (QP.12), put
\[
 H_R^+(s)=H_R(s)(1-A(s)),\qquad
 M^+_J(u)=\sum_{j=0}^J\frac{(H_R^+)^{(j)}(1)}{j!}
                    \frac{(\log u)^{-1/2-j}}{\Gamma(1/2-j)},
\qquad
 D^+(n)=I_{\mathcal Q}(n)f(a)(1+\chi(v))
                   \frac{M^+_J(v)}{V(1-\rho)} .
\]
Use the bulk formula through the same fixed power range as (QP.14)
and a nonnegative bounded extension outside it. Both endpoints
remain exactly invariant under the original identity-class bank
primes, including powers. Freeze all functions at the outer scale.

For a character \(\eta\) modulo the polylogarithmic test modulus
refined to contain the fixed conductor, the restriction
\(I_{\mathcal Q}\) multiplies the twisted rough series by
\(1-\prod_{\ell\in\mathcal Q}(1-\eta(\ell)\ell^{-s})\).
This holds for the actual indicator and the unweighted rough
population because the Euler factors at these split primes are
geometric. For the actual indicator both singular branches, the
principal character and \(\chi\), have multiplier \(1-A(s)\).
The unweighted rough population has principal residue
\(V(1-\rho)\). The projection \(1+\chi(v)\) gives both branches
in the model.

In the smooth Mellin argument use height \(\exp(L^{1/10})\)
and the line \(\Re s=1-cL^{-9/10}\). The classical region
and ineffective Siegel separation from (C.1) give a zero-free
rectangle, after choosing Siegel's exponent for the fixed
polylogarithmic conductor bound. The finite Euler factors
cost \(L^{O(1)}\) since \(p^{1-\Re s}\ll1\) for all removed
primes and \(\sum_{p\le\max\mathcal Q}1/p=O(\log L)\).
The near-one \(L\)-factors have polynomial logarithmic bounds
away from the principal pole, by truncating their Dirichlet
sums at a fixed power of height and conductor and partial
summation of the tails. For \(N=Y/a\) in the (C3) ranges,
the left edge saves \(N^{-cL^{-9/10}}\le e^{-c' L^{1/10}}\);
Mellin decay pays the horizontals and initial tail.

In a disk of radius \(2cL^{-9/10}\) at one,
\[
 \left|\log\frac{A(s)}{\rho}\right|
   \ll |s-1|\sum_{\ell\in\mathcal Q}\frac{\log\ell}{\ell}
   \ll 1,\qquad H_R(s)\ll H_R(1).
\]
The second bound follows from the Euler factors in (QP.13).
The Taylor remainder of \(H_R^+\) on the smaller Hankel cut is
\(O_J(H_R(1)(L^{9/10}|s-1|)^{J+1})\). Integrating it against
\((s-1)^{-1/2}N^s\) gives
\(O_J(N H_R(1)L^{-1/2-(J+1)/10})\), with the fixed smooth test
norms as extra logarithmic costs. Extending the finite Hankel
integrals for the Taylor terms gives \(M_J^+\) by the reciprocal
Gamma formula, with an exponentially small tail. The Mellin
transform of the test is kept intact, so the resulting density
is in the rough argument \(u\). Applying the unweighted
estimate with the smooth density included in the test centers
\(D^+\) against the indicator. Character orthogonality applies
because the rough integer is a unit at the test modulus. This
proves (C3) to any fixed precision by choosing \(J\).

On the same disk \(H_R^+/(1-\rho)-H_R\) vanishes at one
and is \(O(H_R(1)\rho)\). Cauchy's bound for its Taylor
coefficients gives, on the bulk range,
\[
 \frac{M_J^+(u)}{1-\rho}
       = M_J(u)\bigl(1+O_J(\rho L^{-1/10})\bigr).
\]
In particular (C1) holds. The positive (C4) bounds for \(f,D\)
apply by domination on retained records, and outside them the
same Rankin population bound applies to the bounded endpoints.

For the original positive products \(f_1 f_2\) and \(D_1 D_2\)
on the fixed-shift line, requiring either endpoint to have no
prime from \(\mathcal Q\) adds one forbidden root modulo each
\(\ell\in\mathcal Q\) in the upper sieve of (CK.10) or (QP.17).
The new atoms are disjoint from the bank, bad-prime and inert
atoms. They lie below the small power cutoff of the existing
sieve. They multiply its Euler product by \(\rho\) and have
modulus at most \(p^2\) and at most \(2p\) forbidden residues
per prime, within the existing CRT error. The same applies to
the side-specific sieve for the mixed square–hexagonal pair.
Thus the loss in a bulk interval \(I\) is
\[
 O_{f,h,J}\bigl(|I|\rho/L+x^{1/2}L^C+xL^C e^{-cL^{1/10}}\bigr).
\]
On retained records the normalized density comparison then
replaces the restricted original model product by \(D_1^+D_2^+\)
at cost \(O_{f,h,J}(x\rho L^{-1-1/10})\) plus the record tails.

## 3. Full-height energy for the restricted endpoints

In the fixed-shift energy proof use the original small prime
polynomial \(P_r\), the same \(T_0=xL^{O(1)}\) and
\(Z=e^{L^{1/16}}\), and the cofactor for \(\xi^+=f^+-D^+\).
The bounded list coefficient left after factoring the selected
small prime depends only on \(m_S\), with size \(L^{O(1)}\).
It is invariant under every \(\ell\in\mathcal Q\).
Estimate (C.1) covers intermediate heights. The remaining
arguments \(s=t+\sigma+\nu\) satisfy \(Z/2\le |s|\le2T_0\).

For any requested \(A_0\), let
\(\mathcal E=\{s:Z/2\le |s|\le2T_0,\ |P_r(s)|>L^{-A_0}\}\).
Choose \(k=\lceil\log(4T_0)/\log(CP)\rceil\) with \(CP\) an
upper bound for the primes in the piece. Unique factorization
in \(P_r(s)^k\) bounds the sum of squared coefficients by
\(k!(C'/P)^k\). The ordinary mean value theorem with length
\((CP)^k\ge4T_0\), followed by Markov, gives
\[
 |\mathcal E|\ll L^{2A_0k} k! (C'')^k=x^{o(1)}
\]
since \(k\ll L^{7/8}\). The original long-cofactor mean
value gives the desired saving on the complement, by the
choice of \(A_0\). The interval for \(s\) includes all
retained translations.

Remove from the cofactor \(m_S>E\) and the integers divisible
by any \(\ell^2\), \(\ell\in\mathcal Q\). The Rankin population
bound and \(\sum_{\ell\in\mathcal Q}\ell^{-2}\ll e^{-L^{4/5}}\)
make these parts negligible in the normalized ordinary mean
square because \(R\gg T_0\). Write \(m=\ell u\), selecting a
divisor \(\ell\) with weight \(1/(1+\omega_{\mathcal Q}(u))\).
These weights sum to one on the retained integers. On the
excluded square-divisible integers the sum is at most one, so
the expression can be extended back at the same square cost.

In the actual term \(f(\ell u)=f(u)\). In the model term \(a=u_S\)
and \(\chi(u/a)\) are unchanged by \(\ell\). On each dyad
\(\ell\asymp Q\), Taylor-expand \(M^+_J(Qu e^z/a)/(V(1-\rho))\)
in \(z=\log(\ell/Q)\). Its \(j\)-th logarithmic derivative is
\(O_{J,j}(L^{-3/10-j})\) because \(a\le E\), \(\ell u\asymp R\)
and the coefficients of degree \(i\) in \(H_R^+\) are
\(O_i(H_R(1)L^{9i/10})\). Each Taylor term is a product of an
admissible smooth weight in \(\ell\) and a bounded coefficient
in \(u\). At any chosen fixed order the divisor weights bound
the collapsed pointwise error by the Taylor remainder.
Increasing the order gives any fixed logarithmic precision
by ordinary mean value at length \(R\).

Separate the smooth product cutoff \(g(\ell u/R)\) by Mellin
inversion and split the residue condition modulo \(q\) into
classes of \(\ell,u\). The resulting terms have a prime sum
normalized by \(Q\) and a cofactor at length \(N=R/Q=x^{1+o(1)}\)
normalized by \(N\). The dyadic and residue partitions have
fixed logarithmic costs. Truncate the new Mellin translation
\(\nu'\) at a sufficiently large fixed power of \(L\). The tail
is justified by the restricted mean value below, uniformly in
arbitrary translations of its polynomial, and the trivial
bound on the prime sum.

The normalized \(Q\)-prime sums on \(\mathcal E\) with retained
translations are \(O_D(L^{-D})\) for every fixed \(D\).
Khale [Theorem 1.1, equation (1.2)](https://arxiv.org/pdf/2210.06457#page=1)
gives the Vinogradov–Korobov width
\(\bigl(10.5\log q+61.5(\log |s|)^{2/3}
(\log\log|s|)^{1/3}\bigr)^{-1}\) for \(|s|\ge10,\ q\ge3\).
Use orthogonality at the effective modulus, enlarged to a
multiple of \(L_0\) and at least three. In Mellin inversion
with weight \(w(v)/\log(Qv)\) apply this width to the logarithmic
derivative at the translated height. Truncate at half that
height in absolute value, so the contour crosses neither
principal pole nor real exceptional zero. The line
\(1-c L^{-7/10}\) lies inside the region with room for a
polynomial-logarithmic local logarithmic-derivative bound.
The vertical saving is \(\exp(-c'L^{1/10})\) from
\(\log Q\ge L^{4/5}-O(1)\). Horizontal segments and the
initial tail cost \(L^{O(1)}|s|^{-j}\) with fixed sufficiently
many derivatives. Prime powers are exponentially small.
Smooth a sharp subinterval of a dyad in endpoint strips
of relative width \(L^{-B}\). Counting integers in them costs
\(O(L^{-B}+Q^{-1})\) after normalization.

For \(c_u\ll L^C\) supported on \(u\ll N\), Soundararajan
[Lemma 2.6](https://arxiv.org/pdf/1606.08021#page=10) gives
\[
 \int_{\mathcal E}\left|N^{-1}\sum_u c_u u^{i(s+\nu')}\right|^2 ds
   \ll L^{2C}\left(1+\frac{|\mathcal E|\sqrt{2T_0}\log(2T_0)}{N}\right)
   \ll L^{2C}.
\]
Translation is absorbed in the coefficients, and the second
term in parentheses is \(x^{-1/2+o(1)}\). Multiplying by the
\(Q\)-prime saving and using Minkowski pays every fixed
logarithmic cost. This proves (C.2) for the restricted model
with the original retained Mellin translations. The threshold
and new analytic precisions are chosen after the graph costs.
Taylor and Mellin orders change constants and finite logarithmic
budgets only. The final density depth is still chosen after
the low-frequency budgets.

## 4. Inserting the estimate into the comparison

Use the fixed-shift proof with \(f_i^+,D_i^+\) at each outer
scale. The [graph reduction](../../results/pointwise-binary-splitting-semigroups/graph.tex)
uses boundedness and exact bank invariance at that fixed scale,
so no inter-scale identity for \(f_i^+\) is required. Its
character frame uses classical Siegel–Walfisz. In the
[frequency argument](../../results/pointwise-binary-splitting-semigroups/fixed-shift-comparison.tex)
the low, intermediate and upper tail bounds are respectively
(C3), (C.1) and the ordinary mean-value tail. Section 3 replaces
the full-height step that imported ZF. The reconstruction,
endpoint smoothing and signed replacement in
[the assembly](../../results/pointwise-binary-splitting-semigroups/assembly.tex)
give the original \(O(x L^{-1-1/(8192\varphi(L_0))})\) bulk
comparison error. Removing the restriction costs only the smaller
physical-scale error of Section 2. The existing quadratic model
evaluation and local constants apply directly.

The retained dependency is G with its exact hypotheses and
existing assurance. The original (C.2), the general arithmetic-model theorem,
the reflected target-conductor problem, and higher correlations
remain separate. The analytic input is the second-pool large-values
method from [Soundararajan, Section 4](https://arxiv.org/pdf/1606.08021#page=13)
with the new centered fixed-shift model. Section 1 identifies
where an inverse-energy estimate would enter a direct proof.

## 5. Logarithmic shifts for fixed genera

The same substitution proves (CK.17) and equation (1) of
[GenusLogarithmicPairs](HEIMRATH_CORRELATION_BRIDGES.md#statement)
using G and classical Dirichlet estimates. Both dyadic and cumulative
counts retain their stated errors, uniformly for
\(1\le |h|\le L^A\) for each fixed \(A>0\). The genus result applies
to two arbitrary fixed genera, including mixed fields and nonmaximal
orders. The Gaussian proof retains modulus \(4\) and its sharper
relative exponent \(1/16384\).

For genus indicators take \(L_0=m\) from GenusLogarithmicPairs. Write
\(n=av\) as in Section 2 and replace the record factor \(f(a)\) in
the density there by the actual local mask \(P_{i,y}(av)\). This
mask is periodic in the rough unit \(v\bmod m\) for fixed \(a\).
The re-centering proof tests the same restricted rough series
against the product of this mask and the periodic test in (C3).
It therefore uses the same two branches. The Mellin derivative
cost and the quantitative bound on test periods are unchanged
up to fixed powers of \(L\). The pointwise density comparison
in Section 2 holds with the mask on both sides.

A second-pool prime \(\ell\equiv1\bmod m\) leaves \(a\) fixed
and preserves \(P_{i,y}(av)\) and \(\chi_i(v)\). At a bad
prime it is a local square unit and at every other prime in the
record it is a unit. Also \(\chi_i(\ell)=1\), so multiplication
by \(\ell\) preserves the actual rough indicator \(g_i\).
Thus in the extraction \(n=\ell u\), the entire mask can be
absorbed in the short cofactor in Section 3, with no change to
the Taylor separation. Multiplication by original bank primes
preserves \(I_{\mathcal Q}\), so the bounded restricted endpoints
and their models retain exact bank invariance at the frozen scale.

In the uniform comparison of CK §7.1 and the genus proof, G uses
the single displacement exponent \(C_2=A\). The lifted arcs number
\(O(L^{A+2B_0})\), have denominators \(q\le L^{A+B_0}\), and use
height \(T_0=XL^{B_0+B_1}\) and the original cofactor length.
Sections 2–3 give arbitrary logarithmic precision for any such
fixed budgets. Their major-arc insertion and low-frequency
centering therefore work uniformly for all shifts in the stated
range. The cutoff and density depths can be chosen in the same
order as in CK §7.1.

The omission estimate uses the original uniform sieve scale
\(XJ(h)/L\) in CK or \(XJ_{12}(h)/L\) for genera. All second-pool
primes exceed \(|h|\), are split for both slots, and are outside
the bad and bank primes. Adding one forbidden root per pool prime
on the omitted slot consequently multiplies the upper-sieve main
bound by \(\rho\), with the same uniform CRT error. The model
comparison costs an additional relative \(O(\rho L^{-1/10})\)
on retained records. Since \(1/(10\varphi(L_0)) >
1/(8192\varphi(L_0))\), both costs are absorbed in the original
comparison error. The original unconditioned local model
evaluation, collision factors and dyadic summation apply as
written.

This only substitutes the logarithmic-shift pair input in later
proofs. In particular it supplies the first two window moments.
The signed Gaussian third-factorial estimate remains open and
its existing auxiliary comparisons also use ZF at subexponential
conductors. Reflected comparisons still have target-sized
conductors.
