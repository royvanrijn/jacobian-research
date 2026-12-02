# Internal audit of the simple exact [6,6] witness and rational family

Reviewer: isolated AI agent, 2026-12-02. Scope: a fresh targeted proof audit of HG16 and HG17, with the explicit constants and proof targets supplied by the coordinating agent, then the retained note and checker. This is internal mathematical review and same-environment replay. It is not PDF-only review, external human/specialist review, formal verification, or a historical-priority determination.

## Reviewed final edition and verdict

| Source | SHA-256 |
|---|---|
| `research/arithmetic/GENUS_THREE_SIMPLE_SIX_SIX_TORSION.md` | `420ef264df911853ed008f3929f62b58b2b53ed6a9af2b971018b30f950c60c2` |
| `research/arithmetic/verify_genus_three_simple_six_six_torsion.py` | `6b7b349671bd0638d10d5fc6087374fdf76b10d8e3cb9e69612b41c3f8290397` |

**Verdict:** no unresolved mathematical flaw found in the final HG16/HG17 argument. The explicit curve is smooth genus three, its Jacobian is geometrically simple, and its complete rational torsion subgroup is exactly `(Z/6)^2`. The stated progression `s=-3 mod 8987` preserves the hypotheses and certificates and contains infinitely many geometric curve isomorphism classes. Neither result computes the Mordell-Weil rank or entire Mordell-Weil group.

One substantive local-control issue was detected during review and corrected in the final edition: U is not squarefree modulo 11. The final note and checker correctly use prime 19 to preserve the squarefree-support and branch-coprimality conditions. Prime 11 still supplies smoothness, independence and absolute simplicity. This issue is **corrected**, not an outstanding objection.

No shared source, checker, canonical status, paper, metadata or navigation file was edited by this reviewer. Only the scratch review files were created.

## 1. Ramified common support: direct proof and exact divisor replay

Use the displayed polynomials U,V,H,K and

`F=x^2 H^2-x U^3=(x-2)^2 K^2-(x-2)V^3`.

F is squarefree of degree seven, and its quotient by `x(x-2)` is an irreducible quintic. The odd-degree model has one rational infinity. Over the geometric curve, define `E_0` to be W0 plus the selected points above the roots of U, and `E_2` similarly using W2 and V. These effective divisors have degree three and are rational over Q.

For `f_0=x^2 H+xy`, the norm is `(xU)^3`. At W0, squarefreeness gives uniformizer y with `ord_W0(y)=1` and `ord_W0(x)=2`. Therefore the polynomial term has order four and xy has order three. Their orders differ, so no leading cancellation occurs: `ord_W0(f_0)=3`. This explicitly handles the common factor of g, ell and q; the generic coprime-support lemma cannot be applied there.

At a root b of U, coprimality gives `b H(b) != 0`. On the selected branch `y=-bH(b)`, the conjugate factor is nonzero. Since U has a simple root, the norm has order three and so does f_0. There are no other finite zeros. At infinity, x and y have pole orders two and seven; `x^2H` has pole order eight and xy has pole order nine. Thus the pole order is exactly nine, and

`div(f_0)=3 E_0-9 infinity`.

The identical argument with x-2 gives `div(f_2)=3 E_2-9 infinity`. In particular both marked degree-zero divisor classes are killed by three.

The scratch support checker constructed the exact quadratic function field over Q and verified both entire principal-divisor equalities, including the branch valuations 3, degree-two closed-point valuations 3 and infinity valuation -9. This checks more than the polynomial norm or the Cantor statement `3T=0` alone. It agrees with the retained checker's exact Q-valued Mumford/Cantor calculation.

## 2. Independence and exact full torsion

The reductions of the two three-torsion classes at 11 have nine distinct linear combinations; hence no rational relation between them exists. The branch classes `[W0-infinity]` and `[W2-infinity]` are rational two-torsion and independent. For a direct alternative to the branch-subset description, their Mumford representatives have u-polynomials x, x-2 and x(x-2), all nontrivial reduced divisors of degree at most the genus. The retained final checker additionally verifies all 36 mixed combinations at 11.

The good-reduction Jacobian orders at 11,19,43 are 1584,7128,84996, whose gcd is 36. Rational torsion injects at these odd good primes over Q; alternatively prime-to-residue-characteristic injection at several distinct primes is already enough for the asserted gcd bound. Consequently there is no extra primary torsion, and the known subgroup of order 36 is the entire rational torsion group. Its primary factors are `(Z/2)^2` and `(Z/3)^2`, giving exactly `[6,6]`.

The Frobenius polynomials were not merely read from a database. Direct point counts over the three extensions of each finite field reconstruct them by Newton identities and reciprocal symmetry. The count triples are `(13,133,1489)`, `(20,380,7124)`, `(47,1829,80195)`, at primes 11,19,43 respectively. They match the displayed polynomials and their values at one.

## 3. Absolute simplicity: complete cutoff and specialization bridge

The degree-six P11 is irreducible over Q. If two distinct roots alpha,beta have root-of-unity ratio zeta of order m, then zeta belongs to `Q(alpha,beta)`, a field of degree at most 36. Thus `phi(m)<=36`. The elementary prime-factor formula gives

`phi(m)^2/m = product over p^e || m of p^(e-2)(p-1)^2 >= 1/2`:

the only possible factor below one is p=2,e=1, and it equals one half. Hence `m<=2 phi(m)^2<=2592`. This is a proved complete cutoff, not a search heuristic.

The resultant `Res_X(P11(X),P11(zX))` has roots exactly the quotients of roots of P11, with the six diagonal roots contributing `(z-1)^6`. Separability and nonzero roots make the residual value at one nonzero. Over Q, a primitive mth root is a zero exactly when the irreducible cyclotomic polynomial Phi_m divides the residual. All 71 orders `2<=m<=2592` with `phi(m)<=36` were excluded exactly.

As a separate implementation of this exclusion, the scratch support checker worked over each cyclotomic field Q(zeta_m) and computed `gcd(P11(X),P11(zeta_m X))`. Each gcd was constant for the same complete list. A polynomial in X^3 supplied a positive root-of-unity-ratio control, which this gcd test correctly detected. This alternate exact calculation corroborates the resultant certificate; it still uses the installed Sage algebra ecosystem and is not an independent external implementation/replay.

No quotient of distinct roots is therefore a root of unity. For every n>0, the six conjugates of alpha^n remain distinct. Since alpha^n lies in Q(alpha), its degree is exactly six. The Frobenius polynomial over each finite extension is consequently irreducible, so no proper abelian subvariety can occur over that extension. Every geometric abelian subvariety descends to a finite extension, proving absolute simplicity of the reduction. This argument does not need ordinarity.

For the characteristic-zero bridge, a proper geometric abelian factor yields a nontrivial idempotent in `End^0(J)` after a finite number-field extension, by Poincare reducibility. At a place above 11, good reduction persists after base change. Endomorphisms extend to the good abelian model and specialize injectively: prime-to-11 Tate modules identify the generic and special actions and act faithfully on endomorphisms. A nontrivial idempotent would remain nontrivial after specialization, contradicting absolute simplicity of the geometric reduction. Thus the generic J is geometrically simple. Merely irreducibility over F11 without the extension-field argument would not have sufficed; the present proof includes the needed stronger argument.

Primary confirmation was inspected in [Howe-Zhu, arXiv:math/0002205v1, Proposition 3(2), Lemma 4 and proofs, printed pp. 4-5](https://arxiv.org/pdf/math/0002205): the sufficient direction requires a simple finite-field variety and equality Q(pi^n)=Q(pi) for every n, with no ordinary hypothesis. The extension and specialization inputs were checked in Milne's own [Complex Multiplication notes, Section 6, pp. 48-51](https://www.jmilne.org/math/CourseNotes/CM.pdf) and the faithful Tate-module action in his [Abelian Varieties notes, Theorem 10.15 and proof, printed pp. 49-50](https://www.jmilne.org/math/CourseNotes/AV.pdf). The written argument above also explains the exact use of these inputs.

## 4. Rational Padé family and every point of the progression

The rational identities in Q(s)[t] check exactly. The numerator in (6) is divisible by `(t-a)^3`, the two expressions in (7) divide by t and t-1, and both forms in (8) coincide with degree seven. The scratch family audit separately substituted the given coefficients into the four stated linear Padé equations, including both derivative formulas, and checked that the coefficient determinant is nonzero in Q(s). Thus the claimed derivation is consistent and generically determines the four coefficients.

The specialization satisfies `F(x)=30118144^2 f_(-3)(x/2)`. The scratch audit also checked the marking functions, not only the curve equation:

- `5488 U_(-3)(t)=U(2t)` and the corresponding equality for V;
- `30118144 h_(-3)(t)=2H(2t)` and the corresponding equality for k,K;
- 30118144 is a unit at 11,19,43.

Consequently the model transformation identifies the marked divisors and branch classes in every reduction used by the proof.

For each rational coefficient c(s), the retained checker clears the denominators of both numerator and denominator polynomials and divides their common integer content. This produces integer numerator and denominator polynomials representing the same rational function. The denominator evaluated at -3 is a unit at each of 11,19,43. Every integer s congruent to -3 at those primes therefore makes c(s) integral with the same reduction, and no such denominator can vanish in Q. This covers f,h,k,U,V and hence also L, the constant coefficient of V. The explicit intermediate denominators in a and Delta are likewise nonzero on this progression.

The fixed reductions preserve the leading coefficient and squarefreeness of f, so every parameter in the progression yields a smooth genus-three curve. The nonzero L and endpoint controls keep the ramified marking argument valid. Prime 19 preserves all additional squarefree-support and coprimality conditions, now explicitly checked in the final source. Thus every parameter, not only almost every parameter, has the marked three-torsion classes, the branch two-torsion classes, the exact order bound 36 and the same absolute-simplicity certificate.

The detected local-control issue was the earlier sentence asserting that prime 11 alone preserved marking nondegeneracy. In the integral x-coordinate, `U mod 11=2(2x+1)^2`; hence this sentence did not justify squarefreeness of U in every characteristic-zero specialization. The final edition replaces that step with the valid prime-19 control. Repeated support at 11 causes no issue for reducing the valid degree-three divisor or its Mumford representative: it is simply an effective divisor with multiplicity two at an unramified point.

## 5. Nonconstant geometric invariant and infinitude

The transvectant implementation agrees with the binomial contraction formula. For a binary form transformed by M in GL2, a transvectant of order r contributes determinant weight r. J2 has coefficient degree two and determinant weight eight. G has coefficient degree two and determinant weight four. Hence J4 has coefficient degree four and determinant weight sixteen, matching J2 squared. The quotient is unchanged by both GL2 coordinate changes and scalar multiplication of the binary octic. It is therefore a geometric curve invariant wherever defined; hyperelliptic genus-three isomorphisms induce a projective change of the branch coordinate.

The exact computed values are

`I(-3)=1384006035110475463952033207449145764810 / 11960511491599965416792107518823360807`,

`I(4)=7153749274805102414034508354498897834814101002274697610 / 61073815037767071730653650571025108670566836104262967`.

Both denominators are nonzero and the values differ. Thus I(s) is a nonconstant rational function. Every fibre is finite. Deleting its finitely many undefined parameter values from the infinite progression still leaves infinitely many values, hence infinitely many geometric curve isomorphism classes. This also distinguishes the canonically principally polarized Jacobians by Torelli. No separate assertion about unpolarized Jacobian isomorphism classes is needed for the stated curve-family conclusion.

## Executed commands and limits

Canonical Ubuntu-24.04 checkout and sole GitHub origin were verified earlier in this review task. Commands:

- `sage -python .scratch/genus-three-construction/root_exact_six_six_replay.py`: exit 0; rational classes, all 36 mixed combinations, all Frobenius polynomials, direct P11 point counts, complete root-of-unity certificate.
- `sage -python research/arithmetic/verify_genus_three_simple_six_six_torsion.py`: exit 0 on the final hash above; all retained certificates, including the corrected prime-19 family controls.
- `sage -python .scratch/genus-three-construction/paper_review_20261202/new_six_six_support_audit.py`: exit 0; exact Q-function-field principal divisors and alternate cyclotomic-field gcd checks with a root-of-unity-ratio control. Output retained in the same directory's `new_six_six_support_audit.log`.
- `sage -python .scratch/genus-three-construction/paper_review_20261202/new_six_six_family_audit.py`: exit 0; the retained checker plus exact marked-coordinate matching, prime-19 controls, Padé equations and nonsingular linear system, and invariant values. Output retained in `new_six_six_family_audit.log`.
- `sha256sum` on both retained final files: matches the reviewed hashes above.

This task did not alter canonical status or navigation, contact humans, write to external services, compute the rational Mordell-Weil rank, or establish that no later literature already contains an equivalent construction. The correct claim is an internally audited explicit realization of the exact [6,6] target recorded in the inspected March 2023 Mueller-Reitsma theorem, with a proved rational progression of infinitely many geometric curve classes.
