# Modular degree and two-Selmer groups · Technical companion

[Paper](watkins.pdf) · [LaTeX](main.tex) · [Review record](metadata.json) · [Table generator](verification/verify.py) · [Lean](lean/Watkins.lean)

[Corollary 1.2](watkins.pdf#page=2) proposes the following bound for the least modular degree to **the specified curve** \(E/\mathbf Q\).
\[
 v_2(m_E)\ge u(E)
 =\dim_{\mathbf F_2}\operatorname{Sel}_2(E/\mathbf Q)-\dim_{\mathbf F_2}E(\mathbf Q)[2]
 =\operatorname{rank}E(\mathbf Q)+\dim_{\mathbf F_2}\mathrm{Ш}(E/\mathbf Q)[2].
\]
The equality follows from Kummer theory with no finiteness assumption on the Tate–Shafarevich group. Watkins's rank divisibility follows immediately. Theorem 1.1 states the transitive estimate directly. Its proof in §14 uses the local calculations, support, base change and adjoint vanishing detailed below. With rational two-torsion [Theorem 14.3](watkins.pdf#page=109) gives the adjusted bound at every conductor independently of the transitive argument. The proof adapts [Tang's method](https://hexagonmath.org/pdf/2611.00285v1). His rank theorem is not a premise.

The preprint awaits specialist review. The [universal Selmer review](../../research/arithmetic/HECKE_WATKINS_UNIVERSAL_SELMER.md#internal-adversarial-review) remains open under `VERIFY-ARITH-HECKE-WATKINS-UNIVERSAL-SELMER`. No independent replay or external mathematical review has been recorded.

## Hexagon preprint

[Hexagon v1](https://hexagonmath.org/2612.11038v1) · [Deposited files and checksums](published/) · [Public metadata](published/hexagon-metadata.json)

Hexagon published the preprint on 29 December 2026. Its record declares primarily AI-generated text and no human understanding of the contribution. The [local form draft](HEXAGON.txt) and [prepared fields](hexagon-metadata.json) differ from the public record in the comments, provenance and list of tools.

The [local ZIP](watkins-hexagon-source.zip) matches the original upload. Both it and the public download contain `main.tex`, `style.tex`, ten tables in `verification/` and the same ancillary files. The [public PDF](published/paper.pdf) is a separate build. [Local checksums](SHA256SUMS.txt) identify the working files.

The archived supplement under anc/ contains the original programs, the auxiliary Lean source and the pinned Lake project. To keep the chosen CC BY 4.0 upload separate from the [LMFDB data](https://www.lmfdb.org/api/options), it supplies the query definitions and six-field digests. It reconstructs the test records from the nine pinned ecdata inputs and compares the SHA-256 digests with those of the original queries. This comparison makes no live LMFDB requests. The stored responses remain available for the repository checks below.

From the extracted archive root, use Python 3.12 with PARI/GP 2.15.4 on PATH. The first run downloads missing inputs. Use an empty cache to recompute the descents. The optional all-degree numerical run adds --degrees to the second command.

~~~sh
python3 -B anc/replay.py CACHE
python3 -B anc/replay.py CACHE --full --jobs 4
(cd anc && lake exe cache get && lake env lean Watkins.lean)
~~~

## Comparison with Patrick Allen

[Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2) gives \(v_2(m_E)\ge s+\omega(N)-1\) if \(2\parallel N\), rational two-torsion vanishes and the minimal discriminant has odd valuation at every multiplicative prime. Here \(s\) is the binary Selmer dimension. The proposed bound on all curves without rational two-torsion is
\[
 v_2(m_E)\ \ge\ s+b-1+\delta_2\ \ge\ s.
\]
At odd primes count one for each additive prime, one for each multiplicative prime of odd depth, one for a split torus with residual Frobenius a transvection at even depth, and \(a(p)-1\) for scalar Frobenius at even depth. Their sum is \(b\). Section 2 defines the scalar depth \(a(p)\). The dyadic term \(\delta_2\) is one for global \(S_3\) and multiplicative reduction at two with split torus or odd depth, and zero otherwise.

On Allen's family \(b=\omega(N)-1\) and \(\delta_2=1\). The exponent agrees exactly. The paper explains why the unconditional theorem on that family does not give the new implication on the larger family. The pair [142.d1](https://www.lmfdb.org/EllipticCurve/Q/142/d/1) and [92.a1](https://www.lmfdb.org/EllipticCurve/Q/92/a/1) shows what changes.

**The two opening degrees are exact.** Section 15.1 proves the Selmer dimensions by descent. On both curves the eigenvalue \(-3\) of \(T_3\) singles out the elliptic plane in integral homology tensored with \(\mathbb Q\). The denominator of its projector is the degree. The [integer checker](verification/projector.py) constructs both homology lattices using Farey triangles. It takes no database input and needs only Python. It also checks the valuations for a twist pair at levels 176 and 11. From this directory run

~~~sh
python3 verification/projector.py
~~~

| Curve | Homology rank | \(h(-3)\) | Content of \(h(T_3)\) | Degree | \(v_2(m)\) |
|---|---:|---:|---:|---:|---:|
| 142.d1 | 34 | −9,072 | 252 | 36 | 2 |
| 92.a1 | 20 | 48 | 8 | 6 | 1 |

Section 3 constructs the integral functional in two steps. Put a canonical differential on the product of the local spaces. On each matrix cone this takes one slope coordinate. Then cut by the remaining equations. Lemma 3.1 applies even with positive Koszul homology or further terms in the local resolution. The article gives an example with first Koszul homology of order eight. This removes the need to resolve the cones by maximal minors, to compare global complete intersections or to assume Cohen–Macaulayness of every dyadic ring. Specific local depth calculations remain. Sections 7–10 establish the proposed local estimates. Sections 11–14 explain the passage to the Hecke algebra, an integral differential and the specified curve.

Section 5 uses [Kisin, Corollary 2.7.7 and Theorem 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0) for finite coefficient algebras and formal smoothness of the entire framed potentially crystalline generic fibre. A single Frobenius trace on his period module distinguishes the signs. Traces on the two inertial lines give the parameters in Section 13. This removes the use of Tung's Theorem 5.1.1.

[Two curves determine the supersingular disk](watkins.pdf#page=29). On \(y^2+y=x^3+ix^2\), for \(i=0,1\), the Frobenius traces are \(0,-2\). The [order-four comparison](watkins.pdf#page=19) gives a Galois element for which the two traces differ by two modulo four. This calculation precedes any use of the tangent dimension. The spherical eigenvalues lie in \(2O\), so the central trace series has unit linear term.

The [spherical calculation on p. 30](watkins.pdf#page=30) now gives the coordinate itself. If the two covariant Frobenius values are \(\alpha(2),\beta(2)\), their product is \(1/2\). The three neighbours give \(2\alpha(2)+2\beta(2)\), exactly the dual Frobenius trace, including a repeated root. For any \(a\in2\mathbf Z_2\), the polynomial \(X^2-(a/2)X+1/2\) gives a weakly admissible filtered module with jumps \(-1,0\). [Berger, Theorem V.2.1](https://numdam.org/item/AST_2008__319__13_0.pdf#page=21) realizes it. A primitive spherical vector puts its reduction in the supersingular block. This proves injectivity directly. The ordinary charts retain the Khare–Wintenberger input.

## Checking the changes of convention

The argument uses the covariant Tate module \(V\) with determinant \(\chi\) cyclotomic. Arithmetic reciprocity sends 2 to arithmetic Frobenius in the ordinary chart. In the smooth correspondence 2 maps to geometric Frobenius. The period module in Section 5 is contravariant.

| Passage | What to check in the proof |
|---|---|
| Section 6, compact types | [Paškūnas–Tung §§4.4 and 6.2](https://arxiv.org/pdf/2104.08948v2) and [Colmez–Dospinescu–Paškūnas, Corollary 1.2 and Theorem 1.3](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf#page=2) agree by the determinant pairing. The type lattice pairs with the compact dual by evaluation. The two good curves in Section 4 force a unit linear term for a central Galois trace in the spherical coordinate. |
| Sections 6–7, trace disks | For the upper triangular induction of values \(u^{-1},u\) the spherical sum is \(u+2u^{-1}\). The two Galois parameters are \(\mu_u^{-1},\varepsilon\mu_u\), with \(\mu_u\) unramified of geometric Frobenius value \(u\). On the compact dual the first character survives. See (Dual). In (CH) the matrix size \(d\) is the rank of the modified Colmez module. The identity \(d\operatorname{rank}_B M=2\) forces the central quotient to have the full dimension. |
| Sections 6.5 and 9, odd conductor | [Loeffler–Weinstein, Theorems 3.3, 3.5–6 and Proposition 3.4](https://math.stanford.edu/~conrad/JLseminar/refs/LW.pdf#page=6) give the inducing space and the principal congruence invariants. At exponent three the upper character and conjugation by the edge swap determine the two extensions. The [calculation on the tree](../../research/arithmetic/HECKE_WATKINS_STRICT.md#the-compact-type-on-the-tree) identifies the detecting type directly. |
| Lemma 9.1, determinant | [Appendix A](watkins.pdf#page=126) proves (Pair) at the actual framed residue with fixed cyclotomic determinant. The quadratic cover passes that equality to the weighted sums with varying determinant. Count both signs before cancelling them. See [the audit](#why-the-old-multiplicity-input-is-dispensable) for the limit of the separate argument via Tung. |
| Sections 6 and 9, support | The two weights in (E) give the same spherical module modulo two. For the distinct component use (Cup) to obtain the inertia relation (In). At split residue the extended ideals give weights eight and six. At seven the cone length is even. When \(c=4\), a square first parameter on the other component kills its field trace if needed. The [geometric comparison](../../research/arithmetic/HECKE_WATKINS_STRICT.md#the-geometric-comparison) is conditional on a separate input. |
| Section 9, exponent eight | The odd valuation forces the common cone. Invariant entries recover the line using an unchanged generator with nonzero amplitude. A ramified self-twist gives even length at defect eight. At defect four it combines with an independent unramified twist to give divisibility by four. The [exact formula](../../research/arithmetic/HECKE_WATKINS_STRICT.md#the-common-cone-at-exponent-eight) under a stronger premise is unnecessary. |
| Sections 8 and 10, inertia | Use any lifts of the three reciprocity classes. In (A), \(C-I\) has even \(Y\)-coefficient at the vertex. Its \(2qE_{12}\) term evaluates to zero on common nilpotent triples. For (Q3) use the binary root axes, subtract a Kummer lift modulo four and apply the Hilbert pairing. Return to the conjugate slicing axes for the form. |
| Section 10, (Q2)–(Q7) | Check residue-field equality before halving the lengths. Use its characteristic polynomial to show that \(T/2\) is integral over \(P\). The argument allows \(T/2\) outside \(P\). Compute the differential in the common residue field. At distinct Frobenius roots, conjugation by \(1+\varepsilon B/x\) fixes all four rows after reduction. |
| Lemma 6.1, simple modules | The group algebra in (CH) acts on the right-module side through the opposite ring. Inertia fixes a vector on each simple of the unramified disks and hence acts trivially. The spherical module contains the two roots together, including the double root. The [stronger calculation of the inertia ideal](../../research/arithmetic/HECKE_WATKINS_TAME_TWO.md#from-the-compact-modules-to-trace-disks) is independent of the support test. |
| Section 11, support | Use the inverse cyclotomic determinant for propagation. The centre is trivial on completed forms and the block determinant is cyclotomic. [FM pp. 27–28](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=27) use [PT Theorem 1.2, (1)](https://arxiv.org/pdf/2104.08948v2#page=3). Restrict this integral map to the summand in (CH). Take coinvariants before passing to a geometric fibre in (Sph). |
| Sections 9, 11–13, local parameters | [BLGGT, Theorem 2.1.1(2), (4)](https://arxiv.org/pdf/1010.2561v4#page=33) gives full compatibility away from the coefficient prime and at Iwahori level. [Corollary 1.2](https://arxiv.org/pdf/1105.2242v1#page=6) gives the underlying Weil representation at two. Use [Emerton, §§1.3, 2.1–2.3 and 2.5](https://www.intlpress.com/site/pub/files/_fulltext/journals/pamq/2006/0002/0002/PAMQ-2006-0002-0002-a001.pdf). Dualizing interchanges the arithmetic quotient with the geometric monodromy kernel. Normalized induction multiplies each Weil character by \(|\cdot|^{1/2}\). With zero monodromy a pair differing by the norm would yield a determinant character, impossible by the first Fourier coefficient. This single test gives the special conductor and the finite-inertia adjoint vanishing. |
| Section 13, Néron lattice | [CNS, Proposition 6.2, Lemmas 6.8–9, (6.10.1) and Theorem 6.12(c)](https://ems.press/content/serial-article-files/42577) supply the resolution test and the regular cover. The trace cokernel is dual to the anti-invariants modulo differences. Restrict to the full fixed scheme of the involution, including nilpotents. The two fixed isogenies act as the identity there, so their sum vanishes on the cokernel. This works for each good odd prime. |

[Section 12.3](watkins.pdf#page=95) explains why these two inputs suffice. For semistable charts trivial Weil inertia gives an Iwahori vector, whether the local factor is spherical or special. On the retained additive charts inertia is nonscalar and the monodromy operator must vanish. This includes the comparison in [Section 9](watkins.pdf#page=53) between the three-adic and dyadic parameters of the same modular form. The resulting ramified character acts on the fixed Weil extension. No comparison of integral lattices at different primes is needed.

The [identification on pp. 52–53](watkins.pdf#page=52) starts with the multiplicity-one test in [Emerton–Gee, Theorem 8.2.1](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=214). For a primitive supercuspidal of exponent \(2m\) or \(2m-1\), compare compact inductions with fixed central character. Exchanging two vertices gives equal dimensions, strictly less than \(2^m\). A higher upper translation character would already have at least \(2^m\) conjugates. This leaves just the base vertex or the three incident edges. Undo the primitive twist only after this comparison. The proof supplies the case of [Paškūnas, Theorem 1.3](https://arxiv.org/pdf/math/0306124v1#page=3) needed here.

The [integral action on pp. 68–69](watkins.pdf#page=68) starts with the [level-eight test](watkins.pdf#page=66). Write \(\alpha,\beta\) for the Weil characters after twisting by \(\varepsilon\) at weight \(2j+2\). The smooth factor has unnormalised inducing pair \((\alpha,\beta|\cdot|^{-1})\). The algebraic factor contributes \(a^{-j}d^j\) on the diagonal. Thus the continuous pair in the ordinary case is \((\delta_2,\delta_1\varepsilon^{-1})\) for \(\delta_1=\beta x^{j+1},\ \delta_2=\alpha x^{-j}\). Interpolation on each disk bounds coefficients by the same constant. [PT Proposition 6.9](https://arxiv.org/pdf/2104.08948v2#page=28) restores the missing cyclotomic factor.

For interior slopes the same polynomial sections have the universal completion of [Colmez–Dospinescu–Paškūnas, Theorem 3.23(a)](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf#page=25). Use [Berger’s exact functor](https://numdam.org/item/AST_2008__319__13_0.pdf#page=12) on the filtered line and its quotient **before** testing admissibility. A line of jump \(h\) gives the basis \(t^{-h}e\). At (Eight) the inertia characters differ. At (Sat) the repeated-root case is exceptional in CDP’s terminology and is included in Theorem 3.23(a). This derives the needed one-place comparison of FM pp. 27–28.

To test \(y\) modulo \(2^n\), approximate \(2^r y\) modulo \(2^{n+r}\) by integral images of the classical lattices. The span of that class is a quotient in the specified block. Multiplication by \(2^r\) embeds the smaller quotient, so naturality gives equality of the two trace actions. This avoids an assumption that classical lattices generate the integral forms. The [product calculation](../../research/arithmetic/HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action) uses the one-place compact equivalence [before PT Corollary 6.7](https://arxiv.org/pdf/2104.08948v2#page=26) successively. PT (20) applies only after inverting two. This distinction also matters for the two scalar simple objects in Lemma 11.3.

Compare [Unrestricted pro-modularity at the prime two, Lemmas 3.3–3.6](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Unrestricted-pro-modularity-at-the-prime-two-October-6-2026/two-adic-promodularity.pdf). [Lemma 11.3](../../research/arithmetic/HECKE_WATKINS_TAME_TWO.md#a-single-compact-open-test) lets each dyadic parameter vary independently. At a closed scalar factor the subgroup upper triangular modulo two detects both simple objects. For Steinberg use the indicator of the fibre above infinity modulo constants. On the omitted character quotient each element of the augmentation ideal of the square-class algebra squares to zero. This gives \(s_v^2\in DeD\). Away from the closed scalar point the full compact group suffices by (K). The proof works with nilpotents in the restricted Hecke algebra.

The converse in the signed disk calculation now follows from density. Use a single elliptic germ for each residual semisimplification and sign to produce infinitely many traces. Apply the equations for the type at the reduction of the disk representation itself. The lattices can differ. This removes the use of Paškūnas–Tung Corollaries 6.7 and 6.10 in the signed disk argument.

[Both divisions in one trace](watkins.pdf#page=61) uses the finite duality calculation of Section 9 twice. At the vertical generic points the parameters separate both residue fields. The determinant \(J\) of the four rows belongs to \(2P_*\). Multiplication by \(J(a+xb)\) on \(P_*\oplus xP_*\) has two identical diagonal blocks, both multiplication by \(Ja\). The quarter-trace is therefore integral at \((2)\). After inverting two the regular form defines the same functional by duality, including at horizontal ramification. Intersect the two value rings to obtain (Q6). The \(t_i\) play no role in evaluating on the saturated tangent. The unramified sign in (Q8) then gives one further division.

In (Q7) the trace of \(BC\) detects every nonzero scalar reduction. At the cone, scaling the amplitudes and specializing a monic equation at the origin force the half-trace residue to lie in \(k\). The argument requires no comparison with its value at the elliptic point. At distinct roots the conjugation moves normalized Frobenius whenever \(\bar B\ne I\). Otherwise the \(B_{12}/x\) row already vanishes. Section 6 supplies the exponent-three calculation and Lemma 9.1 supplies the cycle comparison.

Lemma 11.1 uses [Lemma 11.4](watkins.pdf#page=78), which includes the special-fibre case of [FM Theorem 5.1](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=32) at each crossing. The family theorem 7.1 requires a characteristic-zero point. The [weight-two seed](watkins.pdf#page=68) uses the dual Tate module of the curve itself. Over every totally real field its endomorphisms are integral scalars, even for CM. [Faltings, Sätze 3–4](https://doi.org/10.1007/BF01388432) give absolute irreducibility there. The direct proof needs no separate characteristic-zero target. We keep 11 in the allowed set to have an odd Frobenius available.

The [integral trace calculation](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#integral-trace-identities) on [pp. 64–65](watkins.pdf#page=64) starts with the cross coefficient of a quadratic determinant. It applies even when restriction makes the closed residual representation scalar. Compare [Chenevier, Lemma 1.9](https://arxiv.org/pdf/0809.0415v2#page=11) and [Theorem 2.22(i)](https://arxiv.org/pdf/0809.0415v2#page=34). Use the trace to split scalars only once a unit trace is available.

[The trace chart](watkins.pdf#page=64) and [the dimension count](watkins.pdf#page=72) give the needed cases of [FM Proposition 3.1 and Lemma 3.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=10). In characteristic two with determinant one the residual kernel acts modulo the maximal ideal through a group of exponent two. Applying the same argument over the dual numbers controls all tangent traces. The [proof for both global images](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#trace-charts-in-characteristic-two) counts dimensions in the completed local ring.

At a crossing check absolute irreducibility **before** forgetting the frame. Two eigenlines of a three-cycle lift and one off-diagonal entry suffice to reconstruct the matrices from the traces. Each mark costs at most one more parameter. Degrees over squares then give the loss \(3+m\). The \(u\) odd Frobenius equations cut the closed trace image, leaving dimension at least \(2d-2m-1-u>d\). Applying Lemma 11.4 to this image requires no lift of the resulting curve with prescribed lines.

The [curve selection argument](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#finiteness-and-generic-comparison) treats both transitive images. Lifts of three-cycles preserve both lines of a virtually solvable irreducible image with varying trace. The trace on the subgroup they generate is controlled by one character. Because the fields are abelian two-extensions, Dirichlet's unit theorem and Eisenstein suffice for the logarithmic rank. Prescribing one odd Frobenius trace removes the cyclotomic direction. The remaining exceptional locus has dimension at most the field degree. A direct inertia argument checks every required finite local image. This proves the needed version of FM Lemmas 3.8–9 within the article. The localized propagation theorem itself remains an input.

For \(S_3\) one totally real cyclic field suffices before propagation. For \(C_3\), [Lemma 11.2](../../research/arithmetic/HECKE_WATKINS_CYCLIC.md#fields-for-the-strict-selmer-bound) proves the needed specialization of (26) in FM Proposition 6.1. The character ratios are conjugate over \(\mathbf F_4\). Reciprocal pairings first remove the rational classes and then leave at most one dimension when we free a dyadic place. One prime inert in an auxiliary quadratic field removes that dimension. The two layers allow precisely the same rational odd set. Every required odd place upstairs lies over a seed cut. At the distinguished dyadic place the seed needs one invariant line. Vanishing of one generator trace and three commutator traces suffices, including when that generator acts trivially.

The [tree argument](../../research/arithmetic/HECKE_WATKINS_TAME_TWO.md#the-size-of-a-hecke-component) proves the Hecke dimension bound of FM Proposition 4.4 for our blocks. It uses the free action on the definite lattice and (Prod). At \(a=1\) the sum of coefficients gives the trivial quotient, so Steinberg is the kernel. After killing the root and its neighbours, the adjacency relations on one branch express every earlier level in terms of the last two. The component operator is divided by a power of the uniformizer before reduction to get an image inside the free ambient module. This argument also checks the dimension used in FM (17) before framing.

Section 11 derives the component argument directly. Write \(d\) for the field degree, \(m\) for the number of auxiliary dyadic lines and \(u\) for the number of allowed odd places. The local upper triangular deformation problem has six tangent coordinates, at most two obstruction equations and one moving line. This gives five per mark, including the unreduced diagonal equations. A place over 11 outside the local conditions makes the restriction on \(H^2\) surjective by Poitou–Tate. Reusing the global count from Section 2 gives at least \(2d-m+3\) more variables than equations. [Connectedness](https://stacks.math.columbia.edu/tag/0ECR) gives successive intersections of dimension at least \(2d-m+2\). Forgetting the frame, forgetting the lines and cutting the odd traces leave dimension at least \(2d-2m-1-u>d\). This is where the proof finds the next supported curve. At distinct residual characters, scaling an extension cocycle and varying the complementary lines joins both orientations through one split point. The proof uses the strategy of FM §7 and avoids invoking its Lemmas 7.3–7.5.

### How support crosses components

[Lemma 11.4](watkins.pdf#page=78) proves the propagation rule used on p. 71. It constructs the auxiliary primes, derives the integral operator assertions at trivial centre and counts lengths directly. At the crossings the loci lie in characteristic two. For irreducible restriction at two [Section 12.2](watkins.pdf#page=89) applies the same lemma to the trace image of a mixed-characteristic component.

| Input | Where the proof needs it |
|---|---|
| [BLGGT, Lemma 2.2.2](https://arxiv.org/pdf/1010.2561v4#page=35) and [Badulescu–Renard, Theorem 18.1(a)](https://arxiv.org/pdf/0905.4143v1#page=44) | Apply solvable base change to the polarized Galois representation only after proving absolute irreducibility over the new field. Transfer at infinity in both directions. |
| [Böckle–Iyengar–Paškūnas, Theorems 1.1 and 1.5](https://arxiv.org/pdf/2110.01638v2#page=3) and [Tabaâ, Theorem 3.3](https://arxiv.org/pdf/2002.02727v2#page=4) | Each framed fixed-determinant dyadic ring has normal special fibre of dimension six. Form the special-fibre product over the finite field before completing at the graph. The real places contribute two dimensions each. |
| [Milne, Arithmetic Duality Theorems I.4.10](https://www.jmilne.org/math/Books/ADTnot.pdf#page=65) | The endomorphism lattice modulo each power of the curve parameter is self-dual. The global image is its own annihilator, including the real local terms. |
| [Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173), [class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=188) and [the unit rank](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=92) | Choose primes with a prescribed splitting condition and nonzero trace. In the ordinary ray class group kill the dyadic prime classes. |
| [The definite lattice and (Eight)](watkins.pdf#page=66), [BLGGT, Corollary 1.2](https://arxiv.org/pdf/1105.2242v1#page=6) and (Prod) | The two level-eight coset sums multiply to two on the twisted character space. Distinct unit characters force zero monodromy. Semisimplified compatibility at two suffices even at weight two. |
| [Barnet-Lamb, Gee, Geraghty and Taylor, Theorem 2.1.1(2)](https://arxiv.org/pdf/1010.2561v4#page=33) and [Henniart, §A.1.2](https://www.imo.universite-paris-saclay.fr/~christophe.breuil/PUBLICATIONS/multiplicite.pdf#page=74) | The regular Hilbert cusp forms have trivial centre. Away from two use the inverse half-power of the determinant absolute value in normalized local Langlands. Geometric Frobenius has determinant the norm \(q\). |

The [definite lattice](../../research/arithmetic/HECKE_WATKINS_TAME_TWO.md#from-classical-vectors-to-the-integral-action) and [transfer at the curve](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#transfer-at-a-supported-curve) supply the parts of FM Proposition 4.1 and Lemma 4.6 used directly here. The discussion of [Jacquet–Langlands, Theorem 16.1](https://publications.ias.edu/sites/default/files/automorphic-forms-on-gl2_rpl_9.pdf#page=268) is a formal sketch. Badulescu–Renard give the image statement required in both directions. On [p. 79](watkins.pdf#page=79) take four matrices spanning after restriction at the generic point of the curve. Their trace pairing has nonzero determinant there. Multiply each pulled-back equation by this determinant to test it on all classical packets, then cancel on the curve alone.

[One field](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#one-field-for-the-whole-locus) controls inertia simultaneously for the source and the supplying Hecke family. The argument on [pp. 78–79](watkins.pdf#page=78) derives the part of [FM Lemma 3.9](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=17) needed here. Frobenius bounds both characteristic roots and [weak approximation](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=116) after adjoining prime-order roots of unity supplies the local cyclic steps.

[Completion at the trace curve](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#completion-at-the-trace-curve) proves the curve case of [FM Lemma 3.4](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=13) on [pp. 79–80](watkins.pdf#page=79). In (G), carry the same parameter into every local ring, even when the local representation is constant. Use the actual residual matrices of one lattice. In the Laurent topology a compact set of lifted entries fits into a single finite order. Absolute irreducibility on the curve then allows a projector to be lifted and gives the matrix units. The common scalar removes one of the \(4s\) frame parameters.

The [auxiliary-prime calculation](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#choosing-the-auxiliary-primes) adapts [FM Lemmas 5.2–3](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=33). On [pp. 80–81](watkins.pdf#page=80), evaluating the first derivative of the trace leaves just the two scalar characters of \(-1\) and \(2\). The real correction of \(-4\) per place cancels the dyadic \(+4\). With \(h\) auxiliary places this gives **exactly \(2h+1\) relative generators**. The lifts of old generators are fixed in the old ring. Every remaining generator maps to zero there.

The tower that detects these classes also supplies [the twists on p. 85](watkins.pdf#page=85). Requiring the primes to split in \(F(\mu_{2^{n+1}},2^{1/2^n})\) kills both \(-1\) and \(2\) in the cyclic residue quotients of order \(2^n\). This leaves at most \(2d-2\) relations and hence \(b=h-2d+2\) independent twists of the same order as the diamonds.

The argument on [pp. 81–83](watkins.pdf#page=81) derives the case of [FM Proposition 3.10(1)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=19) used here. Starting with the [real and dyadic base](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#the-real-and-dyadic-base), each [raw tame factor](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#the-raw-tame-ring) preserves integrality and adds four dimensions. Equation (Min) presents the three Frobenius coordinates as multiples of a common parameter. The remaining monic quadratic embeds by separating the two exponents. Thus the norm estimate applies directly to the whole type-\(i\) ring. Its special fibre can still contain nilpotents, as the equations in [Shotton, Proposition 0.9](https://www.maths.dur.ac.uk/users/jack.g.shotton/papers/2-adic.pdf#page=5) also indicate.

The [diamond calculation](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#diamond-operators-at-auxiliary-level) proves the parts of [FM Lemma 4.5(1)–(2)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=30) used in [(15)–(18)](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf#page=37) for this determinant. On [pp. 83–84](watkins.pdf#page=83) the upper unipotent average detects the ratio character and its inverse. On the old and Iwahori spaces the two composites \(B\) satisfy
\[
  B(B-2(q+1))=T(\phi)^2-(q+1)^2 .
\]
At the selected characteristic-two curve the right side is a unit. The degeneracies therefore identify two copies with their original trace action and hence the old framed action. The index \(q+1\) itself is even.

For flatness on [pp. 84–85](watkins.pdf#page=84), enlarge \(O\) to contain \(i\) **before** completing at the graph. The coefficient extension then preserves the uniformizer. This is what makes the closed fibre of \(O[\Delta]\to\mathcal L[\Delta]\) a field. Reduction from type \(i\) to type \(1\) uses the orbit description on the integral lattice.

The [length lemma](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#propagation-at-finite-level) makes the quantifiers explicit. For each desired depth \(q\), choose the auxiliary level large enough that the first \(q\) layers are polynomial. The old module has dimension at least \(2d+4s-1\), where \(s=2d+u\). Counting the layers adds \(1+h+b\), giving the ambient exponent \(e=8d+4u+2h+2\). Missing support on the old quotient would give an upper bound of order \(q^{e-1}\), uniform even as the annihilator changes with the level.

### Why support reaches characteristic zero

The [mixed-characteristic argument](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#from-the-special-fibre-to-mixed-characteristic) treats horizontal loci too. For the trivial centre used here, [pp. 86–88](watkins.pdf#page=86) prove this within Lemma 11.4. The linked general proposition keeps additional hypotheses on level transfer, tame models and sign intertwiners. The main extra check is uniform division by \(\pi^t\) for fixed \(t\). On polynomial layers multiplication shifts the degree by \(t\). The truncated cokernel has a fixed filtration by sums of the old module, so one can recover any chosen depth after division.

Three details matter for review. In the type-one model the uniformizer generates the maximal ideal at the special generic point **on each reduced horizontal component**. This follows on the incidence where the ramified image lines are unique. The raw special fibre can have nilpotents. At the old level the sign intertwiners are applied before quotienting by the old ideal. Finally the product of the sign ideals kills the module even when the signs coincide modulo two.

### Where each classical form comes from

[Section 12.2](watkins.pdf#page=89) adapts FM §§7–8. The argument no longer invokes its Theorem 1.1. The proof uses the following cases, recorded in [the coefficient-point lemma](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#modularity-at-the-coefficient-points).

| Point | What to check |
| --- | --- |
| Induced from a quadratic field | Use arithmetic Frobenius and the principal ray relation. [Hecke–Shimura](https://arxiv.org/pdf/math/0511228v5#page=3) gives the weight-two form and the weight-three form from the square of the same ideal character. Compare Kato (13.13.1) at geometric Frobenius before taking the dual in the adjoint. |
| Absolutely irreducible at two, outside the induced case | Apply Lemma 11.4 to the component through the point. In (Prod) take a simple **quotient** on compact modules. A lattice map containing a fixed multiple of its target lets a nonzero tensor of smooth vectors give a nonzero eigenfunction. |
| Nonsplit extension at two, outside the induced case | Use the same component and compact quotient as at irreducible points. The wrong inducing order would give an invariant complementary eigenline by [(Line)](watkins.pdf#page=92). This covers the noncrystalline multiplicative points. |
| Direct sum at two, outside the induced case | Both lines pass (Line) at the point. Apply it on a [truncated curve](watkins.pdf#page=94) to force a simultaneous smooth quotient. This replaces the appeal to an ordinary modularity theorem. |

### How to check the subline

The [subline argument](../../research/arithmetic/HECKE_WATKINS_ADDITIVE.md#modularity-at-the-coefficient-points) starts with one lower disk in the second induction in [PT Corollary 6.10](https://arxiv.org/pdf/2104.08948v2#page=29). On [p. 91](watkins.pdf#page=91) correct the sum on each fine orbit by changing just one value. The size of the correction tends to zero because the ratio of orbit lengths is a growing power of two. Apply the integral projection to the unit part of \(U\) after this correction.

On [p. 92](watkins.pdf#page=92) a unit eigenvalue \(u\) gives the **second** character of the lower Borel the value \(u/2\). This slope makes the corresponding Weil line admissible in (Order). On the untwisted global parameter this gives the subcharacter on inertia. The four terms after (Line) preserve the integral lattice, so the trace identity passes to the limit even though the character varies. At a nonsplit point this excludes the unwanted order immediately.

### Which character survives?

For upper induction of \((\psi_1,\psi_2\varepsilon^{-1})\), the proof of [PT Proposition 6.9 on p. 28](https://arxiv.org/pdf/2104.08948v2#page=28) prints \(\psi_2\) for the modified functor. The residue-field formula in [Colmez, Theorem 0.10(iii)](https://webusers.imj-prg.fr/~pierre.colmez/kirilov.pdf#page=13) gives this value **before** the dual and cyclotomic twist of [PT §§4.4–5](https://arxiv.org/pdf/2104.08948v2#page=18). Those operations give \(\psi_1\) on the compact dual. The proposition's central trace is symmetric, so the trace alone cannot detect this difference.

[(Dual) on pp. 27–28](watkins.pdf#page=27) derives the order directly over truncated coefficient rings. Check how the affine action scales measures, why a power of translation minus one places them in Colmez’s module, and why the injection after localization is onto by length. The two duals cancel. This fixes both the ordinary Frobenius action \(t^{-1}\) and the identification used in (Arrows).

### A depth that sees both lines

At a split point use [pp. 92–95](watkins.pdf#page=92). Choose a Hecke curve with irreducible generic restriction at each dyadic place. Put the smooth character first. Let \(i,j\) be the least orders of the upper and lower entries in an inertia eigenbasis. Modulo \(u^{i+j}\) each direction survives and all cross-products vanish. Thus the diagonal entries are characters although neither eigenline is invariant.

A primitive row of an upper arrow would give the lower diagonal character \(\delta\) as quotient. By (Dual) this comes from induction of \((\delta,\delta^{-1})\). Its disk vector has diagonal unit eigenvalue \(\delta(\tau)^{-1}\), which is the **first** root of \(r_D(\tau)\). Consequently (Line) forces every lower entry to vanish, a contradiction. Projection to the simultaneous first sign now gives the required quotient.

For independent review check generation by the noncharacter idempotent using [strong approximation](https://jvoight.github.io/quat-book.pdf#page=493), the compatibility with the dual of the coefficient ring in (Dual), and preservation of the scalar annihilator through (Prod).

For principal series the formula \(\max(0,j+1-c(\alpha)-c(\beta))\) in Section 9 gives both Hom counts. Run the finite check with

~~~sh
python3 verification/types.py
~~~

The same script checks the two Hilbert functions in Section 9 through degree ten. It row reduces the monomial multiples of the two quadrics over \(\mathbf F_2\) and separately enumerates products of the nine cone generators. The fourth and third differences are four and six. The free quadratic extension doubles the first number. The proof of the weights and the support argument are in [§9](watkins.pdf#page=50).

For the Hom counts it computes signs on projective lines by the generator action, for both primitive quadratic characters modulo 8 and \(3\le j\le12\). The two counts are \(j-2\) and \(\max(0,j-4)\). This tests the diagonal convention at finite levels. The proof for all levels is the double-coset argument in the article.

For Section 11 the script builds one branch of the tree over \(\mathbf F_4\) with all four eigenvalues and depths \(2,\ldots,10\). It imposes the interior adjacency relations, checks generation by the last two levels and verifies the kernel bound at 216 choices of depth, eigenvalue and translation. These are finite quotients with the root and first neighbours killed.

## Squarefree conductor with rational two-torsion

Theorem 14.2 uses a different argument from the transitive case. Let \(u\) be the dimension of the two-Selmer group less the dimension of the rational two-torsion, and let \(n=\omega(N)\). Then
\[
  u\le n-1,\qquad v_2(m_E)\ge\max\{n-2,u\}.
\]
This adapts [Tang §§2–4](https://hexagonmath.org/pdf/2611.00285v1) to include the case \(u>0\) in rank zero. Compare [the component and fixed point arguments](../../research/arithmetic/HECKE_WATKINS_SEMISTABLE.md#rational-two-torsion). The proof uses the integral lifting argument in §14.1 and the ordinary and Igusa charts of Katz–Mazur. It does not invoke Tang's squarefree rank theorem.

The [checker](verification/squarefree.py) takes minimal models from [484 selected records](verification/squarefree.csv) for the short offline replay. To regenerate the [full table](verification/squarefree.tex) use the same nine pinned Cremona files as in the main population test.

~~~sh
python3 -B verification/squarefree.py
python3 -B verification/squarefree.py --ecdata CACHE --jobs 4
~~~

Both modes repeat the descents. The full command also checks the selection, full table and all input fields of the 484 records. The CSV gives LMFDB labels from the pinned data, coefficients, torsion order, rank and degree followed by the rational two-torsion dimension, \(u,n,v_2(m_E)\). These rows are separate from the direct API sample.

Among 29,338 curves, 2,014 have \(u\) above rank. The 484 with \(u=n-1\) above rank consist of 415 in rank zero and 69 of positive rank. All 29,338 pass both inequalities, with 91 equalities in the degree bound. Every rational point of order two is tested for (Sq) when \(u=n-1\), giving 1,602 tests. For (Sq) the side unramified at two is the original curve's side precisely for a formal kernel. A bad odd prime is allowed on the original curve's side precisely when the chosen point reduces to the node. The four-torsion check exhausts the 96 invertible anticommuting pairs with first square \(-I\) modulo four.

## Rational two-torsion at nonsquarefree level

[Section 14.5](watkins.pdf#page=109) counts the available square classes and the size of the sign kernel before imposing (AtZero). The real sign restricts the twists to positive discriminants. A real self-twist would give a nonzero anti-invariant real endomorphism. The sum of the forms gains one factor of two per dimension of the twist space. At a single odd additive prime, (AtZero) kills the remaining translation. When every prime-power generator misses an odd additive prime, the component test already suffices.

[Section 14.6](watkins.pdf#page=112) needs the factorization through the sign quotient for the integral half-sum at good or multiplicative two. This applies whenever \(t(H)=0\). At additive two it divides a sum of maps before descent when an odd additive prime survives base change. Doubling accounts for the translation. The Manin comparison (Man) and the local norm factors in (N) hold independently of (AtZero).

[Section 14.7](watkins.pdf#page=114) treats the remaining Fricke translation. Its nonvanishing implies \(L(E,1)\ne0\), which gives even \(u(E)\) by parity and the Cassels–Tate pairing. A zero translation gives no converse. The case without odd additive primes allows an image of order eight, realized at level 24. With a single odd additive prime the marked line excludes real fixed points even for degrees two and three. If twisting preserves the level, (6) is a quadratic trace of maps, and (7) compares the conjugate points at one place. If the level drops, (8) uses the actual twist and (9) uses the differential to that twist. The incoming isogeny is the dual of the initial composite. Exact specialization of the entire order-four kernel precedes the integral equation (10) at levels 15 and 17.

~~~sh
python3 -B verification/nonsquarefree.py
python3 -B verification/nonsquarefree.py --live
python3 -B verification/nonsquarefree.py CACHE --jobs 4
~~~

The first command checks the eight linked examples from the [stored LMFDB query](verification/nonsquarefree.json), including each descent and both displayed numbers. The second also requests the same six fields from the API and checks the response. The last compares those records to ecdata and reproduces the entire table.

The [generator](verification/nonsquarefree.py) repeats the PARI descents from the same nine pinned ecdata files and compares the [eight rows](verification/nonsquarefree.tex) byte for byte. It enlarges the prime set in (Des) to all odd additive primes and checks both inequalities for the adjusted Selmer dimension. It also checks the nonsingularity of the rational two-torsion at \(v_2(N)=2\). The example in each row minimizes \(v_2(m_E)-u\) among cases with \(u\) above rank, then orders by conductor and LMFDB label.

All 71,310 satisfy \(u\le v_2(m_E)\), with 25 equalities. This includes 30,288 of recorded rank zero with fewer than two odd additive primes. The check of \(v_2(m_E)\ge m\) for the 22,810 models with \(f\ge3,\ a=0\) fails only at 24.a4, where \(m=1\) counts the odd multiplicative primes. This is a negative control for a stronger auxiliary estimate. The eight table examples are included in the 725 stored API comparisons. These computations test neither central vanishing nor cusp translations.

## The six elliptic starting points

The [Section 6 table](verification/disks.tex) gives a curve and its twist by 5 in each block. It includes 92.a1 from the opening pair. The [checker](verification/disks.py) uses the [twelve direct LMFDB records](verification/disks.json), tests the cubic by reduction or its Newton polygon and discriminant, and runs PARI/GP on both curves. Local root numbers change sign in the three exponent-three pairs and agree in the three exponent-two pairs. They provide a numerical check on the convention. The proof uses the unramified twist and the classification in Section 5.

~~~sh
python3 -B verification/disks.py
~~~

This command works offline. Add `--live` to repeat the twelve-label query, or `--ecdata CACHE` to check the union of 725 labels against the nine pinned input files. The latter downloads missing files.

## The ramified self-twist and the scalar tangent

[Sections 9–10](watkins.pdf#page=53) determine the ramified character fixing each Weil extension from the four lines of \(E[3]\). In [Serre's resolvent](https://wstein.org/sage_summer/bsd_comp/Serre-properties_galoisiennes_des_points_dordre_fini_des_courbes_elliptiques.pdf#page=48), exchanging the two pairs gives one character. Multiply it by the permutation sign to obtain the self-twist. This [direct calculation](../../research/arithmetic/HECKE_WATKINS_QUATERNIONIC.md#finding-the-ramified-self-twist) replaces the use of an inducing field in this step. The general type table in Section 5 still uses Dembélé–Freitas–Voight.

The [new counts](verification/selftwist.tex) use the same 3,796 global \(S_3\) curves with inertia of order eight as the wild table below conductor 30,000. Reproduce them with the population CSV generated in the population test below by running

~~~sh
python3 -B verification/quaternion.py --rows CACHE/curves.csv
~~~

| Exponent at 2 | Class −1 | Class −5 | Total |
|---:|---:|---:|---:|
| 5 | 1,246 | 1,262 | 2,508 |
| 6 | 562 | 578 | 1,140 |
| 8 | 148 | 0 | 148 |

The calculation uses the discriminant and \(c_4\) alone. For split two-division the character is also the square class \(z\) of the derivative at the isolated root. The checker compares these two calculations. Class \(-5\) rules out a nonzero scalar direction in (Q3) on twelve curves. For the other twelve, one candidate line survives.

The [six rows in Section 15](verification/quaternion.tex) use [24 direct records](verification/quaternion.json). The [checker](verification/quaternion.py) repeats the local classification and descent, then certifies three dyadic root disks for each curve. It checks the three derivative classes against (L) and computes the two values on Frobenius. As a second test it computes all 64 Hilbert symbols by primitive solutions of \(ax^2+by^2=z^2\) modulo 32. It verifies (Cup) and enumerates the nonzero binary characters orthogonal to the two close classes and vanishing on \(B\). On twelve curves they differ, forcing four plane directions. On the other twelve the calculation gives a candidate line only. The table selects the least degree in each row, breaking ties by label.

~~~sh
python3 -B verification/quaternion.py
~~~

Add `--live` to repeat the query. To check that this includes every such curve in the range, run the population calculation below with `--rows CACHE/curves.csv` and pass the same option to this checker. The 24 examples test an arithmetic consequence of the proof. They do not determine the full saturated tangent space.

## The last auxiliary prime in Section 11

For [1849.c1](https://www.lmfdb.org/EllipticCurve/Q/1849/c/1) the remaining dimension is one with the chosen local conditions. The [checker](verification/fields.py) starts from the [stored record](verification/fields.json). It also reads [11.a3](verification/differences.json) and checks the auxiliary discriminant, \(c_4\) and irreducibility modulo three. For 1849.c1 it verifies the cubic identities, Hensel precision, [six dyadic square classes](verification/fields.tex), signs over the inert prime 274817, and degree and place counts. The argument for the dimension uses reciprocity and the Kummer class in the article. The finite calculation tests its explicit arithmetic.

~~~sh
python3 -B verification/fields.py
~~~

Add `--live` to repeat the single-label query. The default compares the table offline. The Section 6 checker with `--ecdata CACHE` includes this record in the union.

## Reproduce the tables in Section 15

Run from this directory. The tested versions are Python 3.12.3 with the standard library and PARI/GP 2.15.4 with `gp` on PATH. The short replay is offline. It recomputes the [extrapolation table](verification/boundary.tex), [list of 456 curves](verification/extrapolation.csv) and [39 examples](verification/examples.csv) from the six stored input fields. It repeats descents and numerical degree checks, tests all nine illustrated twist pairs and reproduces the [120 differences](verification/differences.csv) between numerical quotients and recorded degrees. It also recomputes the [58 cases](verification/branches.json) in which the quadratic resolvent forces the use of both fixed branches.

~~~sh
python3 verification/verify.py "$(mktemp -d)" --sample
~~~

Of the 456 curves, 428 still fail the extrapolation if the rank replaces the Selmer dimension. The other 28 have rank zero and Selmer dimension two. Every rank-one example in this table attains the proposed refined bound.

| Global image | Rank | Selmer dimension | Curves | Refined equalities | Example |
|---|---:|---:|---:|---:|---|
| \(S_3\) | 0 | 2 | 28 | 23 | [4396.c1](https://www.lmfdb.org/EllipticCurve/Q/4396/c/1) |
| \(S_3\) | 1 | 1 | 288 | 288 | [92.a1](https://www.lmfdb.org/EllipticCurve/Q/92/a/1) |
| \(S_3\) | 2 | 2 | 124 | 98 | [916.a1](https://www.lmfdb.org/EllipticCurve/Q/916/a/1) |
| \(S_3\) | 3 | 3 | 1 | 1 | [26284.a1](https://www.lmfdb.org/EllipticCurve/Q/26284/a/1) |
| \(C_3\) | 1 | 1 | 15 | 15 | [196.a1](https://www.lmfdb.org/EllipticCurve/Q/196/a/1) |

To check completeness and reproduce the whole comparison, run the population test. The first run downloads nine pinned text files from [Cremona's ecdata](https://github.com/JohnCremona/ecdata/tree/6fedd3ab463a70e52061ebc0b04832ad19fd2e01), the source of the bulk curve data. Use a fresh cache to repeat the descents.

```sh
cache=$(mktemp -d)
python3 verification/verify.py "$cache" --jobs 4 --rows "$cache/curves.csv"
```

The first three blocks contain 199,530 curves with \(N<30{,}000\), counting all members of each isogeny class. The program validates SHA-256 digests and joins `allcurves`, `alldegphi` and `alllabels` on Cremona conductor, class and index. It checks key uniqueness, repeated coefficients and LMFDB labels. The GP worker receives only the five coefficients. It checks conductor and torsion order on the whole population and runs `ellrank` on the 98,882 curves with odd torsion order. The upper rank bound plus the reported dimension of the pairing contribution gives \(s\) here. The tabulated rank must be inside the reported interval. Python independently factors the conductors, checks Allen's conditions, reconstructs the odd and dyadic corrections from residue-field powers and nodal tangents, and verifies the local two-division images at additive two by integer root subdivision. See Section 15 for the scalar-depth and defect tests.

| Test | Curves | Equalities | Violations |
|---|---:|---:|---:|
| Adjusted Selmer dimension, all curves | 199,530 | 490 | 0 |
| Adjusted Selmer dimension, squarefree with rational two-torsion | 29,338 | 81 | 0 |
| Adjusted Selmer dimension, nonsquarefree with rational two-torsion | 71,310 | 25 | 0 |
| Rank lower bound, all curves | 199,530 | 487 | 0 |
| Allen exponent, Allen hypotheses | 15,672 | 3,926 | 0 |
| Selmer dimension, transitive image | 98,882 | 384 | 0 |
| Refined bound, transitive image | 98,882 | 7,097 | 0 |
| Refined bound, transitive image outside Allen | 83,210 | 3,171 | 0 |
| Including the twist gain, transitive image | 98,882 | 8,205 | 0 |
| Including the twist gain, transitive image outside Allen | 83,210 | 4,279 | 0 |

For the adjusted bound combine the 384 transitive equalities from the population check with the 81 and 25 printed by the two rational two-torsion scripts. The squarefree table's own equality column compares against the stronger maximum in Theorem 14.2. The rank comparison in the first family of the original population table is retained for comparison.

On 200 of Allen's 15,672 curves the Selmer dimension exceeds rank. Of these, 42 attain Allen's exponent. Among the 83,210 curves outside Allen's hypotheses with transitive image the refined bound exceeds \(s\) on 72,608 and is attained on 2,787 of those. In this sample all 456 failures of the unrestricted extrapolation of Allen's exponent have \(v_2(N)=2\), defect three and shortfall one. The cases divide into 441 with global \(S_3\) and 15 with cyclic cubic image.

- [Family comparison](verification/families.tex) and [wild types](verification/wild.tex) are the first and third tables in Section 15.
- [Examples](verification/examples.csv) gives the 39 selected records including all examples in the family and wild tables. Selection favors positive rank, then smaller slack, conductor and label. The code includes additional labeled tests.
- [Extrapolation failures](verification/extrapolation.csv) gives all 456 labels, the recorded degree and both predicted exponents. Every entry lies outside Allen's hypotheses.
- [Selected records](verification/selected.json) and [extrapolation records](verification/extrapolation.json) give 492 distinct curves after checking the three overlaps. [Twist pairs](verification/pairs.json) adds 18 distinct curves. The [degree differences](verification/differences.json) contribute 120 records, overlapping at 11.a3. The twelve Section 6 models overlap at 88.a1, 92.a1 and 472.a1. The Section 11 example adds 1849.c1. The 24 split quaternionic curves add 20 more. The [fixed branch examples](verification/branches.json) add 58. The [eight nonsquarefree examples](verification/nonsquarefree.json) are disjoint from these 717. The six fields for all 725 distinct curves came directly from the [LMFDB API](https://www.lmfdb.org/api/ec_curvedata/). Each batch includes the exact query and timestamp. The Section 6 checker with `--ecdata` checks the union against the pinned source.
- Use `--live-batch 1` through `--live-batch 11` to repeat individual queries, in order of selected examples, six extrapolation batches, twist pairs, two batches of degree differences and the fixed branch examples. The optional `--live` runs them all, waiting 90 seconds between calls. A server challenge can interrupt a live refresh. The frozen replay needs no access to the API.
- The [GP worker](verification/curve.gp) computes local data and descents. The separate [PARI ellmoddegree](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellmoddegree) check compares numerical values of \(m/c^2\) with recorded degrees. On 509 of the first 510 curves the values agree. On [11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3) the quotient is \(1/5\) and the degree is 5.

For the additional numerical check on every curve, add `--degrees` to the full population command. This writes `tables/quotients.csv` with each degree, PARI quotient and their ratio. It requires a positive integral square for that ratio and an odd square for transitive image. It also checks the ratio of the two quotients directly against the predicted transfer factor in every twist pair. This longer run recomputes the quotients even when the descents are cached. Only this run checks completeness of the 120 differences. The full CSV digest is `f593a8b1ce79a86137bd9c0abf415cc9babc6eb69bce52f4ac2e72d73c100778`. The summary counts ratios of the recorded degree to the numerical quotient.

| Family | 1 | 4 | 9 | 16 | 25 |
|---|---:|---:|---:|---:|---:|
| All curves | 199,410 | 91 | 26 | 2 | 1 |
| Transitive | 98,857 | 0 | 24 | 0 | 1 |
| Allen | 15,663 | 0 | 9 | 0 | 0 |
| Transitive outside Allen | 83,194 | 0 | 15 | 0 | 1 |

All 14,902 transitive curves of defect 4, 8 or 24 gave ratio one. These numerical tests cannot certify the degrees. The [difference list](verification/differences.csv) gives each label, recorded degree, numerical quotient, ratio, global image and Allen indicator. In sample mode the optional row export covers the main 510 curves. The other 119 curves are included in the separate difference list.

### When a split prime is unavoidable

The full command also writes the prime choices of Section 13 to `tables/branches.csv` in the cache. Restrict to transitive curves with \(8\mid N\) and every odd prime divisor of \(N\) congruent to 1 modulo 4. For each curve take the first odd good prime \(q\) with \(a_q\) odd. Compare direct point counts with the root test on the two-division cubic at every prime tried. The last two columns restrict to defects \(4,8,24\), where the level stays the same.

| Global image and resolvent | No fixed lines | Two fixed lines | Same level, none | Same level, two |
|---|---:|---:|---:|---:|
| Cyclic cubic | 46 | 0 | 28 | 0 |
| Symmetric, \(\mathbf Q(i)\) | 0 | 58 | 0 | 24 |
| Symmetric, other | 2,341 | 370 | 1,278 | 213 |

The lines are in the \(q\)-torsion of a supersingular curve with the extra automorphism. For \(q=a^2+b^2\) the two eigenvalues are \(\pm a/b\) modulo \(q\). In the middle row the sign character cuts out \(\mathbf Q(i)\), so a three-cycle always gives two lines. For [5408.d1](https://www.lmfdb.org/EllipticCurve/Q/5408/d/1) the first such prime is 5. At level \(2^5\cdot13^2\), the roots of \(X^2+1\) modulo \(13^2\) are 70 and 99. These tests check the choice of prime and the action on lines. The trace and dualizing lattices require the written proof. The short replay writes just the 58 rows with resolvent \(\mathbf Q(i)\). In the full run the checker compares this set of labels and all six fields with the API batch. The full CSV digest is `242a0807ce08861cddee41aaf45313e3af9fd5382104180424780fc993a5ba4a`.

### A stronger bound for dyadic twists

Corollary 14.1 applies when twisting at two takes additive reduction to semistable reduction or defect three. Starting with \(s(E)+b-1\), add \(G-\kappa\). Here \(G\) is the valuation of the transfer factor \(P\) in Section 15, and \(\kappa\) is the number of extra Selmer dimensions that the proof may spend. It suffices to control certain coordinates of the local class. This keeps at least one further factor of two in every row.

The [twist calculation](verification/twist.gp) tries all three discriminants \(-4,8,-8\). The [twist table](verification/twists.tex) uses exact matching of the two minimal equations to the population. Python independently checks the twist class from \(c_4,c_6,\Delta\) of the two models and recovers \(a_2(F)\) by counting points modulo two. All 10,494 pairs satisfy the stronger inequality, with 1,108 new equalities including 31 with Selmer dimension larger than rank. The ratio \(P m_F/m_E\) equals 1 on 10,451 pairs, 9 on forty and 25 on three. For example [176.b3](https://www.lmfdb.org/EllipticCurve/Q/176/b/3) has degree 8, and its base 11.a3 has degree 5. Their degree valuations differ by \(v_2(40)=3\) as predicted. The two-operator calculation in Section 15.2 gives optimal degree 8 at 176, and the optimal degree at 11 is 1. Only the valuations transfer immediately to both specified curves.

The full run writes `tables/twists.csv` under the cache with the model labels, discriminant, base reduction, trace, minimal discriminant valuations, both degrees, transfer factor, square, rank, Selmer dimension, old bound, increment, loss, gain, new bound, valuation and slack. In each row of the printed table we minimize slack, then prefer higher rank, smaller conductor and earlier label. The CSV digest is `8403e290325a7f508720e1c457e3849f4b7ef07a3cb797f4444279dbcc91cce4`.

The population run compares all seven generated files byte for byte with this bundle. The SHA-256 of the full row list serialized by `json.dumps(rows, sort_keys=True)` is `bed622a7efc73f93f4e34685aecad63938d2c18788383dff57ff61c05a7ad745`. The finite checks supply no premise of the general argument.

### CSV fields

The first six fields are label, conductor, minimal Weierstrass coefficients, rank, torsion order and degree. The remaining fields in the examples and optional full CSV have the following meanings.

| Field | Meaning |
|---|---|
| `G` | 0 for rational two-torsion, 3 for cyclic cubic, 6 for symmetric |
| `allen` | 1 exactly on Allen's family |
| `n` | Conductor exponent at two |
| `g` | For transitive image and additive two, 1 split, 2 unramified quadratic, 4 ramified quadratic, 3 cyclic cubic, 6 symmetric. Zero elsewhere |
| `e` | Defect for potentially good rows, with 2 also used for a twist to multiplicative reduction. Zero outside the local classification |
| `s` | Binary Selmer dimension, or −1 when rational two-torsion is present in this main file. The rational two-torsion tests compute the separate column \(u\) |
| `w`, `v` | Number of prime divisors of the conductor and valuation of the modular degree at two |
| `b`, `extra_two` | Odd contribution and \(\delta_2\), set to zero for the rank-only row |
| `bound` | Refined lower bound for transitive image, rank otherwise |

## Build and verification

Run from this directory with TeX Live 2023 (Debian), including pxfonts and Raleway, and latexmk 4.83. The tables are included so the paper builds offline.

```sh
SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=watkins main.tex
sha256sum -c SHA256SUMS.txt
```

The [fifty-one Lean lemmas](lean/Watkins.lean) cover the square and rectangular determinant bounds, fixed-scheme restriction and the sum of two branches, the cone exponent, one step for (P), one for (K), five further inertia identities, the inertia decomposition in Section 8, two numerical implications and the resolvent and determinant parity in Section 9, nine calculations in Section 10, seventeen in Section 11, the four-torsion sign in Section 14, two projector identities and the two final counts given their numerical premises.

For (P) Lean proves the kernel vanishes given the adjugate relations and the norm of the commutator. For (K) it proves the existence of a common nonzero vector killed by every inertia difference given commutation and square-zero. In the stronger research calculation it checks the inertia identities and the vanishing of every triple product in the two-sided ideal given the generator and commutation hypotheses. The representation theory, identification of the spherical module and sharpness argument are outside those proofs.

In Section 9 the lemma pairResolvent verifies both polynomial identities in (Tw) from the coefficients of the paired quadratics. The proof of twistParity assumes the two invertible matrices anticommute. It does not construct the compact type.

The Section 8 identity uses the assumption \(D_{12}-qD_{21}\in(4,q)\). In Section 9 Lean deduces \(r=s=2\) from \(8r+6s=28\) and even \(s\) from \(2r+s=12\) for nonnegative integers. The geometry supplying these equations is a written proof. For (Q3) Lean checks the adjoint expansion modulo eight, the divided commutator entries and the coboundary calculation given a Kummer lift. For (Q4)–(Q5) it checks constancy in the amplitude degrees under scaling and the differential dependence from the two field identities and \(dH=0\). The integral extension and the geometric action on the cone remain written proofs.

For (Q6) `quarterTrace` proves the determinant and block trace calculation given the reduction map with kernel \((2)\), vanishing of the reduced determinant and a matrix action. Separability of the parameters and identification with the canonical module are proved in the paper.

For (Q7) the distinct-root test uses an upper triangular basis, and the three elliptic coordinate tests distinguish all conjugations modulo scalars under the stated unit hypotheses. Two further lemmas prove the projector identity and its exact denominator criterion from the integral maps, image, adjoint and primitivity hypotheses. They do not construct modular homology.

For Section 11 Lean checks \(G^tJG=(\det G)J\) and \((\det G)H^tJ=JG\) for the standard alternating form \(J\) and \(GH=1\). These identities hold over any commutative ring. The proof uses the Weil pairing to apply them to Tate modules. The other formal checks identify the fixed matrix classes modulo scalars in the eigenbasis and compute the exact condition on a moving complementary line. For the four trace equations Lean proves the commutator determinant identity after clearing the inverse and the two matrix tests in a diagonal or Jordan basis. Choosing the basis and passing from the three local generators to the whole pro-two image are written arguments. For depthDescent assume two linear operators already agree on a test submodule and the approximation with denominator \(2^r\) is available at each depth. Lean uses injectivity of multiplication by two to prove congruence on the whole lattice. The branch calculation bounds \(\dim\ker X^b\) by \(2b\) for any finite space generated modulo \(X\) by two vectors. The inequality check takes the cohomology, connectedness and dimension bounds as hypotheses.

The three Lean lemmas for the [crossing on p. 72](watkins.pdf#page=72) separate the matrix calculation from the use of completed rings.

* `traceFrame` assumes an eigenbasis for \(z\) and a nonzero entry in each off-diagonal list. Order the two eigenvectors so the diagonal entries of the change of basis are nonzero and scale them to one. In any field containing the traces and the two distinct eigenvalues, adjoining at most three elements now suffices to recover the matrices in the original basis.
* `squareDegree` starts with a basis of \(K'\) over its squares, viewed in \(L'\). Over \((L')^2\), adjoining \(x\) replaces a stable subspace \(V\) by \(V+xV\). Since \(x^2\) is a scalar, this space is stable under \(x\) and has at most twice the dimension.
* `crossingDimension` combines the two arguments with the marked slopes to prove \(\dim C\le\dim R'+3+m\). Its inputs include generation over the squares by matrix entries and marks, and the two degrees given by power series normalization. The written proof supplies these inputs and the absolute irreducibility needed for the nonzero entries.

For [Lemma 11.4](watkins.pdf#page=81), `traceDetection` starts from the product rule for the first-order change of the matrices. If the original matrices span the matrix algebra and the trace change is identically zero, Lean produces a single infinitesimal conjugation. Density, duality and prime selection are separate written steps.

On [p. 82](watkins.pdf#page=82) `tameMinors` checks the determinant and commutator in (Min), including the unit factors. On [p. 84](watkins.pdf#page=84) `edgeIsomorphism` proves both maps bijective from the two identities (Edge) and the unit condition. It allows arbitrary modules. The identification of the operators on classical packets and the flatness proof are written arguments.

The next calculation on [p. 84](watkins.pdf#page=84) uses `inertiaTraceIdeal`. Over a commutative ring, if the matrices \(B_j\) span the matrix algebra, the ideal generated by \(\operatorname{tr}(AB_j)\) equals the ideal of the entries of \(A\). At each auxiliary inertia element take \(A=r(\tau)-1\). This checks recovery of the unramified equations including nilpotents. The paper proves that four lifted matrices span.

For (Line) the lemma `lineTrace` expands the trace of the product with the two scalar differences over any commutative ring. The lemma `inertiaEigenspace` takes as input this trace identity against a spanning family, the conjugacy equations and two scalars whose difference is a unit. This allows the truncated rings in (Arrows). It proves stability of the first eigenspace in any finite dimension. In dimension two `truncatedLowerEntry` then proves vanishing of the lower left entry in the specified order. The analytic input and the identification of the order remain written arguments.

For Section 13 the two differences of parameters are assumed to form a regular sequence. Lean proves every anti-invariant vanishing on their common zero scheme is a difference. It then proves that two anti-invariants agreeing there add to a difference. The construction of the cover and the duality argument remain outside Lean.

For Section 14 Lean rules out determinant one for an operator anticommuting with the companion matrix of \(X^2+1\) modulo four. The existence of the basis and the geometric Galois action are inputs.

The proofs use Lean 4.34.1 and [mathlib revision d13f23b7](https://github.com/leanprover-community/mathlib4/tree/d13f23b723b8a846827a245b89c10fc7d3f11612). From a built checkout of that mathlib revision run `lake env lean /absolute/path/to/Watkins.lean`. With this repository's prebuilt arithmetic dependencies, the tested command from the paper directory is

```sh
pkgs=../../research/arithmetic/formal/square-full/.lake/packages
LEAN_PATH=$(printf '%s:' "$pkgs"/*/.lake/build/lib/lean) lean +leanprover/lean4:v4.34.1 lean/Watkins.lean
```

## Theorem obligations

This is the dependency inventory for Theorem 1.1 and Corollary 1.2 in the [current edition](watkins.pdf). The **Class** column records the outcome of an internal audit. An ID is a locator, not a status. Each row groups the individual steps named there with the hypotheses they use.

| Class | Meaning | Required groups |
| --- | --- | ---: |
| E | Established. The indicated statement and application were checked against the primary source. | 12 |
| P | Proved internally. The indicated inference is supplied in the article using the listed results. | 53 |
| C | Conditional. A needed result is still an assumption. | 0 |
| G | Gap. An inference is unsupported or invalid. | 0 |

The count is for the current route only. X1–X3 record two problems in an external argument and the resulting reservation about a stronger input, all bypassed. No independent review is implied. This is a proposed proof for external review. The change to a direct statement of Theorem 1.1 does not certify the underlying arguments.

**Why Theorem 1.1 is stated directly.** The previous statement grouped three parts of the proof into a general assumption. Sections 4–10 use E2–E4 and E8 for local deformation theory and correspondence and derive the requisite estimates in L1–L8 and B1–B7. In the table on [page 102](watkins.pdf#page=102), follow L1–L4 for the cubic and ordinary calculations, L5–L6 for the split and quadratic points, L7 and B1–B7 for multiplicities, and L8 for the second division at split quaternionic points. In §11 the solvable base change uses E5 with absolute irreducibility on restriction. Lemma 11.4 establishes the finite-level propagation used in 11.1 and §12.2. Lemma 11.3 excludes the varying trace. See F1–F5, P1–P5 and C1–C4. In §12 the finite adjoint condition uses E2, then E7 gives Newton–Thorne at non-CM points and Kato for the weight-three CM summand. A1–A3 explain the restriction to the Hecke order. D1–D4 complete the argument. Independent review of the applicability and compatibility of these results remains open.

**How to read the dependencies.** D4 gives Theorem 1.1. R12 combines it with Theorem 14.3 for the adjusted Selmer bound and hence the rank corollary. R1–R6 cover the squarefree and (AtZero) cases, R7–R11 the remaining translation. The vertical argument uses the trace disks before the wild multiplicities enter the volume calculation. Appendix A uses the early local comparison, the one-tree growth bound, the finite-level identities through (Edge), and the elementary lattice step in C2. It never uses the global conclusion of C2, the propagation conclusion P5, or D4. In the other direction the fixed-determinant cycle comparison feeds L7 and then L8. One can cancel the equal signs in (Pair) directly. In particular at seven each component present at three has length four per sign. The calculation in §9 using only weighted sums also suffices.

**Exclusions.** Allen and Tang supply comparisons and methods. Neither of their main theorems is assumed. The [6 October FM manuscript](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf) guides the proof. Its Theorem 7.1 requires a characteristic-zero point and cannot be invoked at the original curve. Lemma 11.4 proves the instance of Theorem 5.1 used here. The other pro-modularity preprint, the global Jacquet–Langlands sketch, uniqueness of compact types as a separate input, the general Breuil–Mézard formulas, and the rank and degree data in §15 are unnecessary. The explicit local equations and lifts in §§4–8 and the quintic certificates in Appendix A are part of the proof. Lean checks only the listed auxiliary statements.

**Changes and resulting obligations.** P1–P5 and C1–C4 survived the checks below without an extra hypothesis. For the former §9, X1–X3 prompted a new proof at five and seven, introducing E11 and B1–B6. B7 replaces the numerical assertion at eight with a direct divisibility proof. L7, L8, D1 and D4 require no other length at eight. The universal extension adds E12 and R7–R11. It removes the use of Kato Corollary 14.3(2) for the torsion branch. Kato Theorem 14.2(1) remains in A2.

### Imported results

Read the locators against the bibliography in [the source](main.tex) and the primary-source notes in the [dependency catalogue](../../research/MATH_STATUS.json). The catalogue also contains earlier routes. A source-read flag alone does not establish an application. These entries specify the version used and the hypothesis that matters in this argument. Ordinary background includes Kummer theory, Tate uniformization, finite flat descent, the Néron mapping property, local and global reciprocity, newforms and multiplicity one, and commutative algebra of complete local rings. No results about ranks from a database enter this list.

| ID | Class | Result applied and limits |
| --- | --- | --- |
| E1 | E | Milne, *Arithmetic Duality Theorems* I.2.3, I.2.8, I.4.10, I.5.1 and III Appendix B. Use finite modules with the places over 2 and infinity included, ordinary degree-zero invariants in the Euler counts and the real Tate terms in duality. Milne, *Class Field Theory* V.1.7, V.3.23, V.5.3, V.5.5 and Appendix A, *Algebraic Number Theory* 5.11 and 7.20 give the ray quotient, Chebotarev, Kummer, unit rank and approximation. Rognes–Weibel 4.9(a), 4.10 at twist 2 over the splitting field's 2-integers kill the dual strict group. Stacks [0ECR](https://stacks.math.columbia.edu/tag/0ECR) applies to a complete local domain before the cut. |
| E2 | E | Khare–Wintenberger II 3.5(i), 3.6 over \(\mathbf Q_2\) in weight two give ordinarity and framed dimension. Liu 2.2.1 gives finite flat models for stable crystalline lattices with weights 0 and 1. Dembélé–Freitas–Voight Main Theorem, 6.1.4, §§6.4–7 and 7.1.2 give the type and conductor list. For the twist at defect eight use (Tw) directly. Cremona III §3.2 supplies Tate's steps. [Dujella §15.5](https://web.math.pmf.unizg.hr/~duje/pdf/section15-5.pdf), (15.29)–(15.30) and the displayed kernel map apply as rational identities to the translated nonsingular model over \(\mathbf Q_2\) in §7. [Kisin 2.5.5(2), 2.7.2, proof of 2.7.6, 2.7.7 and 3.3.8](https://doi.org/10.1090/S0894-0347-07-00576-0) give the period module with descent, finite-algebra criterion and formal smoothness of the entire framed generic fibre. The scalar endomorphism hypothesis is for the unframed statement. |
| E3 | E | [Paškūnas–Tung](https://arxiv.org/pdf/2104.08948v2) §§4.1–2, 4.4, 5.2 after (17), 4.10, 4.18, 6.3–4, 6.6 and 6.9–11, (19)–(20). Use the full split block at trivial central character, compact projectivity with centre, the noncharacter corner for Cayley–Hamilton, and the **right** module of maps from the generator. Colmez I.3.1, III.3.1–5, IV.1, IV.2.13, IV.4.17 supply the functor, vertex factors, standard presentation, localization, exactness and residual length. Theorem 0.20 applies to irreducible de Rham parameters with distinct weights. |
| E4 | E | [Colmez–Dospinescu–Paškūnas](https://webusers.imj-prg.fr/~pierre.colmez/PCD.pdf) 1.1–3, §§3.3.1, 3.3.3, 3.3, 3.15 and 3.23(a). The nonordinary correspondence includes 2. The supercuspidal completion has jumps \(0,-1\) and determinant cyclotomic. For principal series distinguish an equal root from the excluded special ratio. Berger II.1.2, II.2.2–6, III.2.4, V.2.1 and V.2.3 supply the filtered-to-Robba comparison and weak admissibility criterion. Loeffler–Weinstein 3.3–6 and p. 8 apply after passing to primitive supercuspidals. Odd conductor has half-integral break and is already minimal. |
| E5 | E | [Breuil–Conrad–Diamond–Taylor, Theorem A](https://virtualmath1.stanford.edu/~rltaylor/st.pdf#page=1) for the elliptic seed and twists. Faltings Sätze 3–4 for semisimplicity, endomorphisms and isogenies. Badulescu–Renard 4.1, Remark 9.6, §13.1 and 18.1(a) for both transfers with only real ramification and discrete series there. [BLGGT](https://arxiv.org/pdf/1010.2561v4) 2.1.1(1–4), 2.2.2 for regular algebraic polarized cuspidal packets, solvable Galois transfer with irreducible restriction and the Iwahori case. LGC II Corollary 1.2 gives semisimple comparison at 2. Henniart A.1.2 and Emerton §§1.3, 2.1–3, (4), 2.3.1, §2.5 fix the special and principal-series conventions. Voight 28.5.3 applies to the norm-one group split at the omitted dyadic place. |
| E6 | E | [Böckle–Iyengar–Paškūnas 1.1, 1.5](https://arxiv.org/pdf/2110.01638v2#page=3) give the flat framed fixed-determinant complete intersection with normal special fibre of dimension \(8-2=6\) for the actual residue. [Tabaâ 3.3](https://arxiv.org/pdf/2002.02727v2#page=4) is applied to Noetherian completed products over the common perfect finite field, before adjoining the Laurent variable. |
| E7 | E | Brinon–Conrad 8.3.9, 9.2.8–9 for the unit and valuation parts at two. Conrad Appendix B (B.1), B.3 and Schütt 1.4 for locally algebraic characters and primitive imaginary quadratic Hecke characters. [Newton–Thorne 5.4(1)](https://arxiv.org/pdf/1912.11265v3#page=41) for non-CM regular algebraic cuspidal forms over \(\mathbf Q\), including 2. Kato (13.13.1), §14.1, 14.2(1), §§15.10–23 for \(k=3,r=1\), every place above 2 including CM. |
| E8 | E | [Emerton–Gee Theorem 8.2.1](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=214) gives compact type detection with multiplicity one, including at two. Use only its crystalline assertion for the given inertial type. Uniqueness for the supercuspidals used here is proved in (KType). No appeal to the cycle or numerical conjectures in that chapter is needed. |
| E9 | E | Agashe–Ribet–Stein §3 for coefficient duality. Česnavičius–Neururer–Saha §§3.1–5, (3.2.1), 2.7(ii), §3.16 Type 5, Lemma 4.5, (4.6.1), Corollary 4.7, Proposition 5.14, 6.2, 6.8–10 and 6.12(c) give the local new line, cusp bounds and comparison on the coarse model. Apply the local estimates before summation. A single cusp per dyadic denominator suffices in (5.14.1). Česnavičius 1.2 gives the dyadic unit for the optimal quotient when \(4\nmid N\). |
| E10 | E | [Calegari–Dimitrov–Tang 1.0.1](https://arxiv.org/pdf/2109.09040v4) for holomorphic integral-weight products on finite-index subgroups with integral expansions. Katz–Mazur §§4.9, 8.11, 10.13.12, 12.6.2, 13.4.4 and 13.4.7 for the auxiliary prime-to-\(p\) level, ordinary and Igusa charts. Rohrlich §1 and 8(ii) for local signs. Agashe–Ribet–Stein §5.2, proofs of 5.19–20, for the two components at \(2\parallel N\). [Bosch–Lütkebohmert–Raynaud 9.5/4](https://www.math.stonybrook.edu/~kamenova/homepage_files/Bosch_Raynaud_Neron_Model_tc.pdf#page=274) applies after resolution over the strict complete DVR. The generic curve is geometrically irreducible and the special components have multiplicity one. |

### Global presentation and residue

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| G1 | P | §§2.1–2.2, using E1, E2. Odd inertia exhausts P, Q, R and U. With no odd ramification the quadratic subfield test or cyclic cubic inertia gives a contradiction. Thus \(b\ge1\). Twist only at two, charge localization on the **original** curve. |
| G2 | P | §§2.3–2.4, using E1. Test the minimal relation space by the multiplication defect and then the matching discrepancy with fixed local marks. When U is empty the order-three functional saves one deferred sign square by reciprocity. Two off-diagonal equations give the cyclic slice. Projection on finite jets gives (C2) and trace generation. |
| G3 | P | §2.5, using G1. The nonsplit bit is \(h\bmod2\) and vanishes at odd discriminant depth. Odd inertia costs one scalar prescription per Q. The extra cyclic class from \(F[4]\) misses either real Kummer line and detects the orbit ideal \((2)\). The good local test uses L1 and the supersingular disk from L4. |
| G4 | P | Lemma 3.1 and §3.3, using G2. Project the Koszul complex onto its last term and apply the Ext cocycle there. For positive homology the two comparison degrees are below the ambient relative dimension. Depth two extends the volume over vertices. The cyclic middle power has weight zero. This argument requires neither top Tor nor Cohen–Macaulayness of the dyadic closure. |
| G5 | P | §§3.4–3.6, using G3–G4 **given** finiteness F5, simplicity A2 and the relevant local form. Deduct one for rectangular minors and one for the primitive orbit in the cyclic case. At a reducible point E1 kills the lower class after splitting the finite character. The invariant unit pivot then places the slope in the ideal, killing even the thickened factor. |

### Finiteness and propagation

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| F1 | P | §11.1 through (Prod), using E3–E5 and L3. Interpolate on the trivial-centre lattice by the conductor-eight test and density. Transfer the elliptic seed using absolute irreducibility over a totally real field, also for CM. Compare on each bounded source, cancel a common power inside a larger torsion quotient, then iterate the full projective generators. The global determinant is inverse cyclotomic and the local parameter is its representation twisted by cyclotomic. |
| F2 | P | §11.1 and Lemma 11.2, using E1, E3, F1. Tree growth bounds each simple by one direction per place against three on the compact lattice. Four trace tests supply one local line. Coefficient conjugation makes the changed dual conditions simultaneous. Over the auxiliary quadratic field orthogonality leaves at most one class, removed by evaluating a **square** of Frobenius. Enlarge the allowed set in both fields and descend before imposing the individual marks. |
| P1 | P | Lemma 11.4 through (Gram), using E1, E5, F1. Kill finite inertia on the curve and make it unipotent on both families by a single split-at-two solvable tower. The extra unramified quadratic gives norms 1 modulo 4. Cancel the trace determinant only on the generic curve. No irreducibility on the rest of the supplying family is needed. |
| P2 | P | (G), (Bal), (Gen), using P1 and E1. Carry the graph variable at constant places too. Compact bounded differences give an order for Artin lifts. Trace matrix units lift only at the absolutely irreducible generic curve. Pair truncated endomorphisms by the last coefficient, control next-degree torsion and use the two scalar characters missed by the Kummer tower. The \(2h+1\) generators lift a **fixed** relative basis downstairs. |
| P3 | P | (Min), (Aux), (Edge), using P2, F1, E5–E6. Normality is applied before the Laurent extension. The minor chart uses the regular sequence including 2. Diamond freeness is obtained on free orbits. The edge determinant is a unit since the residual trace is nonzero and \(q+1\) is even. Recover inertia on matrices, then use the common-uniformizer Tor calculation. |
| P4 | P | (Len) and (A), using P2–P3 and the growth argument of F2. With the ray twists there are \(r=1+h+b\) parameters. Through any **fixed** depth \(q\), for all sufficiently large levels the monomial layers are copies of one old module with one action. Artin–Rees on its relation module works on every direct sum. Layers through \(q/(2c)\) give order at least \(q^e\). Off a fixed power of the maximal ideal the field norms have bounded order by completeness and descending ideals. Thus a bounded number of generators gives at most order \(q^{e-1}\), without compactness of the Laurent residue field. |
| P5 | P | End of Lemma 11.4, using P3–P4. The determinant trick passes (A) to fixed quotients. The two tame models agree modulo the uniformizer. For fixed division and jet depths the cokernel has a fixed filtration by old layers. The incidence chart gives an exclusive vertical prime on each reduced component. Clear other components before iterating division. Untwist on the module **before** imposing the old ideal. Products of sign ideals suffice even at coincident signs. |
| F3 | P | Lemma 11.1, using G2, F2, P5, E1. After removing the reducible locus, (C) and connectedness give intersections of dimension at least \(2d-m+2\). The field degree over squares costs at most three frame and \(m\) line parameters. Fixing odd traces leaves dimension greater than \(d\). Use P5 from a qualifying curve at each crossing, including at the transverse split point. |
| F4 | P | Lemma 11.3, using F1, L3–L4. At a geometric point test the tensor of compact coinvariants on simple quotients, retaining the character factor at the closed scalar point. A finite Iwahori quotient cannot support a varying curve. |
| F5 | P | End of §11, using G2, F3–F4 and L1–L8. Marks are integral over traces. Lift a cyclic trace using the least-valuation pivot. Each allowed dyadic reduction is on its own disk. Restriction retains a varying trace by the monic power relation. This rules out a vertical curve and gives finiteness. |

### Classical points and adjoints

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| C1 | P | §12.2, using E5, E7. In the induced case use the principal ray relation and Hecke–Shimura for the character and its square. In the other case the image remains absolutely irreducible on open subgroups. Apply the unrestricted dimension count, F2's curve test and P5 to a component through the point. This does not presuppose the point is classical. |
| C2 | P | §12.2, using C1, F1, L3, E3–E5. On the compact side take a simple quotient. Finite separating evaluations and scaling supply a lattice map containing a multiple of the target. For an irreducible local parameter use locally algebraic vectors of weight two. |
| C3 | P | (Line), using C2 and L3. For an ordinary induction correct one value on each fine orbit before applying the unit projection. The orbit lengths grow by powers of two. The four-term integral trace relation survives approximation. The second lower character takes value \(u/2\) at 2. An invariant complementary line contradicts nonsplitting. |
| C4 | P | (Arrows) and the split case, using C3, E3–E5. Exclude character factors by strong approximation and the trace test on connected monodromy. At depth \(i+j\) both entries survive but their products vanish. A primitive row would give the wrong induction by (Dual), so (Line) would kill the surviving lower entry. Taking simultaneous smooth factors and descending gives the weight-two packet. |
| A1 | P | §12.3, using C1–C4, E2, E5, E7. At two semisimple compatibility first identifies inertia. Nonscalar inertia forces zero monodromy. For trivial inertia the Iwahori comparison recovers it. A zero-monodromy exceptional pair contradicts genericity. At odd additive places positive ramification groups retain their invariants by averaging. Deplete at dropped exponents. |
| A2 | P | §§12.3–12.4, using A1, E2, E7. At multiplicative two subtract the extension's valuation by infinitesimal conjugacy. At potentially crystalline points use the finite-algebra condition. At odd places the excluded pair kills the extra local tangent. Use Newton–Thorne only for non-CM. The CM off-diagonal adjoint is the cohomological weight-three representation twisted by 1. Kato's finite torsion Selmer group kills the divisible image and closed coboundaries kill the rational group. The signs and unit mark are simple, so the irreducible invariant factors are fields. |
| A3 | P | §12.4, using F5, A2, G5, L1. At every generator the packet value belongs to the invariant image. This inclusion suffices to restrict the integral functional. No integral isomorphism between Hecke and deformation orders is assumed. |

### Dyadic conditions

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| L1 | P | §4, using E1–E2. Finite flatness gives unit bits at ordinary two. Rescale upper entries in the scalar family to obtain both transvection charts. Count the marks before imposing the divided rows. The two supersingular curves give the nonzero Kummer class and the trace difference **before** the dimension assertion, which comes from L4. The scalar Tate chart charges at most three divided rows in the strict case and four in the cyclic one. |
| L2 | P | §5 and (Quad), using E2. Separate defect from conductor, including ramified quadratic image at seven and eight. The irreducible inertia signs are cut out on the generic fibre by a nonzero translated Frobenius trace. Take the reduced flat closure and put the sign back as a mark. Determinant varies by an unramified disk, split by a formal square root only at a characteristic-zero point. |
| L3 | P | §6 through the lattice pairing, using E2–E4. The noncharacter corner gives the opposite action (CH). In (Dual) disk measures localize injectively and exhaust the module by length at each coefficient depth. Duality and the cyclotomic twist give the **first** upper character. Use the symmetric trace from PT Proposition 6.9, never the printed order in its proof. For (Order) use the filtration jump even on a nonadmissible line. At the endpoint prove completion by bounded polynomial interpolation. |
| L4 | P | §6, (Sat), (K), (E), using L2–L3 and the two independent calculations in L1. Count generalized eigenvectors by the outer tree sphere. Retain the regular quadratic module at a repeated root. Push the edge sequence out to its finite-length image. At every irreducible coefficient lift a matrix algebra supplies the lower bound matching the compact rank. Smoothness at one elliptic germ per block and sign gives density. Identify the disk in **its own** lattice first. |
| L5 | P | (T), (I) and §6.7, using L1–L4. Divided inertia and Frobenius give a basis on an unramified elliptic section. Its full matrix order identifies the specialized lattice. At the ramified transvection use a Frobenius lift acting nontrivially. Removing the frame at Frobenius changes the inertia class by the indicated unramified bit. The Kummer test uses the curve in the chart. |
| L6 | P | §§7–8, using L2–L4. The two distances in (B) force \(J=(4,q)\). At the split section the rank-one nilpotent has nonzero diagonal in the conjugate slicing basis. The determinant transition \(4/z^2\) and (V) extend (L1) across the complement. At the other completions the three amplitudes are independent. Distinguish the unit Z case, \(uz=4l\), and the two cyclic pivots, including \(q_E=0\). For odd discriminant use the Kummer pairing in (Quad). |
| L7 | P | §9, using L2–L6, B6–B7, E4, E8 and the **elliptic** comparison of E5. Sum sign cycles before taking the determinant cover. The weights on the distinct and nilpotent components at the vertex are 8 and 6. Only \((2,2)\) solves \(8r+6s=28\) in nonnegative integers. At seven odd distinct length requires a square parameter only when the cost is four. At eight use B7. The principal-series Hom counts are a separate check. For quadratic residue at five use just the free extension and residue-field argument of (Q2), independent of (Q1). |
| L8 | P | §10, using L6–L7. After (Q1), the lower generic lengths are one. In (Q3) lift the off-diagonal cocycle to fourth-power coefficients before taking cups. The half-trace is integral over the order and regular at the vertical generic points. Conjugation contracts the scale in (Q4). For (Q6) use separable parameters on both components. The trace over the quadratic extension and the vanishing Jacobian supply one factor each. The two alternatives for the plane rank give a weight-zero form, with the separate mark counted only once. |

### Integral comparison and assembly

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| D1 | P | §§13.1–13.2, using A3, L2, L7 and E9. Factor out the odd coefficient even on depleted translates. For the two signs use the parity of \(j-\log_2 w_i\) in (W). For the varying principal series the two period eigenvalues are integral over the local ring. At the middle cusp the three ranges have coefficient valuation \(3/2\) after removing their monomials. Apply the integral multiple in the **same** residue construction, losing at most two against an allowance of three. |
| D2 | P | §13.3, using D1 and E9. In the exceptional order-two quotient the trace obstruction is dual to \(A^-/(1-\sigma)A\). The injection into the fixed scheme uses regularity of the two differences. Nonfixed branches trace from regular covers. The two fixed isogenies agree on that scheme and cancel on the obstruction killed by two. A good three-cycle gives a Hecke eigenvalue that is a unit. Pullback by the dual homomorphism gives (M). |
| D3 | P | §§14.1–14.2, using E9–E10. An even Manin constant at additive two would yield an integral lift through doubling. Clear both functions' poles before applying unbounded denominators. The two cusp translations give descent to the curve with an embedding of roots of unity, then rationality of the translations gives descent to \(\Gamma_0(N)\). For the twist take the Euler factor quotient before the residue limit. The degree increments are at least three for semistable base and two for defect three. |
| D4 | P | §14 opening table, using G1–G5, L1–L8, F5, A3, D2–D3. Each additive row costs at most two after the form and mark. The strict improvement uses the sign on the original curve. In the cyclic count the real test supplies the extra dimension. The twist increment pays for the killed localization. This gives the transitive inequality. |

### Rational two-torsion

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| R1 | P | §14.4, using E1, E10 and the general lifting argument of D3. The two-isogeny sequence costs two dimensions after subtracting rational two-torsion. Equality forces (Sq) for every kernel. On the ordinary component use fixed auxiliary pairing and the connected subgroup. On the embedding cover use the dual Igusa generator. A formal point forces the nontrivial translation on the dual side, giving (Cpt). |
| R2 | P | Theorem 14.2, using R1. Separate the full Fricke sign and the possible exceptional prime. In the parity test the lift is fixed by a divisor \(d\ge5\). An anticommuter on four-torsion has determinant \(-1\) modulo four, so the quotient point has even orbit over \(\mathbf Q(i)\). Use the isogeny or the translation kernel according to the exception. An even isogeny to the given target supplies the possible loss of one. |
| R3 | P | §§14.5–6 through (Tr), using R1 and D3's lifting calculation. Treat \(f=2\) by the norm from the good cubic and the formal logarithm. Count the sign and valuations together in (Des). (Cpt), (Des), (H) and (Tr) hold before (AtZero). For \(a=1\) use the zero Fricke translation to kill the last generator, for \(a=0\) to control the dyadic generator. |
| R4 | P | (S), using R3, E5, E10. Preserve the local signs also at order-four inertia. Restore each dropped level with the two signed pullbacks. Each positive-power raised coefficient is even. Each prescribed drop costs at most one dimension of the affine character sum. A nontrivial positive twist cannot give an anti-invariant real endomorphism. |
| R5 | P | §14.6 for \(f\le1\), using R4 and E10. Norms of the parameters give the branch-preserving invariant node, and a branch exchange gives a smooth disk. Test the descended differential at a free cusp on each component, resolve the thick nodes and apply the Picard comparison. Pullback gains \(h\) in the degree on the quotient. |
| R6 | P | §14.6 for \(f\ge2\), using R1, R3–R4, the lifting and norm arguments of D3 and E10. Prove (Man) by bounding diamond translations before using it. When order-four inertia survives, divide the sum over the multiquadratic field and then double to descend. The dyadic translation is killed at the surviving odd additive prime. When every prime drops, (N) uses the optimal curve of the twist. If the translations have size at least four, specialization gives the extra two at each good prime. Only \(h-1\) further powers are needed. |
| E12 | E | [Dokchitser–Dokchitser 4.19](https://arxiv.org/pdf/math/0610290v3#page=26) for every elliptic curve over \(\mathbf Q\) at two. [Poonen–Stoll §1 and Theorem 8](https://arxiv.org/pdf/math/9911267#page=14) for the quotient by the divisible part with the rational polarization \([O]\). For the optimal curve in (9) use E9 since \(4\nmid N_F\). |
| R7 | P | §14.7, using R3 and E12. A surviving translation excludes central vanishing by integration. Compare the Selmer corank with \(u\) by lifting two-torsion through the divisible group. Only the implication from \(u\le1\) to \(u=0\) uses parity. |
| R8 | P | §14.7, (4), using R1, R3, R7 and E2. At image order eight the nonzero odd translation would have to be outside the identity component at every odd bad prime, so there is at most one. Level 24 realizes the loss. For cyclic image of order four, use the point \(2P\), minimality and the excluded sign vector in the quartic. |
| R9 | P | §14.7, using R1 and R3. At one odd additive prime the translation kernel has index at most two. If the index is two and \(f\le1\), keep the marked \(p\)-line, use the conjugate isogeny on it and test the discriminant including the extra traces \(\pm d\) at \(d=2,3\). Count the fixed fibre with multiplicities. |
| R10 | P | §14.7, (5)–(7), using R3–R5, R7 and R9. Descend the square sum from a common congruence cover. Compare both maps at a single place and only test involutions. The integral half-sum needs the factorization through \(H\), even when the Fricke translation survives. |
| R11 | P | §14.7, (8)–(10), using R1–R3, R6–R8 and E9. Apply the single norm factor to \(F\) and control the multiplier from \(F_0\). Use the dual composite into \(F_0\). Prove injectivity on smooth reduction at every prime before the integral shear. The marked generator forces conductor 15 or 17. No Selmer dimension moves across an even isogeny. |
| R12 | P | Corollary 1.2 uses D4 for transitive image and R1–R11 for Theorem 14.3. The Kummer quotient is \(\mathrm{Ш}(E/\mathbf Q)[2]\). No finiteness of the full group is assumed. |

[Tang §§2–5](https://hexagonmath.org/pdf/2611.00285v1) supply the comparison for R1–R11. In particular Proposition 2.5 applies to the incoming isogeny with unit global differential. The proof of Proposition 3.7 supplies the initial segment argument, and Proposition 5.4 assumes a semistable base at every prime of the twisting discriminant. The manuscript derives the required instances. [Barrios, Lemma 2.6 and Table 1](https://arxiv.org/pdf/2001.01016v3#page=7) give a field-valued normal form. Integrality in (10) is proved separately.

### Why the old multiplicity input is dispensable

The former §9 invoked (8.3.4) of [Emerton–Gee, §§8.3 and 8.5](https://www.math.uchicago.edu/~emerton/pdffiles/moduli.pdf#page=218) for the actual matrices. Their statement includes two. The last scalar-semisimplification cases there cite [Tung, Corollary 8.0.2](https://arxiv.org/pdf/1908.06174v3#page=38). Two steps in **that version of the argument** need further justification. These findings do not disprove Breuil–Mézard or assess a different edition.

| ID | Class | Primary-source check and tests of the inference |
| --- | --- | --- |
| X1 | G | [Definition 4.3.2 and Lemma 4.3.3](https://arxiv.org/pdf/1908.06174v3#page=20) ask for level prime to two and weight two at all copies of \(\mathbf Q_2\). The extension of \(1\) by \(1\) given by the Kummer class of \(2\) cannot be such a reduction. A good lift gives a finite flat binary model by E2 and closure after restriction of scalars. The unit test of §4 excludes it. Extending coefficients cannot change that parity. Alternatively [Khare–Wintenberger II, 6.1(ii)](https://www.math.ucla.edu/~shekhar/papers/proofs.pdf#page=53) allows Steinberg and in this case does not guarantee complete splitting. B1–B2 realize the specified **local restriction** without requiring good reduction. |
| X2 | G | [Proposition 3.3.4 and the last paragraph of 6.3.5](https://arxiv.org/pdf/1908.06174v3#page=33). For \(R_1=O[[X,Y,Z]]/((1+Z)^2-1)\) the trivial-character ideal is \((X,Y,Z)\). The determinant-ratio specialization pulls back to \((X(X+2),Y(Y+2))\). Even though augmentation is unchanged by precomposition with squaring, these ideals differ. On the free module \(R_1\) their characteristic-zero quotients have dimensions one and eight. Replacing the asserted isomorphism by a union of twisted supports would require descent on components, including the additional torsor in Lemma 5.2.1. On the unrestricted **local** fixed-determinant domain E6 there is just one component, which by itself does not give that patched descent. B3–B6 retain the entire quadratic fibre and compute its rank. |
| X3 | C | Use of the full numerical formula or the unrestricted cycle formula as an independent premise in the older research notes remains conditional in this audit. [Paškūnas, §2.3 and Theorem 2.34](https://arxiv.org/pdf/1509.00332#page=19) handles the absolutely irreducible case but excludes the equal-character extensions. [Sander](https://arxiv.org/pdf/1506.01197#page=1) assumes \(p>2\). Fixed-determinant numerical equalities alone do not commute with the determinant cover when component weights differ. The exact length at eight in those notes is outside the proof. |

### Replacement used in the theorem

| ID | Class | Claim, dependencies and check |
| --- | --- | --- |
| E11 | E | [Khare–Wintenberger I, §1 and 9.1](https://www.math.ucla.edu/~shekhar/papers/results.pdf#page=18) with [Kisin, Theorem 0.1 and Corollary 0.2](https://people.math.harvard.edu/~kisin/dvifiles/serre2.dvi) for modularity over \(\mathbf Q\) in characteristic two. The representation is absolutely irreducible, odd and nonsolvable. Only modularity is needed. [Paškūnas, Lemmas 3.1–2 and 3.29 with proof](https://arxiv.org/pdf/1509.00332#page=43) in even degree with complete splitting at two and modularity. Use the first assertion and choose the trivial lift of the residual central character. [Khare–Wintenberger II](https://www.math.ucla.edu/~shekhar/papers/proofs.pdf#page=50) 2.2–3, 3.3, §§4.1, 5.5, 5.10(a)–(b),(e)–(g) and 7.6. Use local determinants at the framed set, depth \(N+2\) for the exponent \(2^N\) quotient and characters split at every framed place. |
| B1 | P | Appendix A.1, using E11 and E5. [Exact tests](verification/seed.gp) give a square discriminant and cycles of lengths three and five. Hensel displacement is larger in valuation than every separation. This realizes the actual transvection, split representation or tame \(S_3\) inside \(A_5\). Simple image survives real quadratic restriction, so the determinant pairing gives solvable transfer. |
| B2 | P | Appendix A.1, using B1, E5, E8, E11 and L4. Use a large unipotent auxiliary place for free orbits, then minimal tame level on the common unrestricted summand. Both binary simples occur in the exponent-three type. This gives nonvanishing at the pair of exponent-three tests. At old characteristic-zero points multiplicity is two at the unipotent place and one elsewhere. |
| B3 | P | Appendix A.2 through the limit, using B2, E1, E2, E5, E6, E11, F1 and only the orbit and (Edge) calculations of P3. At the second dyadic place the mixed-weight Hilbert packets are regular algebraic self-dual. Irreducible inertia forces zero monodromy after semisimplification. At an odd old point a special pair with zero monodromy contradicts genericity. With monodromy the commuting line has the wrong twist to obstruct. The frame count is \(4s-1\), the variable count over the local rings \(2h+1\), and the character count \(2-s+h\). The resulting dimension is \(\dim B+2\). The product with \(U\) preserves the components of the other factors since \(U\) stays a domain under finite coefficient extension. |
| B4 | P | Appendix A.2, using B3. Fixed finite models have bounded length, so the varying actions and lifts pass to the diagonal limit. For ordered inertia \(D\) and diamond \(V\), \((D-1)^2=DV^{-1}(V-1)^2\). Augmentation gives inclusion of images. Injectivity of \(V-1\) in the limit gives equality. The ordered twisted variables and squared character variables lift from the common ring. On the old fibre every quadratic specialization is identified with the trivial one by a norm twist on the actual levels. Keeping both refinements gives exactly \(2^{1+h+b}\) for **each** type. Here \(b\) is the auxiliary character count. |
| B5 | P | Appendix A.3, using B3–B4, L3, E3–E4 and the one-tree estimate of F2. Use the original diamond and character variables for the filtration. Each vector lies in a finitely presented smooth subobject. Its relations hold at a common finite depth, transferring central naturality. The image of a minimal associated prime test still has the full lower growth after uniformizer division. The two extra directions force support on the full product with a common nonempty union of components. A local irreducible Banach quotient supplies the smooth type at every coefficient point by the lattice argument in C2, independent of global classicality. |
| B6 | P | Appendix A.3, using B4–B5, L4 and E8. On each component finite freeness over the parameter ring brings a point above the old characteristic-zero fibre. Regularity there and the old eigenspace dimensions give the same generic rank. Reduce by a uniformizer after clearing a basis, cancelling vertical kernel and cokernel. Completed products over the residue field have generic primes contracting to the original pair. This allows cancellation of the common factor even when reducible. Exactness for type reductions gives (Pair). |
| B7 | P | §9 at eight, using L2, L3, the support calculation from compact coinvariants, (In) and (Tw), independently of B1–B6. For defect eight the ramified twist preserves the sign. For defect four the common square of the inertia characters and unramified parity act independently on the full ring. Normalize unit entries by these characters. An unused generator has a nonzero generic amplitude and recovers the line over the invariant field. The normalized eigenvalues are then visible there. Length gains a factor two or four by freeness with unchanged residue field. Only this divisibility is used. |

Run `gp -q -f verification/seed.gp` in the paper directory to repeat B1's nine discriminant and factor-degree checks. The Hensel, class-field and automorphic deductions require the written arguments.

### Questions for independent review

1. **P1–P5.** Do the two finite-level actions agree through the graph and frame changes at all fixed jet depths, with the same old module in each monomial layer? Does clearing the other components preserve the uniform division argument?
2. **C1–C4.** Does the approximation in (Line) preserve both integral operators in the required order, including for a nonsplit extension? Does the depth \(i+j\) lattice at a split point rule out the wrong quotient on both sides?
3. **L3–L8 and B1–B7.** Check compact duality, the sign lattice and the weight-zero form. In Appendix A check compact central naturality in the diagonal limit and the rank at every old fibre, including all \(2^b\) characters. At eight verify the common line descends for both normalized matrices.
4. **A1–A3 and D1–D3.** Verify the twist in the CM adjoint, Kato at two, the infinitesimal finite condition, and the descent of the integral differential through the fixed scheme and the optimal quotient.
5. **R1–R12.** Check the connected and dual Igusa generators, four-torsion parity, the prime-power translations, and the two quotient arguments in §14.6. Reconstruct the marked-line contradiction, the quadratic trace and the same-place comparison, the order-eight exception and the dual kernel calculation through (10). Independent review and a separate replay of the finite tables remain open.

The [strict calculation](../../research/arithmetic/HECKE_WATKINS_STRICT.md) and [cyclic calculation](../../research/arithmetic/HECKE_WATKINS_QUATERNIONIC.md) retain their comparisons under stronger hypotheses. The [metadata](metadata.json) identifies the PDF-only readings and verification limits.
