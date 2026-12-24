# Hecke Algebras and Arithmetic at 2. Volume III. Selmer Groups, Congruences and Rational Points

[Read Volume III](volume-iii.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The pair at 5603 has limiting rank correlation −6/7. At 13361 rational points give reciprocal visible classes of order 32. The shifted logarithm law retains prescribed Selmer data.

Start with the difference of one in the two Selmer dimensions at 431. Chapter 2 shows how large the difference can become. Chapters 4–5 ask how to recover congruences from joint distributions. Chapter 6 recovers four-torsion over an arbitrary number field under the \(S_3\) hypothesis. Chapters 7–10 lead from joint primary laws to rational lines. At 13361 follow the sixteenth multiple of a transported Kummer class through Chapter 11. Chapter 12 returns to the pair at 5603 and asks how the two logarithms behave once the Selmer groups and lines are specified.

Volume I supplies the Hecke calculations. Volume II supplies the local Kummer calculation and the squarefree quotient lemma.

Build this volume from this directory with `python3 ../build.py --article III`.

## Contents

- [Introduction](introduction.tex)
- [1. Local conditions and Selmer dimensions](connected-lines.tex)
- [2. Scalar raising and unbounded Selmer gaps](scalar-lines.tex)
- [3. Selmer ranks at squarefree levels](graphs.tex)
  - [Rank-zero twists and Tate–Shafarevich groups](rank-zero.tex)
  - [Finite Selmer parity and the depth of inertia](parity.tex)
- [4. Congruence depth and Selmer companionship](companionship.tex)
- [5. Reconstructing congruences from Selmer statistics](inverse-selmer.tex)
- [6. Recovering four-torsion from two-Selmer ranks](retention.tex)
- [7. Joint primary distributions](primary.tex)
- [8. From Selmer corank to rational and analytic rank](dyadic-converse.tex)
- [9. Large analytic ranks and joint moments](rank-tails.tex)
- [10. Rational Kummer lines and visibility](visibility.tex)
- [11. Reciprocal visibility in modular Jacobians](reciprocal.tex)
- [12. Logarithms of twists with prescribed Selmer data](logarithms.tex)
- [P5 · Rank zero at squarefree levels](P5.tex)
- [P6 · Counting levels by conductor](P6.tex)
- [P11 · Quadratic twists of a fixed newform](P11.tex)

## Proof sources

- [Split primes and the simultaneous prescription](../../../research/arithmetic/HECKE_SELMER_SPECTRUM.md)

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Scalar level raising and the Selmer ranks of individual forms](../../../research/arithmetic/HECKE_SCALAR_SELMER.md)
- [Selmer companionship at a degree-one dyadic place](../../../research/arithmetic/HECKE_JOINT_PRIMARY.md)
- [What joint Selmer laws remember about congruences](../../../research/arithmetic/HECKE_SELMER_INVERSE.md)
- [What finiteness changes in the Selmer results](../../../research/arithmetic/HECKE_BSD.md)
- [Reciprocal visibility](../../../research/arithmetic/HECKE_RECIPROCAL_VISIBILITY.md)
- [Twist logarithms and finite Selmer data](../../../research/arithmetic/HECKE_TWIST_LOGARITHMS.md)

Chapter 8 uses the finiteness preprint and an auxiliary split ordinary prime. The [separate dyadic converse](../../../research/arithmetic/HECKE_DYADIC_CONVERSE.md) proposes another route with three estimates still to audit. It is not a premise of the rank table. Chapter 12 uses the adjoint calculation (J4) of Chapter 7 and proves the difference identity on the induced module.

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

The squarefree branch in [P5](P5.tex) ends with the depth-ten example at 431 · 30253. The [prime-depth note](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) gives the further coefficient test and the field degrees for additive slopes.

## Review

[Theorem III.6.1](retention.tex) uses [Mazur–Rubin, Theorem 7.13](https://doi.org/10.1090/S0002-9947-2014-06114-X) ([arXiv 7.12](https://arxiv.org/pdf/1203.0620#page=16)) for sufficiency and [Yu, Theorem 2.1](https://doi.org/10.1090/tran/7563) ([arXiv Theorem 2](https://arxiv.org/pdf/1610.01195#page=2)) for necessity at two. Yu proves the case \(n=2\) of Mazur–Rubin’s Conjecture 7.15 ([arXiv 7.14](https://arxiv.org/pdf/1203.0620#page=17)). The additional conclusion here recovers the module at four under the full image hypothesis. The theorem statements were checked in the arXiv texts. The published numbering follows [Yu’s introduction](https://arxiv.org/pdf/1610.01195#page=1) for Mazur–Rubin and [Kim’s citation of Yu](https://arxiv.org/pdf/2504.10896#page=2) for Yu. The separation with equal modules at two uses the invertible difference at a split prime. Review the conjugates of inertia fixing both actions at four and the single ray class correction. In retention check that all old classes in the span vanish at new primes and that a prescribed odd number of new coordinates is paired with an odd number of multipliers. Command 135 checks the finite matrix identities and 1,365 ordered label tests through five bits.

The [local comparison](connected-lines.tex) states the hypotheses of the connected-line calculation from II before using it. In [companionship](companionship.tex) the dual ordinary quotient has Tate twist \((1)\). In the [grid argument](primary.tex) I and II denote Smith's papers. Check the use of Notation 8.4(5) and (7) for the two different counting conditions.

The modular-symbol replay at 13361 gives the two coefficients 163 and 227 modulo 256 at 19. This checks an upper bound on the depth. The visibility theorem also needs the integral comparison of the two models and the local conditions after twisting. The central joint Gaussian limit remains conditional on individual marginal laws.

Current revision supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

- [x] **24. Check finite parity over ramified coefficient rings.**
  In [the split-raise theorem](parity.tex), verify the integral trace comparison on the chosen lattices and the annihilator test, including the refinement for nonunits. At 15947 check why the correction changes finite Selmer parity while preserving corank parity.
  **Internal check.** The four-matrix lattice specialises up to homothety by residual irreducibility. The new image of the maximal ideal is \((2,c)\), so the probe trace reads \(d\) up to the cap \(e\). For unit scalings the self-dual lattice and self-orthogonal rational local conditions give the characteristic class in [Morgan–Smith, Theorem 1.7](https://arxiv.org/pdf/2103.08530v3#page=8). With the original dual identification, additivity extends the identity to \(b=(1+b)-1\) for nonunits. The binary refinement works when \(ac=0\). At the preceding power the two transvections would force a perfect functional to vanish on the socle. At 15947 the Newton polygon gives a cubic orbit with \(e=3,d=1\). The module of length two has a one-dimensional kernel of \(\pi\), with corank zero. The supplied parity checker reproduced both sign spaces at all four levels.
- [x] **26. Audit the law of the strict dimension and the global line.**
  In [successive prime selection](graphs.tex), check the auxiliary primes used to remove the initial strict group, the quadratic correction at earlier primes and the order of the iterated limits. Compare with the distinct conductor ordering in [P6](P6.tex).
  **Internal check.** The dual evaluations on \(B^-\) kill the initial kernel after switching at \(R\). Relaxing one further line doubles the local factor in [Darmon–Diamond–Taylor, Theorem 2.18](https://www.math.mcgill.ca/darmon/pub/Articles/Expository/05.DDT/paper.pdf#page=61). With the quadratic form of [Le Hung–Li, Definition 8.1 and Remark 8.3](https://arxiv.org/pdf/1501.01344#page=27), the earlier primes contribute \(\sum_{p\in R}\delta_pM_{pq}\). The independent real quadratic character leaves the diagonal fair conditional on the column. The three bordered kernels share the strict kernel. Removing their common rise leaves each switch and the unchanged hold with probability \(2^{-j-2}\). The monotone coupling halves the expected distance in \(2^j\), and the first hold makes the line uniform. The last prime is averaged first with a fixed prefix. The conductor ordering in P6 requires the separate estimates in item 15.
- [x] **15. Check the conductor average, parity frequencies and joint dimension count.**
  In [P6.1](P6.tex), verify uniformity of the single-prime estimate, two-prime cancellation, treatment of an exceptional zero and the moment tails. The measure weights levels equally. Counting eigenpoints instead would require a separate law. In P6.2 check diagonal refinements on the finite quotient by the divisible part at positive corank.
  - In P6.3 check the positive-sign trace order, slope character at each quadratic place, scalar ray bit, joint dimension count and the even and odd subset rule. At 749509 check the vanishing with both added units one. The residues 171 and 535 at 17 and 373, the 64 pairs of matrix readings and the 7,444 binary configurations test finite inputs. Review the determinant and density proofs separately.
  - Two questions remain. Determine the [law of \(D(2Y)/16\bmod 2\)](../../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-parity-frequency-from-dyadic-readings) and higher orders in the last row without the selection test. On the negative sign determine the line-agreement frequency at strict dimension one with joint inertia depth below \(e\). The rank-one conclusion there does not determine the finite group.
  **Internal check.** The three conjugate subfields force a moving exceptional zero to have multiplicity at least three. Compare [Thorner–Zaman, Theorems 1.1 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf). The two-prime boundary costs \(P^4H^6\le PH^9\). The moment of order \(k+1\) bounds the tail for order \(k\) before passage to the limit over levels. At positive corank the unit refinements descend through the divisible radical. On the finite quotient the socle detects the cyclic summands.
  - The determinant derivative on the positive sign and the pure ordinary tangent give the two readings. The old trace relation removes the ambiguity at a quadratic place. The scalar bit comes from a separate ray character. The fresh-coordinate projection gives the joint count. With \(M=I\) and \(h=S=0\), the two contributions at \(37,47\) disappear on the specified sign at \(749509\). The archive replay reproduced the two residues, 64 readings, 7,444 configurations and the subset tests. One unfiltered case in 32 still needs the next coefficient.
- [x] **16. Verify the squarefree construction and the single-orbit depth test.**
  In [P5.1–4](P5.tex), check binary reduction at every old prime, the constant term, sign torsion, and independence over the ray field. At \(7327=431\cdot17\) check why \(T_3,T_5\) leave ten dimensions and the extra \(T_{19}-5\) cut reduces this to six.
  - In P5.5 check the fifth slope character on the extra flat lift, its ramified unit condition, the frame change between the split places and the sixth-degree pairing. Verify the cubic scalar character, the norm to the quadratic field, conjugation coinvariants, the fixed-field argument and the residual projection on the Brandt sign lattice.
  - At strict dimension zero the selected primary group is killed by two. A simultaneous prescription with exponent four needs a different case or hypotheses. The depth-ten example at 13039043 gives eight binary classes on one orbit.
  **Internal check.** The old quotient modulo the common depth retains the base traces. Inertia detects the socle at each old prime, while the two torsion directions come from the base sign quotient. The constant term uses the alignment of the two residual lines. The independent inertia images survive the ray extension. At 7327 the \(T_{19}-5\) cut isolates the required six dimensions. The archive replay gave winding valuations 15 and 10 at 7327 and 20257.
  - The fifth coefficient uses one extra flat lift. The dyadic norm condition uses the trace on principal units, and the change of frame excludes the other fifth slope. The mixed sixth coefficients cancel. For the cubic comparison the norm kills the scalar obstruction and agreement on invariant characters leaves conjugation. The field checks give lower bounds \(7,8,8\) at \(q=2131,8447,38921\) and \(8\) at \(30253\). All six Brandt calculations were rerun. At \(431\cdot30253\) the joint projection has blocks \(10,2\) and zero commutant trace on the kernel. This gives depth ten and eight classes on the selected orbit. It does not determine the other blocks.
- [x] **25. Audit the five-prime bound and the old Kummer conditions.**
  In [the rank-zero sieve](rank-zero.tex), check the hypotheses of both analytic inputs, uniformity of the first moment for square auxiliary arguments, the weighted sieve at \(X^{0.249}\) and preservation of old Kummer conditions under twisting. Trace the finiteness input through Kato and its attribution. The certificate for 79 and 113 concerns \(431\cdot79^2\cdot113^2\). At \(431\cdot79\cdot113\) it verifies only the strict classes.
  **Internal check.** In [Hamdar–Leung, Lemma 2.1](https://arxiv.org/pdf/2609.26786v1#page=4), the class is admissible, the sign is positive, \(r=0\) is allowed and \(u=h^2\) is prime to the modulus. The even local factor gives \(g(p)\) after inversion. The summed error has exponent \(0.998+1.747\epsilon\). The manuscript uses the weighting in [Hua, §4](https://arxiv.org/pdf/2611.17848v1#page=4) with [Hua–Huang, Lemma 2.4](https://arxiv.org/pdf/2212.13360v2#page=5). Shortening the upper sift when necessary keeps its parameter at least two. Each remainder has a unique prime at or above \(z\), and the integral bound excludes six prime factors. The two preprint inputs remain external. At old primes dividing \(N\) the twist preserves inertia and the toric line. At each new ramified prime the zero condition costs at most two dimensions. [Kato, §14.1 and Corollary 14.3](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=119) with trivial extension and character covers all primes and credits Kolyvagin and Logachev for the rational \(J_0\) case on p. 236. The 79 and 113 distinction above is retained.
- [x] **06. Check projected Kummer conditions and parity for ramified twists.**
  In [P11](P11.tex), verify projection to one degree-one place, parity for characters ramified at two and local signs at primes dividing both conductor and discriminant. At 5603 corank one alone allows a divisible primary group. The [individual-twist theorem](dyadic-converse.tex) now gives the rank-one conclusion for a positive proportion of negative-sign twists using the cited finiteness preprint. Verify that input and its application at each of the two places.
  - **Internal check.** The full integer model gives a direct summand under the integral idempotent at each selected place. The Mordell–Weil term has corank equal to the coefficient rank there. Nekovář (12.1.4.2) and 12.5.6.2 identify the rational dimension and dual local condition. In 12.2.2 take the quadratic character, including a ramified dyadic one. In 12.2.3(1) take all three fields equal to \(\mathbb Q\). Its degree is odd and ordinarity is imposed on the starting form. At a shared level prime the two ramified Weil characters have no inertia invariants. Their normalised Gauss product is the local character at \(-1\), so the Steinberg sign disappears. This gives agreement exactly at \(13\mid d\) for the two 5603 factors. The pinned finiteness Theorem 1.1 covers each factor over both fields used in Chapter 8. The [rational splitting](../../../research/arithmetic/HECKE_BSD.md#how-much-finiteness-enters-the-individual-proof) even avoids a separate application over the quadratic field. This checks applicability, leaving the proof of the external theorem to its authors.
  - [One-place alternative for the limiting laws](../../../research/arithmetic/HECKE_BSD.md#what-volume-iii-needs-without-general-finiteness). Check the two inputs from Martin v2, especially (31.1) after scalar extension, the connected orientation at even twisted level and the projection of the trace in §33. Check the exceptional set separately from the limit of the Selmer chains. The positive-positive algebraic conclusion needs neither December preprint. The pointwise claim when the strict kernel survives still uses the original argument.

### Further checks

Check the [joint primary law](primary.tex), [moment estimates and preprint hypotheses](rank-tails.tex) and [rational Kummer line comparison](visibility.tex), including the projections to degree-one places.
