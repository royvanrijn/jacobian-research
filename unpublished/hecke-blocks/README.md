# Reconstructing Hecke Algebras at 2

*Local equations, sign actions and arithmetic applications*

[Manuscript](hecke-blocks.pdf) · [Contents](hecke-blocks.pdf#page=9) · [Proof companion](hecke-companion.pdf) · [LaTeX source](main.tex) · [Evidence](#results-and-evidence) · [Replay](#reproduction-and-review)

Local Galois equations predict multiplication. Sign actions and descent
to weight two can show that every predicted dimension survives. Once
the upper and lower bounds meet, the comparison holds integrally.

## Reading the draft

Start at 431. Why does the fourth dimension survive when good traces account for three?
The [opening](hecke-blocks.pdf#page=1) follows that question from the integral comparison
to Selmer ranks and the missing differential. The [contents](hecke-blocks.pdf#page=9)
give the short route to connected lines and graph kernels.

The 20 chapters and [Appendix D](hecke-blocks.pdf#page=226) contain all the numbered statements. For example, [P1.5](hecke-blocks.pdf#page=227) gives the prime-level tangent bounds and [P4.1–P4.3](hecke-blocks.pdf#page=229) relate the connected lattice to the Manin index and endomorphisms. Chapter 19 uses [P5.2](hecke-blocks.pdf#page=230) for one added prime. Appendix E indexes the levels.

To check the arguments in Appendix D, open [Proofs for Appendix D](hecke-companion.pdf) at the matching P number. The two PDFs can be distributed separately. P2 summarises four calculations. P4 opens with the proof of Theorem 20.4 and ends with Theorem 20.5. P10.c proves Theorem 13.1. P13 proves the common class group formula in Theorem 14.7. P14 proves the fixed prime count in Theorem H and the limit on prime labels.

| Group | Subject | Book | Proofs |
|---|---|---:|---:|
| P1 | Trace comparisons and the prime-level tangent | [226](hecke-blocks.pdf#page=226) | [1](hecke-companion.pdf#page=1) |
| P2 | Higher coefficients at a repeated root | [227](hecke-blocks.pdf#page=227) | [12](hecke-companion.pdf#page=12) |
| P3 | Group cohomology and the Wiles defect | [227](hecke-blocks.pdf#page=227) | [17](hecke-companion.pdf#page=17) |
| P4 | The connected lattice and the Manin index | [229](hecke-blocks.pdf#page=229) | [31](hecke-companion.pdf#page=31) |
| P5 | Rank zero at squarefree levels | [230](hecke-blocks.pdf#page=230) | [38](hecke-companion.pdf#page=38) |
| P6 | Counting levels by conductor | [231](hecke-blocks.pdf#page=231) | [44](hecke-companion.pdf#page=44) |
| P7 | The ordinary unit in odd characteristic | [232](hecke-blocks.pdf#page=232) | [54](hecke-companion.pdf#page=54) |
| P8 | Two chains at Hilbert prime level | [232](hecke-blocks.pdf#page=232) | [58](hecke-companion.pdf#page=58) |
| P9 | Minimal dihedral comparison | [233](hecke-blocks.pdf#page=233) | [64](hecke-companion.pdf#page=64) |
| P10 | Minimal lifting at two | [234](hecke-blocks.pdf#page=234) | [69](hecke-companion.pdf#page=69) |
| P10.c | Three resolutions at minimal level | [162](hecke-blocks.pdf#page=162) | [74](hecke-companion.pdf#page=74) |
| P11 | Quadratic twists of a fixed newform | [234](hecke-blocks.pdf#page=234) | [75](hecke-companion.pdf#page=75) |
| P12 | Integral cohomology and multiplicity | [147](hecke-blocks.pdf#page=147), [176](hecke-blocks.pdf#page=176) | [78](hecke-companion.pdf#page=78), [80](hecke-companion.pdf#page=80) |
| P13 | Class groups and embedding dimension | [176](hecke-blocks.pdf#page=176) | [81](hecke-companion.pdf#page=81) |
| P14 | Theorem H with a fixed number of primes | [200](hecke-blocks.pdf#page=200) | [83](hecke-companion.pdf#page=83) |
| P14.a | What prime labels cannot recover | [204](hecke-blocks.pdf#page=204) | [85](hecke-companion.pdf#page=85) |

- [Theorem A](hecke-blocks.pdf#page=43) compares the marked ring with the order after removing free signs. It requires a surjection, agreement in degree zero and a test for every generator of the graded relations in its own degree. The integral multiplication determines the defect.
- [Minimal dihedral comparison](hecke-blocks.pdf#page=233) treats arbitrary odd inducing order when the quadratic 2-class group is elementary and the unramified adjoint plane has no classes. At prime level only the second test remains. The [parity argument](hecke-companion.pdf#page=66) removes the correction for nonsplit rotations. Four equations and the squares of the genus shifts pass the three-class test of P10.1. [Four examples](hecke-companion.pdf#page=68) include order five at depths two and three.
- [The Hilbert prime family](hecke-blocks.pdf#page=232) has a two-chain presentation under the stated unit and automorphic tests. The quaternionic eigenspace has dimension three. [Five examples](hecke-companion.pdf#page=62) give depths two, four and six. All five give integral comparisons. At 21529 and 27809 a [test modulo four](hecke-companion.pdf#page=61) proves both determinant bits are one. [P8.3](hecke-blocks.pdf#page=233) gives the common defect formula for a regular cut of the ordinary matrix ring, distinguishing agreement with the mark from triviality.
- [Theorem B at prime level](hecke-blocks.pdf#page=56) and [a repeated root](hecke-blocks.pdf#page=62) have the same fixed-mark algebra. Their lengths before fixing the marks differ. [The contact calculation](hecke-blocks.pdf#page=68) explains the lengths. The defect also needs the integral eigenpoint.
- [A Frobenius word](hecke-blocks.pdf#page=70) determines prime depth. For pattern 117 a [Hilbert symbol](hecke-blocks.pdf#page=71) detects depth four and an order-eight quotient detects five. [All twelve stored comparisons](hecke-blocks.pdf#page=72) agree with the first decision. [The tail model](hecke-blocks.pdf#page=140) proves a law for random words and proposes a conditional heuristic for cubic fields.
- [Two characters at 354871](hecke-blocks.pdf#page=89) give two length-16 algebras. The same product has radical order two in one presentation and three in the other. The field argument identifies the product. The separate symbol computation checks the Hilbert functions.
- [Inert traces](hecke-blocks.pdf#page=110) form a principal ideal in the three reconstructed families. At 354871 the two characters attain maximal inert rank independently, each with probability \(15/16\) conditional on inertness.
- [How large is a typical block?](hecke-blocks.pdf#page=133) Uniform sampling centres the embedding dimension at log log X. Giving each block weight proportional to the guaranteed dimension doubles the centre. The sum of those guarantees has an explicit leading constant.
- [Fourier support](hecke-blocks.pdf#page=136) gives the leading term for squarefree good indices and all indices. A single coefficient detects the largest exponent, for example `a_663` at 5791.
- [Which primes detect the multiplication?](hecke-blocks.pdf#page=138) The two ranks differ at primes of density 4/17. The [general law](hecke-blocks.pdf#page=139) gives the least governing field and [recovers a norm bit](hecke-blocks.pdf#page=104) from a rank density.
- [Theorem C](hecke-blocks.pdf#page=142) opens with the two complementary equations for old and new forms. The [exact-pair lemma](hecke-blocks.pdf#page=143) explains why transvection conditions commute. [One added prime](hecke-blocks.pdf#page=143) gives weak raising without multiplicity one. The [common quotient](hecke-blocks.pdf#page=146) detects every added sign.
- [Changing ramification at 67](hecke-blocks.pdf#page=149) compares two problems. Corollary 12.3 treats crystalline points. Corollary 14.2 treats the full finite flat ordinary problem with the chosen unit.
- [The added signs](hecke-blocks.pdf#page=160) give exact simultaneous congruence exponent \(2^t\). The [signed table](hecke-blocks.pdf#page=161) gives the ideal supported on any mixed selection at transvections. The [change of level formula](hecke-blocks.pdf#page=162) gives identical residue-field Betti numbers on the full and new fibres at transvection primes.
- [Theorem 13.1](hecke-blocks.pdf#page=162) gives \(P_k(z)=1/((1-3z)(1-z)^{e-3})\) when the rank test of P10.1 succeeds or P10.2 applies. The normalised series persists under the transvection cuts. [Three resolutions](hecke-companion.pdf#page=74) explains why the dual and integral cohomology have constant Betti numbers in each degree across this family. At prime depth in Theorem B.1 the independent trivial extension calculation gives \(\beta_i(k)=3^i\).
- [Theorem D](hecke-blocks.pdf#page=163) determines the lattice for all original and added signs in the odd-order dihedral setting of §2.5. For \(t\ge0\) inert raises the joint congruence quotient has exponent exactly \(2^{\omega(N)+t}\).
- [Theorem E](hecke-blocks.pdf#page=171) keeps the icosahedral system at 212651 fixed. Each added prime gives a mark and an independent ramified tangent. Both survive on the new quotient. The [two-prime argument](hecke-blocks.pdf#page=172) computes the last trace derivative by reciprocity.
- [P10.1](hecke-blocks.pdf#page=234) gives an integral comparison without patching if three socle classes survive. It works with either residual image and requires Galois relations. [P10.2](hecke-companion.pdf#page=71) removes the test for nonsolvable images under the stated minimal ordinary hypotheses. It uses results proved by patching.
- [Theorem 11.2](hecke-blocks.pdf#page=147) keeps the entire sequence of cohomology Betti numbers fixed under transvection raises. At 431 and 212651 any free pair misses at least \(2^{t+1}\) dimensions modulo two after \(t\) raises. [Theorem 14.6](hecke-blocks.pdf#page=176) gives unbounded full socles at the binary Eisenstein ideal from the Shimura subgroup.
- [Theorem 14.7](hecke-blocks.pdf#page=176) gives one unboundedness criterion for the negative cubic prime family and every nonsolvable prime image in P10.2. Count the copies of the adjoint plane in the largest semisimple quotient of the residual field's ordinary class group modulo two. For nonsolvable image the formula also covers squarefree minimal conductor. [P13](hecke-companion.pdf#page=81) tests the one possible descent correction by two commuting residual involutions. Unboundedness at prime level remains open.
- [Prime level with icosahedral image](hecke-blocks.pdf#page=227) now gives an exact embedding dimension using P10.2. All seventeen fields give multiplicity two and four generators before fixing the sign. Growth of the relative class ranks in degrees fifteen and five remains open.
- [Every Betti number at 212651](hecke-blocks.pdf#page=174) follows from the same formula. The two rings have \(4+2t\) generators and \(7+2t\) minimal relations.
- [Opposite root numbers](hecke-blocks.pdf#page=177) occur on a pair of lines over \(\mathbf Q_2\) at level 431q for a set of primes q of density 1/8. Each line has [Wiles defect two](hecke-blocks.pdf#page=178) on the q-new order. At [5603](hecke-blocks.pdf#page=178) the two global degrees are 108 and 87.
- [Two independent congruence depths](hecke-blocks.pdf#page=179) force both global degrees to grow at once while both completions stay \(\mathbf Q_2\). For each integer \(B\ge1\) a set of primes of density \(2^{-4B}\) gives both \(a_2\)-degrees greater than \(B\). The common quotient lifts one digit beyond the last unramified reduction. A quadratic symbol detects which inert traces change.
- [Theorem F on the connected line](hecke-blocks.pdf#page=184) gives unbounded Selmer ranks under split level raising. A trace test modulo 4 recovers the connected line that selects between two consecutive ranks.
- [The graph construction](hecke-blocks.pdf#page=187) encodes any finite graph above 431. Two-prime ranks 0–1 give an edge and 2–3 a nonedge. The [four-cycle](hecke-blocks.pdf#page=190) uses 73, 79, 239 and 743.
- [Successive prime choices](hecke-blocks.pdf#page=190) and [counting each level once by conductor](hecke-blocks.pdf#page=231) give the same limiting law for the strict dimension and the global line. The mean strict group size tends to 3/2.
- [Actual Selmer ranks](hecke-blocks.pdf#page=231) above 431 rule out independent lines for the negative root number. At strict dimension zero both lines agree and the finite Selmer dimension and corank are one. This event has limiting mass 62.91%. Already for one added prime, a set of relative density 3/16 has both Selmer ranks zero and one on the positive sign.
- [Finite parity at smaller inertia depth](hecke-blocks.pdf#page=231) fails with limiting frequency \(10/11\) after two dyadic tests retain 37.35% of the levels above 431. Each contributes one positive point of minimum normalised depth with all added signs split. The [proof](hecke-companion.pdf#page=48) gives the full finite Selmer law on the retained family and bounds without the two tests. At strict dimension zero without filtering, the failure rate lies asymptotically between \(7/16\) and \(15/32\). In positive sign dimension four the [joint depth law](hecke-companion.pdf#page=52) gives failure rate \(7/8\).
- [Twisting the two lines at 5603](hecke-blocks.pdf#page=192) gives simultaneous rank zero on a set of density at least \(1/28\). [P11.1](hecke-blocks.pdf#page=234) applies Smith’s module theorem at a degree-one place above two. Almost all twists have coefficient rank at most one. A positive proportion have rank zero with any one prescribed doubled finite primary group. Positive density of coefficient rank one remains open here.
- [Rank zero after bounded extra ramification](hecke-blocks.pdf#page=193) retains a specified subspace of strict classes in the Tate–Shafarevich group. The five-prime bound uses preprints by Hamdar–Leung and Hua. The [elliptic version](hecke-blocks.pdf#page=195) prescribes the initial primes and uses published nonvanishing with at most twenty additional primes. Two [explicit examples](hecke-blocks.pdf#page=196) have rank zero and two independent classes each.
- [Theorem G](hecke-blocks.pdf#page=197) determines every possible change of the joint Cassels–Tate pairings and counts it among restricted prime and squarefree twists. [At 431](hecke-blocks.pdf#page=199) one prime puts every pair kernel into the 2-primary Sha of a rank-zero curve. The [four-cycle](hecke-blocks.pdf#page=204) has three independent tests of lifting to 4-Selmer.
- [Theorem H](hecke-blocks.pdf#page=200) and the [flag formula](hecke-blocks.pdf#page=203) prescribe the full 2-primary group at rank zero and which vertex classes lift at every step. For a flag of height \(h\), exactly \(h\) additional twisting primes suffice. [P14](hecke-companion.pdf#page=83) gives the same relative proportions in conductor order at each fixed prime count at least \(h\). On the four-cycle, three common primes give three groups of type (8,8) with relative proportion 1/512.
- [The limits of prime labels](hecke-blocks.pdf#page=204) separates the first pairing from the second. The products \(19417r\) and \(2393r\) disagree on 8-Selmer lifting on the first plane for half the admissible primes \(r\) preserving the zero first bit. [P14.a](hecke-companion.pdf#page=85) gives the joint law of the differences and a bound for every governing field.
- [Finite parity at a split raise](hecke-blocks.pdf#page=205) compares the connected and global lines using inertia depth. At [four levels](hecke-blocks.pdf#page=208) the winding symbols also give rank zero on the positive sign. At 15947 one ramified cubic orbit has positive sign and finite Selmer dimension one. Its primary group has length two.
- [Simultaneous rank zero](hecke-blocks.pdf#page=230) at squarefree levels uses the minimum inertia depth and a vanishing strict group. At [one added prime](hecke-blocks.pdf#page=230) a set of density 3/64 gives one nonzero local primary group of order two. A disjoint set of density 1/32 gives at least two binary classes on one orbit. [The graph construction](hecke-blocks.pdf#page=230) allows each vertex to carry any of three ranges of primary dimension while retaining the prescribed strict dimensions. Joint prescription of pairings as in G and H remains open.
- [On a single local orbit](hecke-blocks.pdf#page=231) the primary Tate–Shafarevich group has binary dimension five at level 918461 and seven at levels 3640657 and 16774951. The [proof](hecke-companion.pdf#page=41) uses three reciprocity tests and a scalar calculation over the fixed sextic field. A Brandt calculation on one sign space gives the exact depths. The same binary ray classes also contain depth-four examples. Infinitude at depth at least eight and unboundedness remain open.
- [The Manin index](hecke-blocks.pdf#page=209) has 2-adic valuation one on the dimension-24 quotient at 431 and infinitely many quadratic twists. The affected block has one missing differential, detected by the first two Fourier coefficients.
- [Theorem 20.5](hecke-blocks.pdf#page=215) gives Manin index four on the degree-69 quotient at 1319. Its [connected lattice](hecke-companion.pdf#page=36) separates two factors glued over \(\mathbb F_4\). The two coefficient conditions apply after primary projection. Unbounded valuation remains open.
- [Theorem 20.4](hecke-blocks.pdf#page=215) gives the Manin index at squarefree level from the local action on torsion. The [dual test](hecke-companion.pdf#page=31) needs only two-torsion on the Jacobian and four-torsion on the dual newform quotient. Two local examples show why the extra digit can matter.
- [Semistable quotients with even Manin index](hecke-blocks.pdf#page=213) occur at infinitely many squarefree levels 8623q in distinct geometric isogeny classes. At [5603](hecke-blocks.pdf#page=213) a separate sign calculation gives an example of dimension 106.
- [The connected lattice](hecke-blocks.pdf#page=229) gives the local Manin contribution in ordinary blocks. At multiplicity two with irreducible residual representation it equals the colength of the coefficient order in the endomorphism order. [Two rational lines](hecke-blocks.pdf#page=229) contribute at most one. [Local examples](hecke-blocks.pdf#page=229) have unbounded multiplier quotient. Global realisation remains open.
- [Theorem P3.1](hecke-blocks.pdf#page=227) constructs an action on modular group cochains. The positive degree in its localised cohomology image comes from the central involution. On the saturated prime-level eigenlattice the [index in degree three](hecke-blocks.pdf#page=228) is the Wiles defect times the ramification index. Passing to the effective group removes the shift. [P3.4](hecke-blocks.pdf#page=228) identifies this shift with the dual of the determinant factor in a derived Galois deformation ring. Its [proof](hecke-companion.pdf#page=23) explains why the action cannot descend to the globally fixed determinant ring.
- [P3.5](hecke-blocks.pdf#page=228) fixes the determinant before gluing. For the stated minimal problem with real transvection and finite classical special fibre, real restriction gives \(\pi_1 R_*=T/2T\) and \(\pi_2 R_*=0\). Before the two finite Frobenius paths are fixed, \(\pi_1 R_{\rm glob}=T^2\oplus T/2T\) in P3.4. The [proof](hecke-companion.pdf#page=28) constructs a faithful action in degree one by imposing the plus sign of complex conjugation twice. A single cut has no higher Tor.
- [The ordinary unit in odd characteristic](hecke-blocks.pdf#page=232) supplies a socle direction in weight \(p\) under an injectivity test on inertia. At 1031 six quadratic relations give the full integral comparison in weight three. At 8699 a [three-operator check](hecke-companion.pdf#page=57) gives depth three and a necessary trace correction. Integral comparison there remains open.

## Revision and review

This revision starts from `eef8901a6` on `main`. The checks are internal.
No blind reading, external review or formal verification of this edition
has occurred.

At \(212651\cdot631\) the [length bound](hecke-blocks.pdf#page=171)
is now 48. Audit both cases for the linear part of the complementary
factor. The exact length is open.

At 1319 the internal PARI/GP calculation recovered splitting lengths
33 on the order and 70 on cohomology. The two primary ranks are 2 and
8. Audit the integral path basis, the projection modulo four and the
passage from the connected saturation to both coefficient conditions.
Three larger residue degrees were checked for the one-line obstruction.

For P6.3 the field checker recovered residues 171 and 535 at
17 and 373 and enumerated the 64 pairs of full matrix readings.
At [749509](hecke-companion.pdf#page=53) the readings give no
primary contribution on the positive sign with both added units one.
For an infinite choice of primes the contribution alternates between
zero on even nonempty subsets and at least two binary dimensions on a
single orbit on odd subsets. The checker verifies the joint matrix
and 7,444 binary configurations. The determinant and density arguments are written proofs. The
frequency in the last row of the comparison remains open.

Theorems G and H share one lifting rule. The 111 internal PARI
descents check the four-cycle table through the first pairing.
The lifting option counts marked radicals, checks the isogeny on
four-torsion, tests orthogonal reduction on 64 forms and evaluates
the inertia differences through five pairs. It also checks
the graph gluing argument on all labelled graphs through five vertices.
The higher pairings
on curves and their conductor distribution use written proofs.

### Where to challenge the argument

- **Does the comparison preserve the marking?** In Theorem H check
  the adjoint and the ambiguity in the orthogonal lifts. At each
  reduction the previous forms on the two twists omit the latest
  quadratic factor. Check that the translation fixes these forms
  and reverses the chosen sign on the restriction of scalars.
  Audit Morgan's local terms at all excluded primes and take each
  conductor limit before enlarging the prime set. In P14 check the
  uniformity as the pairs move, the common abelian subgroup for
  the two Frobenius classes and the exceptional character at the
  central commutator. For zero wedges
  check the self-dual code on the enlarged list of graph curves,
  then the local conditions at the added vertices and at the
  reference primes. For P14.a check the separate inertia actions
  despite the shared reference prime, and the missing variable
  in each weight after Cauchy–Schwarz. The comparisons determine
  differences. The individual second pairing on prime twists and
  semistable prescription remain open here.
- **Which lattice?** Sections 19.1 and 19.2 now use one projection
  argument. Check the direction of the quotient inequality in
  Česnavičius, Proposition 3.15, then the dual lattice after projection.
  The twist projector has a scalar denominator. The new sign projector
  uses the inertia generator. Modular symbols give exponents (1,1,3,3)
  at 431 and (2,2,4,4) at 3879. They do not measure the Néron lattice
  directly. For the squarefree construction also check that the two
  surviving embeddings belong to one rational orbit.
- **Which precision?** In §15.3 retain both torsion summands before
  evaluation. Check the half-integral valuation on the quadratic
  embeddings when the elliptic depth is two. At 13361 both signs
  agree with a weak old system at 2 and 3 modulo 64. At 19 their
  coefficient is 35 and the old value is 3. The tests use separate
  lower-order and raised-symbol calculations. The law for the two
  depths uses a joint Chebotarev argument after fixing ray classes.
  A single orbit on each entire sign space remains open.
- **Where is the lower bound used?** Check that weight lowering in
  Theorem 2.11 supplies the coefficient algebra needed for Theorem 6.2.
  In Theorem C check the fixed-character sequence on the Tate lattice
  and the scalar condition taken first. Check that the signed argument
  uses freeness on the two outside terms before fixing another sign.
  In Theorem E
  check the Frobenius lift in a possibly ramified compositum, the
  three local defects and the cancellation of inertia at 631.

### Scope of the other checks

- The calculation over 354871 covers all 952 elements of the class
  field group for each orbit in the cyclic presentation. The polygon
  test uses four inert primes. The separate symbol calculation verifies
  Hilbert functions. It does not identify the marked kernel.
- In Chapter 10 the rotation characters and the ordinary mark determine
  the ideal of nonunit prime operators. The squarefree coefficient
  checks use indices 13, 377, 663 and 214555. Review the separation
  of the sign and dyadic factors at lower exponents.
- Sign counts at 5603 and 15947 use two spaces with the same residual
  projector. The sign-product checks are modulo two. The integral
  elementary divisors in Theorem D and the cotangent lengths in Chapter 15
  require the proofs. The internal sign checks at 4119 and 7279
  compare the four characteristic-zero ranks before reduction. Check
  the stabiliser splitting and its integral lift separately.
- The residue-field and dual resolution checks through degree four cover
  three dyadic parameter cuts, 212651 and both images at 5603. At 39221 the simultaneous new image has type three.
  At 17671 the image new at 41 has type nine. These image identifications
  use Theorem C and the one-prime lemma. At 39221 the checker tests
  all nine combinations of old, new and fixed-sign equations modulo two.
  Identifying the annihilator generators with inertia requires the proof.
- For P3.3 check the integral coefficient maps, the eigenlattice before reduction and the distinction between local Bocksteins and direct degree-two labels.
- For P3.4 check the real local condition, the map through the one allowed inertia character, and the derived dual in the Bockstein calculation. Check the two degree-one cokernel functionals and the strict trace-zero count. The action uses the classical quotient on the globally fixed determinant factor.
- For P3.5 audit the tame obstruction pairing, the attachment of the relative relations over the discrete dyadic base and the comparison of the two loop rings through degree two. The sign intersection leaves comparison with higher geometric operators open.
- For P13 check the count before strict conjugation, the contribution of a trivial real restriction, and the rank of the pushout test after changing the two lifts.
- For P12 check saturation on cohomology, the degeneracy basis at the old cut and the distinction between the Shimura quotient and the boundary. The compact estimate is a lower bound. It counts only the Shimura classes.
- For P11 check the Kummer conditions after projection to one place, parity for characters ramified at two, and the local signs at primes dividing both conductor and discriminant. Corank one leaves a divisible primary group possible.
- For P10 check that the framed matrix presentation captures all finite flat lifts, the precision claim for the Koszul comparison, and the change from fixed signs in Khare–Wintenberger to a variable unit and all signs. Check the adjoint Selmer condition on dual numbers separately. The second proof depends on patching through its sources.
- For P9 check descent of Fricke cohomology one genus variable at a time and the use of the genus norm in the negative integral sign image. Check the even coefficient cocycle in a rotation basis and the Nakayama step for the dyadic minors. The four symbol bounds are separate from the proof of integral equality.
- For P8 check localisation of the stabiliser pairing, the two end relations after rescaling, and regularity at every intermediate cut. Check the divided relation in the curve augmentation ideal, its transport from Hecke coordinates, the inertia half-traces and the Newton polygons. P8.3 needs the stated number of equations. The mark difference must be controlled to use triviality depth.
- For P7 check the tame projector and the ordinary quotient at odd primes, the trace socle argument and the orientation of local reciprocity. The dimensions in Kilford–Wiese are comparisons only.
- For Chapters 16–19 check the ramified coefficient lattices, the quadratic
  correction to the Selmer matrix and the refinement test for nonunits.
  For the conductor average in P6, check the two-prime cancellation,
  the uniform single-prime estimate and the parity test on the quotient
  by the divisible part. In P6.3 check the trace order on the positive sign,
  the quadratic slope at each added prime and the scalar ray bit. In P5.5 check the
  ramified unit calculation on the extra flat lift and the change of
  frame between the two split places. Check the cubic scalar character,
  the norm to the quadratic field, the Brandt projector and the fixed-field argument separately. The finite Selmer
  correction at 15947 leaves corank parity intact. The rank-zero sieve
  needs uniformity at square arguments and preservation of old local
  conditions. The certificate for 79 and 113 concerns a twist of conductor
  `431·79²·113²`. At `431·79·113` only the strict classes are verified.
- In Theorem 10.2 check the uniform divisor estimate near the square
  root and the transfer from quartic counts to radical layers. The
  second measure weights by the guaranteed dimension. The distribution
  of the remaining length is open.

### Predictions and controls

The prediction at 17831 is recorded in `3b880b410`, at 546431 in `8fbe53198fe78e87e76c0198d414ca0725a309f8`, and at 59471 in `1287312c9`.
The [83591 prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-83591) at `3bc0e35ce` concerns cubic vanishing. Its exact higher order used symbols.
The [97079 prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-97079) at `809c50f47` and the [degree-24 test](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#a-reciprocity-test-through-degree-six) at `6b1ccca8a` gave lengths 28 at 97079, 28 at 7327 and 32 at 175547 before symbols. The length 36 at 17677 was explained retrospectively.
See the [six symbol tests](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#separate-symbol-checks), [prime-level controls](../../research/arithmetic/HECKE_PRIME_DEPTH.md#replay-and-limits) and [defects at 2351](../../research/arithmetic/HECKE_PRIME_DEPTH.md#two-defects-at-2351).

### Earlier internal review of Theorems 7.10–7.12

The numbering here refers to the reviewed edition. Three separate AI readers worked from the PDF at `4b68aff85` and
public references without the repository proofs or checkers. This was
an internal audit of those statements. It gives no review of the companion on multiplication chains or of the rest of the paper.

* **Theorem 7.10.** No blocking gap found. The audit checked the
  scalar kernel under strict conjugacy, finite flat binary
  subquotients, the ordered product and recovery of weight one.
  The text now distinguishes coefficient Frobenius from squaring
  the form, following [Wiese, §2](https://arxiv.org/abs/1102.2302).
  [Wiese, Corollaries 4.2 and 4.4](https://arxiv.org/abs/math/0612318)
  uses the full maximal ideal for multiplicity. The multiplicity
  implication from weight one needs that occurrence at 2.
* **Corollary 7.11.** A separate reconstruction checked the two
  resolvents and regulator estimates, the theta identity at 67
  and the relative symbol cuts at 212651. The dimensions were
  35443, 58 and 32, with eight independent binary sign products.
  The text spells out the factorisation and index at 67.
  Khare–Wintenberger supplies weight two. The symbol test
  at 212651 supplied the weight-one input in that version.
  The current Theorem 14.4 gives a field argument as well.
* **Theorem 7.12.** The Hilbert reader checked the units, the two
  inertia rows, the crystalline lattice argument and the definite
  calculation with 672 orbits. The rank of the Fricke shift depends
  on the module. The reader found rank two by the permutation
  action. The retained checker recovers it from two good-prime
  rows. Rank one refers to multiplication on the regular special
  fibre. Both ranks rule out freeness. No identification of
  lattices is used.

## Results and evidence

The first column uses the current chapters and appendices.
Older supporting notes may cite earlier editions. Use the linked argument
and the level index in Appendix E to match a calculation to its inputs.

| Chapter | Argument | Reproducible part |
|---|---|---|
| 2 | [Residual sign criterion and its cubic specialisation](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) | [Five theta series at 67 and auxiliary prime checks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 2 | [Residual representations, higher weights and exact divisors](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) | The failure of the implication in characteristic three uses the same polynomial at 67. |
| 2, 3 | [Twists, the dihedral quotient and the elementary case](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md) | [Field examples](../../research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py) |
| 2 | [Opposite signs and the non-dihedral application](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#common-reductions-of-opposite-signs) | [Level 127, both signs and the integral index](../../research/arithmetic/hecke-slice-profiles/replay/check_fricke_127.py) |
| 2, 5, 9 | [Fricke quotient, normal form and conductor](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-fricke-quotient) | [Fricke ranks and conductor quotient](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py) |
| 2 | [Weight lowering by Fricke](../../research/arithmetic/HECKE_DYADIC_CLASS.md#fricke-cancellation-and-survival) | [Field inputs at 546431](../../research/arithmetic/hecke-slice-profiles/replay/check_fricke_546431.py) |
| 2 | [Weight lowering at 14351](../../research/arithmetic/HECKE_DYADIC_CLASS.md#supersingular-correction-at-14351) | [Two isogeny correspondences](../../research/arithmetic/hecke-slice-profiles/replay/check_supersingular_14351.py) |
| 3 | [Trace ring, flatness and local equations](../../research/arithmetic/HECKE_SLICE_PROFILES.md) | [Field rows, signs and relation ranks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 3 | [Completeness of the reciprocity tests](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#completeness-of-the-reciprocity-tests) | [Binary search for the two rows](../../research/arithmetic/hecke-slice-profiles/replay/synthesize_reciprocity_231519.py) |
| 3 | [Dyadic contact](../../research/arithmetic/HECKE_PRIME_DEPTH.md#dyadic-contact) | Local theorem and a two-variable counterexample |
| 3, 8 | [Tame markings and the integral order at 7223](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparison-at-7223) | [Primary spaces and products from full homology](../../research/arithmetic/hecke-slice-profiles/replay/check_7223_symbols.py) |
| 3, 7, 9 | [Unit patterns and the tensor bound](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md#the-unit-patterns-and-the-tensor-bound) · [A length criterion at index two](../../research/arithmetic/HECKE_DYADIC_CLASS.md#index-two-in-a-cyclic-group) | [Field checks and prediction inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_residue_patterns.py) |
| 4 | [Integral deformation comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) | Written proof |
| 4 | [Integral order and defect](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Divided multiplication](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_defect.py) |
| 4 | [Integral Hilbert comparison and prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Field and quaternion calculations at norm 40289](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_40289.py) |
| 4, D (P10) | [Minimal lifting at two](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#minimal-lifting-at-two) | [Local basis and three classes](hecke-companion.pdf#page=69) · [Nonsolvable images](hecke-companion.pdf#page=71) |
| 4, D (P9) | [Minimal dihedral comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#minimal-dihedral-comparison-at-arbitrary-odd-order) | [Four reflection fields and symbol bounds](../../research/arithmetic/hecke-slice-profiles/replay/check_minimal_dihedral.py) |
| 4, D (P8) | [Two chains at Hilbert prime level](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#two-chains-at-hilbert-prime-level) | [Unit pencils, definite modules and integral products](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_primes.py) |
| 4 | [Squarefree old quotient and repeated roots](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-each-prime-once) | [431, 5603 and 15947](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) |
| 5, 10 | [Squarefree levels and prime-level cotangent directions](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) | [Arithmetic examples](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_directions.py) |
| 5, B, 9 | [Prime-level depth, limitations and prediction](../../research/arithmetic/HECKE_PRIME_DEPTH.md) | [431, 2351 and 5791 fields](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py) · [59471 field](../../research/arithmetic/hecke-slice-profiles/replay/check_59471_field.py) · [59471 symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_59471_symbols.py) · [Twelve Hilbert symbols and 77 stored depths](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_sample.py) |
| 5 | [The extra finite flat lift](../../research/arithmetic/HECKE_PRIME_DEPTH.md#one-further-finite-flat-lift) | Written proof for the two specified families |
| 5 | [The fourth reading at 10487](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-fourth-reading-at-10487) | [Sextic field, dyadic corrections and norm at 10487](../../research/arithmetic/hecke-slice-profiles/replay/check_10487_field.py) |
| 5, 10 | [Distribution at a repeated root](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#distribution-at-a-repeated-root) | [Field and relative norm](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_field.py) · [Held-out symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_symbols.py) |
| 5, D (P2) | [Degree-24 test](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py) | Four fields through degree six, including two new predictions |
| 5, D (P2) | [Four further fields](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_primes.py) | [Upper symbols and the radical cube](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_symbols.py) |
| 5, D (P1) | [Multiplicity, cubic obstruction and integral comparison at 3407 and 83591](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407) | [Field tests](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_parity.py) · [Products and four chains](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_chains.py) |
| 5 | [The sign orders and Wiles defect](../../research/arithmetic/HECKE_PRIME_DEPTH.md#wiles-defect-at-every-prime-depth) | [Two defects at 2351](../../research/arithmetic/hecke-slice-profiles/replay/check_wiles_2351.py) |
| 5, D (P3) | [The derived Hecke index](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-wiles-defect-on-group-cohomology) | [Three ordinary coefficients at 2351](../../research/arithmetic/hecke-slice-profiles/replay/check_derived_2351.py) |
| D (P3.5) | [Real restriction and the signed lattice](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-real-contribution-after-fixing-the-determinant) | [Relative tangent and bar operator](hecke-companion.pdf#page=28) · [Four operations at 431](../../research/arithmetic/hecke-slice-profiles/replay/check_real_sign_431.py) |
| 5, 11 | [Full type and multiplicity](../../research/arithmetic/HECKE_PRIME_DEPTH.md#full-type-and-multiplicity) · [Raised socle](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-full-socle-at-a-repeated-root) | [Two prime-level boundaries](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_boundaries.py) |
| 5, B | [Two prime-level controls](../../research/arithmetic/HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351) | [Field and sign-plus symbol checks, also including 6527](../../research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py) |
| 5, 14 | [Multiplicity from the splitting field](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#multiplicity-from-the-splitting-field) | [Seventeen quintics](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) |
| 6, B | The two matrices are dual to the local quadratic quotients | [Named operators and all products](../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py) · [4481](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz) · [11321](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz) |
| 6 | [One higher cyclic factor](../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md) | [Field checks and a separate witness at 38519](../../research/arithmetic/hecke-slice-profiles/replay/check_one_cyclic_factor.py) |
| 6 | [Reconstruction for arbitrary dyadic class](../../research/arithmetic/HECKE_DYADIC_CLASS.md#reconstruction-in-every-position) | [Field-only calculation at 893751](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-mixed-dyadic-class-at-893751) |
| 6 | [Transfer from marked finite quotients](../../research/arithmetic/HECKE_DYADIC_CLASS.md#transfer-from-marked-finite-quotients) | The larger quotient uses two elementary abelian steps and the local map at 2. |
| 6, 7 | [Cyclic classification and its limit](../../research/arithmetic/HECKE_DYADIC_CLASS.md#geometric-classification-and-its-limit) | [Relative norm inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| 6 | [Odd order class characters](../../research/arithmetic/HECKE_DYADIC_CLASS.md#odd-order-class-characters) · [the prediction at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-seven-prediction-at-17831) | [Field inputs for the four dihedral blocks](../../research/arithmetic/hecke-slice-profiles/replay/check_dihedral_fields.py) |
| 6, A | [Arithmetic and symbols at 354871](../../research/arithmetic/HECKE_DYADIC_CLASS.md#two-characters-at-354871) | [Field](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py) · [symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_354871_symbols.py) |
| 7 | [Thirteen class characters at one prime](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#certifying-large-embedding-dimension-by-residue-symbols) | [Integer certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_fourteen.py) |
| 7, 9 | [Mixed power, integral comparison and tensor indecomposability](../../research/arithmetic/HECKE_MIXED_PRODUCT.md) | [field checker](../../research/arithmetic/hecke-slice-profiles/replay/check_field_26855.py) · [prediction](../../research/arithmetic/hecke-slice-profiles/data/pilot/prediction_26855.json) |
| 7 | [Multiplication on the dihedral kernel](../../research/arithmetic/HECKE_MIXED_PRODUCT.md#multiplication-on-the-dihedral-kernel) | [Sextic field and abstract algebra checks](../../research/arithmetic/hecke-slice-profiles/replay/check_kernel_26855.py) |
| 7 | [Two cyclic factors](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md) | [Field checks at 26855, 165783 and 231519](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| 7 | [Recovering the dyadic restrictions](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#recovering-the-dyadic-restrictions) | [Matched fields and products](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| 7, 10 | [Prime densities and least fields](../../research/arithmetic/HECKE_DYADIC_CLASS.md#prime-densities-of-squared-traces) | [All 952 Frobenius elements in both orbits](../../research/arithmetic/hecke-slice-profiles/replay/check_354871_ranks.py) |
| 8, 10 | [Inert traces and joint ranks](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-inert-trace-ideal) | [Moving pairs and character readings at 354871](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py) |
| 8 | [One difference](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-first-difference-with-the-tangent-data-fixed) · [independent commutators](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#independent-commutators-with-the-abelian-readings-fixed) · [the whole product](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-least-field-for-the-whole-product) | [Cubic marks](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_marks.py) · [independent readings](../../research/arithmetic/hecke-slice-profiles/replay/check_independent_flips.py) |
| 8 | [The top layer at 345991](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-top-layer-at-345991) | [Two-operator certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_345991.py) · [input masks](../../research/arithmetic/hecke-slice-profiles/replay/masks_345991.txt) · [norm counter](../../research/arithmetic/hecke-slice-profiles/replay/theta_345991.cpp) |
| 8 | [A square in a cyclic direct factor](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-square-in-a-cyclic-direct-factor) | [Field inputs at 433223](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_complement.py) |
| 9 | [Ramified class criterion](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#inertia-and-the-conductor) | [3431 and 13823](../../research/arithmetic/hecke-slice-profiles/replay/check_ramified_classes.py) |
| 9 | [Level 14351 and the three index-two tables](../../research/arithmetic/HECKE_DYADIC_CLASS.md#level-14351) | [Field and theta certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_14351.py) · [separate comparison on stored tables](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py) |
| 10 | [Statistics across cubic blocks](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#statistics-of-the-sign-bound-and-the-radical-layers) | Cubic and quartic counts, written proof |
| 10 | [Fourier support from the prime depth](../../research/arithmetic/HECKE_PRIME_DEPTH.md#fourier-support-from-the-prime-depth) | [Squarefree indices and quartic fields](../../research/arithmetic/hecke-slice-profiles/replay/check_fourier_support.py) |
| 11, 14 | [Integral cohomology](../../research/arithmetic/HECKE_PRIME_DEPTH.md#integral-cohomology-and-the-full-ideal) | [Module and radical powers at 39221](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) and the Shimura enumeration in the note |
| 11 | [Simultaneous level raising](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#simultaneous-level-raising-and-multiplicity) | [Scalar and simultaneous new quotients](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) |
| 12 | [Changing ramification at several primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#changing-ramification-at-several-primes) | [One-prime inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_ramification_7.py) · [the level-67 coefficients for the square](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 12 | [Integral sign control and dual restriction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-specialisation-and-dual-restriction) | At 37087 and 11 the sign controls the lattice but the dual unit class survives. |
| 12 | [Class characters and auxiliary primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#class-characters-and-auxiliary-primes) | [Class columns and sign primes at 37087 and 36191](../../research/arithmetic/hecke-slice-profiles/replay/check_separate_primes.py) |
| 13, P10.c | [Three resolutions at minimal level](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#three-resolutions-at-minimal-level) | [Residue-field and dual free covers](../../research/arithmetic/hecke-slice-profiles/replay/check_hecke_betti.py) |
| 13 | [Added signs](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-congruences-for-the-added-signs), [prime depths](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-series-at-every-prime-depth) and [residue-field series](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#residue-field-resolutions-at-212651) | [First four free covers on symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_hecke_betti.py) |
| 13 | [Integral sign lattice](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-integral-sign-lattice) | [Product ranks at three levels](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#checking-the-sign-products-on-relative-symbols) |
| 14 | [Integral A5 comparisons and replay](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparisons-at-67-and-212651) | [Two degree-15 sieves and the 212651 sign test](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_integral.py) · [ordinary root at 67](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 14, P13 | [Class groups and embedding dimension](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#class-groups-and-embedding-dimension) | [Cohomology and the two-involution test](hecke-companion.pdf#page=81) |
| 14, D (P1) | [Prime-level growth](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prime-level-growth-for-a-fixed-icosahedral-image) | Written proofs P1.5–P1.8 and the [seventeen fields](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) of Corollary 14.5 |
| 14 | [Unbounded cotangent dimension](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#unbounded-cotangent-dimension-at-fixed-icosahedral-image) and [integral comparison at a transvection](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-a-prime-with-transvection-frobenius) | [Single raises and the joint test at 631 and 3319](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py) |
| 15 | [Two independent congruence depths](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines) | [Four eigenlines](../../research/arithmetic/hecke-slice-profiles/replay/check_431_signs.py) and [the old order](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py) |
| 15 | [Wiles defect of the raised lines](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#wiles-defect-on-the-two-new-lines) | Written proof using the integral sign lattice |
| 15 | [Signs after removing oldforms](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#newforms-with-opposite-root-numbers) | [Local lines and global degrees at 5603, sign ranks at 15947](../../research/arithmetic/hecke-slice-profiles/replay/check_431_signs.py) |
| 16 | [Selmer ranks with scalar restriction at two](../../research/arithmetic/HECKE_PRIME_DEPTH.md#selmer-ranks-with-scalar-restriction-at-two) | [Local lines and cubic descent](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 17 | [Successive primes](../../research/arithmetic/HECKE_PRIME_DEPTH.md#selmer-ranks-under-successive-prime-selection) | [Binary borders and prime counts at 431](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 14, D (P7) | [The ordinary unit at odd primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-ordinary-unit-at-odd-primes) | [Two inertia planes and six quadratic relations](../../research/arithmetic/hecke-slice-profiles/replay/check_odd_mark.py) |
| 17, D (P6) | [Selmer ranks in conductor order](../../research/arithmetic/HECKE_PRIME_DEPTH.md#selmer-ranks-in-conductor-order) | Written proof with separate estimates for one prime and two primes |
| 17, D (P6.3) | [Parity at smaller inertia depth](../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-parity-frequency-from-dyadic-readings) | [Field rows, projectors and finite counts](../../research/arithmetic/hecke-slice-profiles/replay/check_parity_frequency.py) |
| 17 | [Graphs from ranks](../../research/arithmetic/HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks) | [Cycle, all subsets and diagonal at 7](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 18 | [Simultaneous pairings](../../research/arithmetic/HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings) and [graph kernels](../../research/arithmetic/HECKE_PRIME_DEPTH.md#graph-kernels-at-rank-zero) | [Pairings on the four-cycle](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 18, P14 | [Higher pairings](../../research/arithmetic/HECKE_PRIME_DEPTH.md#marked-higher-pairings-in-conductor-order) and [prescribed flags](../../research/arithmetic/HECKE_PRIME_DEPTH.md#prescribed-flags-in-the-primary-group) | [Orthogonal lifts and the uniform count](../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-fixed-number-of-twisting-primes) |
| 18, P14.a | [The limits of prime labels](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels) | [Independent translations and labels on proper subproducts](hecke-companion.pdf#page=85) |
| 17, D (P11) | [Twist ranks at a degree-one place](../../research/arithmetic/HECKE_PRIME_DEPTH.md#quadratic-twists-at-a-degree-one-place) | [Smith’s module conditions, joint signs and the rank-one boundary](hecke-companion.pdf#page=75) |
| 18 | [Rank zero and Sha](../../research/arithmetic/HECKE_PRIME_DEPTH.md#rank-zero-after-bounded-extra-ramification) | [Two pairs and central values](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 19 | [Finite parity](../../research/arithmetic/HECKE_PRIME_DEPTH.md#finite-selmer-parity-and-the-depth-of-inertia) | [Lines, signs and winding symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 20 | [Semistable Manin quotients](../../research/arithmetic/HECKE_PRIME_DEPTH.md#semistable-quotients-with-even-manin-index) | [Cubic, elliptic seed and orbit of degree 106](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py) |
| 19, D (P5) | [Rank zero at squarefree levels](../../research/arithmetic/HECKE_PRIME_DEPTH.md#rank-zero-at-squarefree-levels) | [Two positive sign spaces at 7327 and 20257](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 19, D (P5.5) | [Depth and primary groups on one orbit](../../research/arithmetic/HECKE_PRIME_DEPTH.md#depth-and-primary-groups-on-one-orbit) | [Three tests in degree 24](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py) · [Upper bound at 918461](../../research/arithmetic/hecke-slice-profiles/replay/check_918461_symbols.py) · [One sign space](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py) |
| 20, P4.g | [Manin index four at 1319](../../research/arithmetic/HECKE_PRIME_DEPTH.md#manin-index-four-at-prime-level) | [Regular lattice, path lattice and local factors](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_1319.py) |
| 20 | [Four-torsion criterion](../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-four-torsion-test-for-the-manin-index) | [Proof and binary test](hecke-companion.pdf#page=31) and a local enumeration in the linked note |
| 20, D (P4) | [The Manin index and the connected lattice](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-manin-index-and-the-connected-lattice) | Written proofs P4.1–P4.6. The applications use the existing 431 and semistable calculations. |
| 20 | [The Manin index at 431 and its quadratic twists](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-manin-index-at-431-and-its-quadratic-twists) | [Integral order and elliptic projectors](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py) |
| B, D (P3) | [Symbols, the boundary and the derived action at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-symbol-pencil-at-17831) · [group cohomology](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-full-derived-hecke-image-on-group-cohomology) | [Plus symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py) |
| C | [Lifting the zero at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#lifting-the-zero-at-231519) | [Projected finite system and one-unit norm test](../../research/arithmetic/hecke-slice-profiles/replay/check_lift_231519.py) |
| C | [Reciprocity at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#reciprocity-at-231519) | [Reciprocity checker](../../research/arithmetic/hecke-slice-profiles/replay/check_reciprocity_231519.py) |
| C | [Full presentation at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#the-presentation-at-231519) | [Level readings and orientation](../../research/arithmetic/hecke-slice-profiles/replay/check_powers_231519.py) |
| D (P1) | [Testing more than one direction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#testing-more-than-one-direction-at-prime-level) | [Seventeen field tests and the three chains at 169019](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) |

## Companion data for Chapter 9

The paper uses the existing machine-readable tables in this checkout.
The [153 complete multiplication tables](../../research/arithmetic/hecke-slice-profiles/data/decoded_gf2_lexdesc.json)
are decoded from [parsed records](../../research/arithmetic/hecke-slice-profiles/data/records.json)
using the [decoder](../../research/arithmetic/hecke-slice-profiles/src/decode2.py).
The [22 certificates](../../research/arithmetic/hecke-slice-profiles/data/singular_factor_certificates.json)
pair square-zero ideals with matching functionals. The [stored profiles](../../research/arithmetic/hecke-slice-profiles/data/profiles_gf2.json)
cover 142 tables of length at most 26. The source archive is not bundled.
The rank statements refer to the decoded algebras. Establishing the original
encoding and the modular origin of every table by independent replay remains open.

## Reproduction and review

The manuscript build command is in [metadata.json](metadata.json). Build the main PDF first. In the same directory, with its auxiliary file still present, build the second PDF from the same source.

    SOURCE_DATE_EPOCH=1797638400 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=hecke-companion main.tex

From the repository root, the following commands reproduce the companion checks. The recorded environment includes SageMath 10.9, Python 3.12 and PARI/GP 2.15.4. The order-17 calculation also uses python-flint, and the 345991 theta check uses C++17 and OpenMP.

```sh
cd research/arithmetic/hecke-slice-profiles
python3 replay/check_sign_freeness.py
python3 replay/check_minimal_dihedral.py
python3 replay/check_odd_mark.py
sage -python replay/check_hecke_betti.py
sage -python replay/check_a5_integral.py
sage -python replay/check_a5_integral.py --symbols
sage -python replay/check_a5_readings.py
sage -python replay/check_a5_readings.py --symbols
sage -python replay/check_a5_transvection.py
sage -python replay/check_hilbert_40289.py
sage -python replay/check_hilbert_primes.py
sage -python replay/check_hilbert_defect.py
python3 replay/check_10487_field.py
python3 replay/check_7223_symbols.py
python3 replay/check_cubic_marks.py
python3 replay/check_cubic_marks.py --symbols
python3 replay/check_independent_flips.py
python3 replay/check_raised_depth.py
python3 replay/check_raised_reciprocity.py
python3 replay/check_raised_reciprocity.py --single-orbit
sage -python replay/check_deep_symbols.py
sage -python replay/check_354871_symbols.py
python3 replay/check_squarefree_431.py
python3 replay/check_431_signs.py
python3 replay/check_431_signs.py --depths
python3 replay/check_manin_431.py --symbols --semistable
python3 replay/check_manin_1319.py --screen
python3 replay/check_selmer_line.py
python3 replay/check_selmer_line.py --parity
python3 replay/check_parity_frequency.py
python3 replay/check_selmer_line.py --semistable
python3 replay/check_selmer_line.py --sha
python3 replay/check_selmer_line.py --pairings
python3 replay/check_selmer_line.py --lifting
python3 replay/check_selmer_line.py --transitions
python3 replay/check_selmer_line.py --graph 0101,1010,0101,1010
python3 replay/check_431_signs.py --new  # same sign counts via msnew, allow 16 GiB
python3 replay/check_431_raises_field.py
sage -python replay/check_431_raises_symbols.py
sage -python replay/check_918461_symbols.py
python3 replay/check_raised_primes.py
sage -python replay/check_raised_symbols.py
python3 replay/check_ramified_classes.py
python3 replay/check_fricke_127.py
python3 replay/check_opening_operators.py
python3 replay/check_genus_splitting.py
python3 replay/check_one_cyclic_factor.py
python3 replay/check_ramification_7.py
python3 replay/check_separate_primes.py
python3 check_slice_profiles.py
python3 replay/check_field_26855.py
python3 replay/check_kernel_26855.py
python3 replay/check_dyadic_position.py
python3 replay/check_two_factors.py
python3 replay/check_reciprocity_231519.py
python3 replay/synthesize_reciprocity_231519.py
python3 replay/check_lift_231519.py
python3 replay/check_powers_231519.py
python3 replay/check_residue_patterns.py
python3 replay/check_dihedral_fields.py
python3 replay/check_order17_orbits.py
python3 replay/check_354871_ranks.py
python3 replay/check_17831_symbols.py
python3 replay/check_prime_directions.py
python3 replay/check_prime_fourteen.py
python3 replay/check_prime_depth.py
python3 replay/check_fourier_support.py
python3 replay/check_cubic_parity.py
python3 replay/check_cubic_chains.py
python3 replay/check_prime_boundaries.py
python3 replay/check_prime_sample.py
python3 replay/check_59471_field.py
python3 replay/check_59471_symbols.py
python3 replay/check_index_two_14351.py
python3 replay/check_supersingular_14351.py
python3 replay/check_index_two_345991.py
python3 replay/check_index_two_complement.py
python3 replay/check_fricke_546431.py
python3 replay/check_index_two_tables.py
```

The sign-plus symbol calculation at 17831 gives ranks 6 and 6 over
the binary field, with pencil ranks 6, 6, 6, 3, 6, 6, 6. Each rank over
the trace field is one third of the binary rank. The symbol checker
at 7223 shares the path and linear algebra routines of the 59471
checker. Earlier negative controls rejected an altered norm and a
false vanishing assertion. At 13823 the conductor calculation uses
a stored table. The 14351 operators were selected using the table
before a separate theta check. The default survey checks all top
ranks and recomputes 134 of the 142 stored distributions. Use the
full flag for the remaining eight.

PARI's `nfisisom` verified that the two polynomial pairs at 5791 and 2351 describe the same respective fields. In the alternate generators used by the existing dyadic-position checker, the roots for the paper's polynomials are \((-x^2+x+10)/8\) and \((-x^2-2x+24)/16\), respectively. The earlier extrapolations of length 10 at both levels failed.

To reproduce the two real-cubic regular actions from modular symbols in a fresh directory, use the following commands from the profile directory.

```sh
work=$(mktemp -d)
mkdir -p "$work/replay"
cp replay/{hecke_vectors.gp,hecke_lattice.gp,ms_tables.py,run_replay.sh} "$work/replay/"
cp check_slice_profiles.py "$work/"
for spec in "4481 3" "11321 12"; do
  read -r level parts <<< "$spec"
  bash "$work/replay/run_replay.sh" "$level" "$parts" "$work/stage_$level" 1
  for file in "hecke_mod2_$level.json.gz" "ms_replay_$level.json"; do
    cmp "$work/data/replay/$file" "data/replay/$file"
  done
done
```
