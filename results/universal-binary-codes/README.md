# Universal Binary Codes in One Modular Form

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.12589v1) · 30 December 2026 · [Deposited files](published/)

[Current PDF](paper.pdf) · [LaTeX source](main.tex) · [Source and supplement](source.zip) · [Literature review](LITERATURE.md) · [Reproduction instructions](REPRODUCE.md)

**Local revision · 1 January 2027** · 40 pages · Ready for mathematical review

The [31-page Hexagon edition](published/paper.pdf) covers linear codes, prime costs, matrix minors and the next coefficient bit. The local revision adds Sections 7.4–7.8 on nonlinear codes, Gray images and two-primary groups. The review record below describes the local revision.

Theorem 1.1 constructs uniform binary linear codes by reading a single bit
per coordinate with a common moving prime. It determines two separate
minima in this model. Section 4 gives explicit primes for a Hamming code.
Lemma 4.2 marks the complement coset, giving the general lower bound
$m(k,2)\ge n_2(k+1,k)-1$. Proposition 4.3 gives direct proofs of
$m(10,2)=29$, $m(11,2)\ge32$ and $m(12,2)\ge35$. The [table
comparison](LITERATURE.md#minimal-lengths-and-the-complement-coset)
covers dimensions 1–17, including the external inputs for 13, 14 and 17.

Theorem 4.4 determines when both minima can be attained together
through dimension ten. They coincide in dimensions four through eight.
At nine and ten the optimal factor limit costs one extra prime, or the
smallest pool costs two extra factors. A constant count is stricter.
In dimension six it costs one extra prime. In dimension nine the
constant-count minimum is 27 or 28. For dimensions zero or one modulo
four, starting at four, the criterion for the optimal limit is the
presence of enough independent lines. Proposition C.1 gives a rank
test for both questions in every dimension at least eight.
[Prime lists and support selection](pools.py) and the [finite
exclusions](joint.cpp) accompany the proofs.

Section 6 and Appendix A prove the arithmetic input in terms of negative
twist ratios at conductor 431.

Section 7 reads a binary matrix and all its minors on the same primes.
It gives a uniform Grassmannian law and a formula for the simultaneous
2-Selmer dimensions, including the contribution from edges between
moving vertices. Theorem 7.4 proves the full edge law with a common
prime bound for fixed dimensions and progressions. Sections 7.1–7.7 require
no other manuscript from this project.

[Corollary 7.5](paper.pdf#page=16) reads any Boolean map by imposing
affine conditions on the entries of the matrix. Each output coordinate
uses one normalized coefficient bit of the same form. With just the
off-diagonal entries of a two by two matrix set to zero we get
$(x,y,xy)$, uniform on $000,010,100,111$. In general the mass of a word
is its number of preimages divided by $2^k$. Exactly the nonempty
binary sets of power-of-two size admit a uniform law in this model.

[Theorem 7.6](paper.pdf#page=17) treats $N=2^k$ words of unrestricted
length. The separate worst-case costs have orders $N$ for the total
number of fixed and moving primes and $\sqrt{N/k}$ for the maximum
number of prime factors per reading. At the latter scale the logarithm
of the total prime count has order $\sqrt{Nk}$ in the worst case.
The [truth-table constructor](nonlinear.py) implements the small
determinants. These bounds leave the sizes of the primes and the
cost of finding admissible tuples uncontrolled.

[Proposition 7.7](paper.pdf#page=19) realizes all 256 words of the
Nordstrom–Robinson code with eight fixed and three moving primes or
six fixed and four moving primes. The restriction has density $2^{-15}$.
The maximum of five prime factors per index is sharp. At length 16
and distance six the size is optimal among all binary codes, twice
the upper bound for linear ones. The [prime replay](gray.py) also
transposes the first array and checks all 4,096 output bits directly
with fixed primes 17, 313, 233 and eight moving primes at most 947.
It can [export the tuples and coefficients](REPRODUCE.md#prime-witnesses).

[Theorem 7.8](paper.pdf#page=20) gives the least minor order
$1+\lfloor w/2\rfloor$ for either Gray bit when a generator column
has $w$ odd entries and the message digits are given. At quaternary
length $n=2^d$ with odd $d\ge5$, the best maximum orders over free
generator bases are $(d+1)/2$ for Kerdock and three for the
Preparata-like dual. The latter uses a basis of the extended Hamming
code with at most four incidences at each point. The separate optimal
total prime counts have orders $d$ and $\sqrt n$, respectively.
See the [family conventions](LITERATURE.md#gray-images-and-prime-costs).

[Theorem 7.9](paper.pdf#page=22) reads the word in two-Selmer
dimensions. A bit $b$ with a unit complementary minor gives dimension
$2(1-b)$ for every prime tuple. If each specified cell belongs to just
its own reading, fix the tuple and take one further common admissible
squarefree twist. The two-primary groups are trivial at the ones.
At the zeros they are independently $(\mathbb Z/2^j)^2$ with probability
$2^{-j}$ for each $j\ge1$. The joint law uses the
[marked pairing theorems](LITERATURE.md#selmer-dimensions-and-complete-two-primary-groups).
For the unmultiplied twist by −77,797,239 the two-primary group is
$(\mathbb Z/8)^2$. A [separate finite table](REPRODUCE.md#groups-of-twists)
uses extra valuation tests to achieve trivial groups and
$(\mathbb Z/2)^2$ across all 4,096 coordinates.

The [one-prime application](../../research/arithmetic/HECKE_SHA_TABLES.md)
prepares every word together. The 2,048 exponents at the zero positions
can be assigned simultaneously up to a fixed height, with positive
upper density for each assignment. The note treats the additional
hypothesis needed for its finite whole-group examples separately.

Section 8 asks what can be read when the first bit vanishes at every
prime. Theorem 8.1 reads every binary linear code from the next bit of each coefficient
with no reference correction. Every output is a codeword. The law is
uniform on the three quarters of admissible primes meeting at least one
of two designated vertices. The three-coordinate parity code makes
that fraction sharp for selection by adjacency rows and congruences.
Without selection the law is seven eighths uniform and one eighth a
point mass at zero. The new construction uses h + 2 + m(h,2) fixed
primes and exactly 2h + 2 factors per reading for h at least two.

[Theorem 3.2 of the companion paper](../prescribing-sha/paper.pdf#page=7)
uses the same kernel lines to realize uniform words directly in
Cassels–Tate pairing bits. With extra fixed primes one can prescribe
any affine translate without constant coordinates, including opposite
bits at two copies of a column. The proof and [checked parity
example](../prescribing-sha/REPRODUCE.md) are in that paper.

## Verification and review

The current PDF has 40 pages. The [metadata](metadata.json) pins the
edition and supplement.

### Two-primary groups, 1 January 2027

* **Proof and sources.** Checked the simultaneous marked spaces,
  independent exterior coordinates, the length correction with and
  without the prime 3, conductor order, fixed-factor range and tail
  bound. Requiring the same height at each zero would weight words
  by their number of zeros. The copied and toggled readings in
  Section 7.8 make this count constant. The multiplier limit is
  taken before the input prime limits.
* **PDF-only reading.** A fresh isolated Codex reader received just
  the 39-page PDF with SHA-256
  `3ce0d495a33ede503e912af4638aed4d79dde2e48db26c3841f13850af5cc65e`
  and the five reader questions. It described the linear and
  nonlinear code constructions, the two-primary law and the next
  bit. It traced the reductions from matchings through minors to
  the exterior-square injection. It identified the ordinary comparison
  in Appendix A and the marked pairing input to Theorem 7.9 as the
  main difficulties. It distinguished the unique-cell condition,
  the order of the limits, the finite witnesses and the cost model.
  It could not check the precise hypotheses of the external pairing
  results or Kato's normalization or replay the programs from the PDF.
* **Final edition.** In response, the proof now states the applicable
  hypotheses, the ordering and the lifting rule of Volume IV and
  derives the cyclic orders explicitly. Rechecked the affected pages
  and all 40 rendered pages including 31 references. A clean extraction
  reproduced the PDF and both CSV exports byte for byte with no TeX
  box, citation or reference warnings. The extracted binary pool,
  next-bit, nonlinear and Gray checks passed. Direct lattice counts
  at 190 distinct indices and GP descent on each agree for all 256
  words of the extra table. At −77,797,239 the first pairing vanishes.
  The higher exponent follows from the length argument, beyond what
  the descent checks. No odd-primary law is asserted.

### Gray readings, 1 January 2027

* **Proof and sources.** Checked the [quaternary conventions and prior
  arguments](LITERATURE.md#gray-images-and-prime-costs), the ordering
  of all eight parity minors, and the spare cell in both arrays.
  Rechecked the distance polynomial, the kernel-vector and isotropic
  dimension bounds, the pivot lift, the two lists of spare pairs and
  the induced path minors. The family order lower bounds refer to the
  given generator digits. The counting lower bounds on total primes
  also cover other uniform labellings.
* **PDF-only reading.** An isolated Codex reader received just the
  37-page PDF with SHA-256
  `a87840e9666764e3f7351d330e399a9e9bbff9931ed1e7b55f9fe4c4c5442b4d`
  and the five reader questions. It identified the separate linear
  optima, the joint and nonlinear costs, the Gray constructions and
  the next-bit law. It traced the reductions through matching parity,
  uniform edges, blocking sets, determinants and pairings. It located
  the main difficulty in Theorem 6.1 and Appendix A, especially the
  degree comparison and local indices, with another in Lemmas 8.2–8.3.
  It distinguished affine conditioning, the qualification on Gray
  digits, the unresolved joint cost at nine, and the absence of prime
  height or effective density bounds. It found no specific contradiction.
  The PDF alone did not allow it to replay the computations, audit
  Kato's component and the pairing inputs or assess priority.
* **Final edition.** Added the Kumar and Cohn–Zhao attributions and
  clarified the induction. Inspected all rendered pages, in particular
  pp. 19–22 and the 30 references. The extracted archive rebuilt the
  PDF byte for byte with no box, citation or reference warnings.
  The extracted binary pool, next-bit and nonlinear checks passed.
  The [Gray replay](REPRODUCE.md#gray-readings) reproduced the
  witness table byte for byte. It tested both spare values, all
  32,640 pairwise distances, all 69,905 generator column and message
  pairs through four symbols, the plane bases through dimension ten
  and a length-64 Kerdock code and its quaternary dual. It checked
  the small prime pairs in three arrays and all 4,096 output readings
  directly for the three by eight transpose. These finite checks
  leave the general density and family results to the proofs.

### Nonlinear readings, 1 January 2027

* **Proof and sources.** Checked the [determinant constructions](LITERATURE.md#boolean-formulas-and-nonlinear-codes),
  terminal deletion, repeated labels and constants, the affine
  codimension and both directions of the uniform-support criterion.
  For the cost theorem, checked the code containing all truth tables
  as columns, the collision bound with redundant inputs, the Boolean
  substitution, the expansion of the first $2^h-1$ tree edges and the
  row count. The proof uses the matrix law in Theorem 7.1, with no
  restriction on the moving edges.
* **PDF-only reading.** An isolated Codex reader received just the
  33-page PDF with SHA-256
  `4f0c8ba51e19225d7705b359b864911543ef38f30f0ef1eb2be73fb6f2ee2d98`
  and the five reader questions. It identified the separate linear
  optima, nonlinear universality and cost bounds, and next-bit law.
  It traced the mechanism from matchings to minors, then to the
  shifted variables and random affine restriction. It located the
  hardest arithmetic comparison in Theorem 6.1 and Appendix A.3–A.6.
  It distinguished the affine selection, unrestricted lengths, prime
  size and density limits, and the gap at dimension nine. It found
  no specific error in Sections 7.4–7.5. The PDF alone did not allow
  it to audit the arithmetic references or replay the computations.
  On its suggestion Appendix C.4 now gives the dimension-six generator.
  Checked its columns against Chubenko and Kurz p. 13 and the replay.
* **Final edition.** Appendix B describes the added checker. A clean
  extraction rebuilt the PDF byte for byte with no box, citation or
  reference warnings. Inspected all pages, including the revised
  appendices and the 27 references. The extracted archive passed
  `python3 nonlinear.py`, `python3 pools.py --binary` and
  `python3 second.py`. The new checker covered every truth table on
  zero through four bits and the [specified larger cases](REPRODUCE.md#nonlinear-readings).
  The incorrect repeated-variable rule failed all four controls.
  These were binary checks. The unchanged arithmetic and C++ programs
  retain the earlier verification scope.

### Earlier internal checks, 29–30 December 2026

* **Scope and logic.** Checked the empty matching, zero and repeated
  coordinates, the two implications of the simplex test, inactive
  vertices in the hyperplane argument, the rank and maximum-weight
  bounds, the simultaneous probability estimate, both parities of the
  triple count and the four small dimensions. Universal through a
  dimension allows all finite lengths. The two minima need not hold
  together and there is no bound here on the size of the primes.
* **Arithmetic.** Checked the unit stabilizer at −3, both embedding
  orientations, the reference ratio, the common local quadratic form,
  vanishing at 3 and the cyclotomic intersection. Traced the degree,
  module, limit and specialization arguments in Appendix A separately.
  The height-one comparisons use bounded orders and the base comparison
  keeps both ordinary factors. The rational divisibility uses Kato
  17.4(2) only away from two. The [literature record](LITERATURE.md)
  identifies the inspected inputs and closest comparisons.
* **Finite evidence.** The self-contained [Sage program](verify.py)
  invokes the [GP script](symbols.gp). The checks in
  [REPRODUCE.md](REPRODUCE.md) passed after clean extraction, including
  the certified class group, explicit Hilbert matrix, 432 paths,
  37-class mass, nine ratio comparisons, twelve direct table entries,
  300 pair counts and 256 determinants. A copy with one incorrect
  modular-symbol difference was rejected. The programs adapt the
  existing 431 and universal-pool computations. They share inputs and
  mathematical reductions with the original code. The scripts do not
  independently prove the infinite statements.
* **Several primes.** Checked the two orders of density limits and
  the common-bound proof separately. The latter uses character
  separation on the splitting field, principal generators with a
  positive real embedding and the ninth moment over the cubic
  integer lattice. The GP checks include the three generators at two
  and a norm-one unit. The Sage checks include 27 direct coefficients,
  16,384 block ranks and 5,120 determinant identities. Altering the
  repeated-column coefficient from 8 to 12 in a test copy triggered
  the expected assertion. The Selmer dimensions use Section 6.
* **Minimal lengths.** Verified the two spans and both marker cosets,
  including dimension one. In the even subcode distinct columns allow
  at most one zero column. Both cases are covered. Checked the length-32
  polynomial, each weight identity by exact rational row reduction and
  the dimension-ten generator on 1,023 hyperplanes. Changing 2944 to
  2943 in a test copy failed at the expected identity. Replayed all
  17 comparisons. The length-41 exclusion is taken from Proposition 2
  of Bouyuklieva and Bouyukliev without repeating their enumeration.
  The length-35, dimension-17 exclusion is a table input. Its underlying
  preprint was unavailable. No claim of priority is made.
* **PDF-only reading.** An isolated Codex reviewer received just the
  21-page PDF with SHA-256
  `0b6d39fac9d50cfdaaed4d97125f7cd20450afa96036e003051b449ae6588d03`
  and the five reader questions. It identified the separate coding
  optima, the three direct marker results and the several-prime law.
  It traced matching expansion, the simplex test and forced columns to
  the pool result. It located the hardest step in Theorem 6.1 and
  Appendix A, and the common-bound estimate in Lemma 7.3. It noted the
  limits on simultaneous optimization and on the corank formula.
  It could not audit Kato's conventions, the outside exclusions,
  priority or the computational supplement from the PDF alone.
  It requested explicit mention of the fifth dual weight equation.
  The revised proof now states where it is used for both lengths.
  Rechecked the affected identities and pages in the final build.
* **Joint costs.** Checked the two endpoints of basis exchange, the
  rank criterion including extensions by two vertices and the zero
  reading, the maximum-weight argument, and the dependence on the
  residue class. Checked the five shortened codes, the excess orbit
  covers, the permutation tests and all three splits of a triple.
  The C++ replay eliminated 3,437,162 pairwise compatible triples.
  Removing one length-17 seed in a test copy failed the orbit check.
  Changing the helper 9 to 8 in dimension five failed the construction
  check. The Sage replay counted all 1,642 required pair coefficients
  and tested 4,128 readings across ten pools. It used the same three
  files as the clean extraction, compared byte for byte. The other
  replays ran from the extracted archive. Chubenko and Kurz supply
  the shortest lengths in dimensions five through nine and uniqueness at six.
  Their classification was not replayed.
* **PDF-only review of the joint bounds.** Two further isolated Codex
  readers each had only a compiled PDF and the reader questions.
  The first (SHA-256
  `09431c07bca7ef622998bc84db81647fdb007058713f85bde18a009040b7eb95`)
  identified the joint tradeoffs, the simplex and matching argument,
  the difficulty of Appendix A and the constant-count gap at nine.
  It found an omitted pair of disjoint weight-three differences in
  Appendix C.2. The revision excludes these by a second maximum word
  and checks the four-point groups separately in C++. The second
  reader (SHA-256
  `2ac3a25582f51652210d4df159ab3801b78b8a81a5f0c317651383f6cec5bc5c`)
  identified the separate costs, joint bounds, marker results and
  several-prime law, explained the forced columns, located the difficult
  steps in Appendices A and C and recognized the remaining limits.
  It reported no further specific error. Neither reader could verify
  the external inputs or replay the finite programs from the PDF.
* **Next bit.** Verified the plane test via the four-Selmer radical,
  the full translation action on a fixed row, and preservation of the
  actual pairing by comparing auxiliary insertions. The local argument
  at 431 uses the unramified quadratic extension. The proof at odd
  good places uses an unramified cocycle lift on Frobenius. The
  separate program second.py checked all 100,472 row and form pairs
  in dimensions two through four, and all 455 triples of distinct
  three-spaces in four dimensions. These are binary checks only.
* **PDF-only reading of Section 8.** Each isolated Codex reader received
  only a 31-page PDF and the five reader questions. The first read
  SHA-256 fcfe176962cc15fa3068e05005ee538e16ca4e9209e6585487a6b393f481599f.
  It found two errors. The global cochain need not be a local cocycle
  at a nonsplit good prime. Also a row killing a common plane can
  contract two of the three wedges differently. Revised Lemma 8.2
  and the last paragraph of Section 8 to use an unramified lift and
  the sum of three contractions on a binary line. The second read
  SHA-256 82f3f67a241e87ae877c1fe4f4fe8a0165df922c96cf28f7c75df9258caed193
  and reported no definite further error. Both identified the uniform
  coding and cost results, the matching and blocking-set mechanism,
  the new pairing argument and the main difficulty in Appendix A.
  They distinguished the restricted selection optimum and the open
  constant count at nine. Neither could check the external inputs or
  reproduce the computational evidence from the PDF. On the second
  reader's suggestion the final abstract names the parity code as
  witness to sharpness. Rechecked the abstract and rendered pages.
* **Build and layout.** The clean archive rebuild reproduced the PDF
  byte for byte. There were no unresolved references, citation or box
  warnings. Checked all rendered pages, the tables, appendix displays
  and the placement of the 25 bibliography entries.

The review is internal. There has been no independent replay, formal
verification or external human review.
Priorities for specialist review are the integral comparison in
Appendix A and the transfer from optimal embeddings to the normalized
theta coefficient. Further numerical joint minima from dimension eleven
and the constant-count choice between 27 and 28 primes at nine remain open here.
Open questions include the least total number of primes for the
Nordstrom–Robinson code, the minimum orders with arbitrary labellings
of the longer Gray images, and bounds with a prescribed minimum
selection density.
