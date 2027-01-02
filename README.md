# AI Math Research

Mathematical research by Roy van Rijn, developed with AI research assistants, especially OpenAI Codex. The papers below bring together written proofs, exact computations and Lean formalizations.

[Released and submitted papers](results/) · [Manuscripts in preparation](unpublished/) · [Research by topic](research/) · [How to cite](#how-to-cite)

## Released and submitted papers

Each title opens a guide to the result, its proof and its sources. The [catalogue](results/) lists public editions by date.

### Arithmetic geometry and modular forms

| Paper | Main result | Read |
|---|---|---|
| [Quantum Entanglement and Error Correction in Tate–Shafarevich Groups](results/quantum-entanglement-sha/) | Realizes the subsystem entropies of qubit stabilizer states through order-four multiplicities over one real quadratic field and recovers error weights and erasure fidelity. | [PDF](results/quantum-entanglement-sha/paper.pdf) · [Hexagon v3](https://hexagonmath.org/2701.00748v3) |
| [Elliptic Noether–Lefschetz classes and the pure cohomology of \(\mathcal A_g\) in degree \(2g-2\)](results/primitive-elliptic-periods/) | Determines the lowest weight cohomology in degree \(2g-2\) for every genus \(g\ge 2\) and proves Chow modularity in genera four and five. | [PDF](results/primitive-elliptic-periods/paper.pdf) · [Hexagon v1](https://hexagonmath.org/2701.00731v1) |
| [Exact growth of Brauer invariants of a fixed K3 surface](results/k3-brauer-growth/) | Determines the leading constants for geometric Brauer invariants and the arithmetic transcendental quotient over extensions of bounded degree. On the Fermat quartic over $\mathbb Q(\mu_8)$ the arithmetic maximum is $1/64$ of the geometric maximum. | [PDF](results/k3-brauer-growth/k3-brauer-growth.pdf) · [Hexagon v1](https://hexagonmath.org/2612.12599v1) |
| [Prescribing Two-Primary Tate–Shafarevich Groups with One Varying Prime](results/prescribing-sha/) | For twists of an elliptic curve of conductor 431, varying one common prime realizes prescribed pairs of cyclic two-primary factors simultaneously. The auxiliary primes depend on the chosen height bound. | [PDF](results/prescribing-sha/paper.pdf) · [Hexagon v1](https://hexagonmath.org/2612.12593v1) |
| [Universal Binary Codes in One Modular Form](results/universal-binary-codes/) | Reads every binary linear code uniformly from coefficients of one weight-$3/2$ cusp form by varying a single prime. Version 2 extends the construction to nonlinear codes and two-primary groups of elliptic curve twists. | [PDF](results/universal-binary-codes/paper.pdf) · [Hexagon v2](https://hexagonmath.org/2612.12589v2) |
| [A weight-four counterexample to the local congruence conjecture of Conti and Gräf](results/conti-graf-local/) | At weight four and $p=5$, two representations satisfy the local hypotheses but have traces that agree only modulo 5. The conjecture predicts agreement modulo $5^6$. | [PDF](results/conti-graf-local/conti-graf-local.pdf) · [Hexagon v1](https://hexagonmath.org/2612.12583v1) |
| [Sharp multiplicity one for K3 point counts modulo p](results/k3-multiplicity-one/) | For two projective K3 surfaces over the rationals, agreement modulo $p$ at a set of primes of density greater than $39/40$ forces agreement at every common good prime. Two examples attain the bound. | [PDF](results/k3-multiplicity-one/k3-multiplicity-one.pdf) · [Hexagon v1](https://hexagonmath.org/2612.11048v1) |
| [Modular degree and two-Selmer groups](results/watkins/) | Proposes a strengthening of Watkins’s conjecture. The exponent of two in the modular degree is at least the rank plus the dimension of the two-torsion in the Tate–Shafarevich group. | [PDF](results/watkins/watkins.pdf) · [Hexagon v1](https://hexagonmath.org/2612.11038v1) |
| [Hecke Algebras and Arithmetic at 2](results/hecke-algebras-and-arithmetic-at-2/) | Reconstructs integral Hecke algebras and exhibits towers where the two-primary Tate–Shafarevich exponent grows with the field degree even though every rational character twist has trivial two-Selmer group. | [PDF](results/hecke-algebras-and-arithmetic-at-2/hecke-algebras-and-arithmetic-at-2.pdf) · [Introduction](results/hecke-algebras-and-arithmetic-at-2/introduction.pdf) |
| [A genus-three hyperelliptic curve with rational Jacobian three-torsion of rank three](results/genus-three-rational-three-torsion/) | Constructs a genus-three curve with three independent rational classes of order three, determines its eight rational points and computes its full rational Jacobian group of order 216. | [PDF](results/genus-three-rational-three-torsion/genus-three-rational-three-torsion.pdf) |

### Additive number theory and quadratic forms

| Paper | Main result | Read |
|---|---|---|
| [Erdős Problem 943 and the Asymptotics of Square-Full Triples](results/square-full-sums-and-triples/) | Proves the subpower bound for sums and bounded differences of square-full numbers in Lean. Derives asymptotic counts for square-full triples with and without coprimality conditions. | [PDF](results/square-full-sums-and-triples/paper.pdf) · [Lean](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-18-000012&version=1) |
| [Exact Sumsets of Primitive Quadratic Norms](results/eisenstein-restricted-prime-sums/) | Determines the exact primitive norm sumsets for four discriminants. Only discriminant −7 has exceptions beyond local conditions, namely 7, 77 and 203. | [PDF](results/eisenstein-restricted-prime-sums/paper.pdf) |
| [Pointwise representation counts for Eisenstein restricted sums](results/eisenstein-pointwise-counts/) | Bounds the number of representations of each sufficiently large admissible target when one summand must lie in a prescribed interval. | [PDF](results/eisenstein-pointwise-counts/paper.pdf) |
| [Pointwise Correlations of Quadratic Form Values and Splitting Semigroups](results/pointwise-binary-splitting-semigroups/) | Derives fixed-shift correlations under zero-free and graph estimates, including consecutive sums of two squares. Gives a separate classical genus comparison for primitive forms in one imaginary quadratic field. | [PDF](results/pointwise-binary-splitting-semigroups/paper.pdf) |
| [Additive basis thresholds for random prime semigroups](results/random-prime-semigroups/) | Determines the least additive basis order and the critical multiplier. At the threshold the probability of missing only finitely many integers lies strictly between zero and one. | [PDF](results/random-prime-semigroups/paper.pdf) |

### Combinatorics and coding theory

| Paper | Main result | Read |
|---|---|---|
| [Rigidity of the two Petersen colouring counterexamples of order 52](results/petersen-rigidity/) | Every colouring of either order-52 counterexample by a connected bridgeless cubic graph comes from an isomorphism. The same rigidity fails for some larger examples. | [PDF](results/petersen-rigidity/petersen-rigidity.pdf) · [Hexagon v1](https://hexagonmath.org/2701.01869v1) |
| [Weighted probabilistic constructions for separating codes and general position in the hypercube](results/hypercube-general-position/) | Fixed block counts give lower limits above 0.21368717814 bits per coordinate for general position in the hypercube and 0.05515468 trits per coordinate for ternary four-frameproof codes. | [PDF](results/hypercube-general-position/hypercube-general-position.pdf) · [Hexagon v1](https://hexagonmath.org/2701.01864v1) |
| [Improved upper bounds for binary codes of lengths 22 and 23](results/binary-distance-ten/) | At minimum Hamming distance ten, a binary code has at most 80 words at length 22 and 148 at length 23. Both bounds apply without a linearity assumption. | [PDF](results/binary-distance-ten/binary-distance-ten.pdf) · [Hexagon v1](https://hexagonmath.org/2701.00714v1) |

### Geometric measure theory

| Paper | Main result | Read |
|---|---|---|
| [Minimal cones and interior regularity for planar fractional perimeter](results/planar-fractional-perimeter-cones/) | For every $0<s<1$, the only nonconstant minimizing cones with equal weights and no area constraints are two half-planes or three $120^\circ$ sectors. Interior interfaces are smooth except at isolated triple points. | [PDF](results/planar-fractional-perimeter-cones/planar-fractional-perimeter-cones.pdf) · [Hexagon v1](https://hexagonmath.org/2612.11065v1) |

### Gaussian partitions and voting

| Paper | Main result | Read |
|---|---|---|
| [Quantitative Gaussian Simplex Stability at Small Positive Correlations](results/plurality-small-positive-correlations/) | Proves that the regular simplex maximizes two-sample agreement at small positive correlations, with a dimension-independent bound on the loss from changing the cells. | [PDF](results/plurality-small-positive-correlations/plurality-small-positive-correlations.pdf) |
| [Asymptotically Optimal Partitions for Agreement of Many Gaussian Samples](results/gaussian-many-sample-agreement/) | Shows that equal-mass intervals in one coordinate are asymptotically optimal for many samples. Constructs balanced low-influence voting rules that outperform plurality. | [PDF](results/gaussian-many-sample-agreement/gaussian-many-sample-agreement.pdf) |

### Polynomial maps and moment vanishing

| Paper | Main result | Read |
|---|---|---|
| [The Generalized Vanishing Conjecture: The Two-Variable Theorem and the First Failing Dimension](results/generalized-vanishing-two-variables/) | Proves the two-variable theorem with a sharp cutoff and gives homogeneous failures in every dimension from three onward. | [PDF](results/generalized-vanishing-two-variables/generalized-vanishing-two-variables.pdf) |
| [The Dimension-Degree Boundary for Gaussian Moment Vanishing](results/gaussian-boundary/) | Classifies ternary cubics with vanishing Gaussian moments and determines exactly which dimensions and degrees force mixed-moment vanishing. | [PDF](results/gaussian-boundary/manuscript.pdf) |
| [A Filtered Frobenius Proof of the Two-Variable Gaussian Moments Conjecture](results/gaussian-moments-two-variables/) | Gives an alternative proof of the known circular support classification and sharp mixed-moment cutoff in two variables. | [PDF](results/gaussian-moments-two-variables/gaussian-moments-two-variables.pdf) |
| [Sparse Minimality of Gaussian-Moments Counterexamples in Dimension Three](results/sparse-minimality-gaussian-moments-dimension-three/) | Shows that five Witt-coordinate monomials are necessary and sufficient for a three-variable failure of degree at most four. | [PDF](results/sparse-minimality-gaussian-moments-dimension-three/sparse-minimality-gaussian-moments-dimension-three.pdf) |
| [The Strong Factorial Conjecture for Univariate Binomials](results/strong-factorial-binomials/) | Proves that consecutive positive factorial moments of a nonzero univariate binomial cannot both vanish in characteristic zero. | [PDF](results/strong-factorial-binomials/strong-factorial-binomials.pdf) |
| [A Four-Term Counterexample to the Special Image Conjecture in Three Pairs](results/three-pair-image-counterexample/) | Constructs a four-term counterexample in three pairs. The current revision also proves the two-pair identity that establishes the minimum failing dimension. | [PDF](results/three-pair-image-counterexample/three-pair-image-counterexample.pdf) |
| [The primitive balanced-degree spectrum in the two-pair Image problem](results/primitive-balanced-image-spectrum/) | Determines the primitive, absolutely nonpower failure degrees in two pairs. They are four and every degree from six onward. | [PDF](results/primitive-balanced-image-spectrum/primitive-balanced-image-spectrum.pdf) |

### Invariant theory and the Mathieu property

| Paper | Main result | Read |
|---|---|---|
| [Counterexamples to the Mathieu Property: From Explicit Quotient Constructions to a General Classification](results/mathieu-reductive-homogeneous-spaces/) | Classifies the complex reductive homogeneous spaces with the Mathieu property and constructs a fixed detecting multiplier whenever the property fails. | [PDF](results/mathieu-reductive-homogeneous-spaces/paper.pdf) |
| [The Mathieu Property over Fields of Characteristic Zero: Classification and Ground-Field Obstructions](results/mathieu-ground-fields/) | Classifies split reductive actions over characteristic-zero fields, including homogeneous spaces without rational points. Extends the analysis to real closed fields and compact groups. | [PDF](results/mathieu-ground-fields/mathieu-ground-fields.pdf) |
| [The Mathieu property for quadratic complements](results/mathieu-quadratic-complements/) | Proves the sharp dimension cutoff for the normalized trace, attains the three sharp bounds on witnesses and gives a finite test for all multipliers. | [PDF](results/mathieu-quadratic-complements/mathieu-quadratic-complements.pdf) |

### Knot theory

| Paper | Main result | Read |
|---|---|---|
| [The profinite and congruence closures of the four-strand Burau image](results/four-strand-burau/) | One finite Laurent reduction determines the open congruence closure. The profinite closure has infinite index. Full braid separability remains open. | [PDF](results/four-strand-burau/four-strand-burau.pdf) · [Hexagon v1](https://hexagonmath.org/2701.01876v1) |
| [Prime Knots with Augmentation-Rank Gaps at Unbounded Bridge Number](results/prime-knot-augmentation-gaps/) | Constructs infinitely many hyperbolic prime knots with a strict gap between complex augmentation rank and meridional rank at bridge numbers five, six and every sufficiently large bridge number. | [PDF](results/prime-knot-augmentation-gaps/prime_knot_augmentation_gaps.pdf) |

## How to cite

**Papers.** Use the Zenodo DOI or versioned Hexagon link for the edition you read. [CITATION.cff](CITATION.cff) lists the deposited editions. If you rely on a later repository revision, cite its title and link to the exact commit.

**Lean formalizations.** Use GitHub’s **Cite this repository** for the software citation. Include the [foundations](research/foundations/formal/) or [arithmetic](research/arithmetic/formal/) project path and commit SHA. If you use the accompanying paper, cite it separately.

[Research guide](working-guide/README.md) · [Repository instructions](AGENTS.md)
