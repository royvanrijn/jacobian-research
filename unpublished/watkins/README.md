# Modular degree and two-Selmer groups

[Paper](watkins.pdf) · [LaTeX](main.tex) · [Review record](metadata.json) · [Table generator](verification/verify.py) · [Lean](lean/Watkins.lean)

This is a draft with a proposed **conditional** proof of Watkins's divisibility for all elliptic curves over the rationals. The manuscript includes the transitive two-division argument. Its rank corollary also uses [Tang, Theorem 1.1, v1](https://hexagonmath.org/pdf/2611.00285v1#page=1) for rational two-torsion. The mathematical review is incomplete. No external review or independent replay has been recorded.

## Comparison with Patrick Allen

[Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf#page=2) gives \(v_2(m_E)\ge s+\omega(N)-1\) if \(2\parallel N\), rational two-torsion vanishes and the minimal discriminant has odd valuation at every multiplicative prime. Here \(s\) is the binary Selmer dimension. The proposed bound on all curves without rational two-torsion is
\[
 v_2(m_E)\ \ge\ s+b-1+\delta_2\ \ge\ s.
\]
At odd primes count one for each additive prime, one for each multiplicative prime of odd depth, one for a split torus with residual Frobenius a transvection at even depth, and \(a(p)-1\) for scalar Frobenius at even depth. Their sum is \(b\). Section 2 defines the scalar depth \(a(p)\). The dyadic term \(\delta_2\) is one for global \(S_3\) and multiplicative reduction at two with split torus or odd depth, and zero otherwise.

On Allen's family \(b=\omega(N)-1\) and \(\delta_2=1\). The exponent agrees exactly. The paper explains why the unconditional theorem on that family does not give the new implication on the larger family. The pair [142.d1](https://www.lmfdb.org/EllipticCurve/Q/142/d/1) and [92.a1](https://www.lmfdb.org/EllipticCurve/Q/92/a/1) shows what changes.

Section 3 constructs one integral functional by taking a cocycle in the expected degree of a dual complex. The argument permits further terms in the resolution. It avoids a global complete intersection comparison, an exact top Tor calculation and a general Cohen–Macaulay assumption on the dyadic deformation ring. Specific cones and charts still use depth arguments. Sections 7–10 establish the proposed local estimates. Sections 11–14 explain the passage to the Hecke algebra, an integral differential and the specified curve.

Two details are worth checking in the proof. In Section 10 the two inertia trace equations and a central subgroup modulo four force the Frobenius trace equation. In Section 11 the cuspidal seed and the target required by the propagation argument play different roles. Replacing the three roots \(r_i\) by \(r_i+t r_i^2\) gives the same two-division and allows a new prime of multiplicative reduction even for a CM curve. The extra primes enter only the support argument.

## Reproduce the tables

Run from this directory. The tested versions are Python 3.12.3 with the standard library and PARI/GP 2.15.4 with `gp` on PATH. The short replay is offline. It recomputes the [extrapolation table](verification/boundary.tex) and [list of 456 curves](verification/extrapolation.csv) from the six stored input fields, including new descents and numerical degree checks.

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

The first three blocks contain 199,530 curves with \(N<30{,}000\), counting all members of each isogeny class. The program validates SHA-256 digests and joins `allcurves`, `alldegphi` and `alllabels` on Cremona conductor, class and index. It checks key uniqueness, repeated coefficients and LMFDB labels. The GP worker receives only the five coefficients. It checks conductor and torsion order on the whole population and runs `ellrank` on the 98,882 curves with odd torsion order. The upper rank bound plus the reported dimension of the pairing contribution gives \(s\) here. The tabulated rank must be inside the reported interval. Python independently factors the conductors, checks Allen's conditions and verifies the local two-division images at additive two by integer root subdivision. See Section 15 for the scalar-depth and defect tests.

| Test | Curves | Equalities | Violations |
|---|---:|---:|---:|
| Rank lower bound, all curves | 199,530 | 487 | 0 |
| Allen exponent, Allen hypotheses | 15,672 | 3,926 | 0 |
| Selmer dimension, transitive image | 98,882 | 384 | 0 |
| Refined bound, transitive image | 98,882 | 7,097 | 0 |
| Refined bound, transitive image outside Allen | 83,210 | 3,171 | 0 |

Among those 83,210 curves the refined bound exceeds \(s\) on 72,608 and is attained on 2,787 of those. In this sample all 456 failures of the unrestricted extrapolation of Allen's exponent have \(v_2(N)=2\), defect three and shortfall one. The cases divide into 441 with global \(S_3\) and 15 with cyclic cubic image.

- [Family comparison](verification/families.tex) and [wild types](verification/wild.tex) are the first and third printed tables.
- [Examples](verification/examples.csv) gives the 39 selected records including all examples in the family and wild tables. Selection favors positive rank, then smaller slack, conductor and label. The code includes additional labeled tests.
- [Extrapolation failures](verification/extrapolation.csv) gives all 456 labels, the recorded degree and both predicted exponents. Every entry lies outside Allen's hypotheses.
- [Selected records](verification/selected.json) and [extrapolation records](verification/extrapolation.json) give 492 distinct curves after checking the three overlaps. For 417 curves the six fields came directly from the [LMFDB API](https://www.lmfdb.org/api/ec_curvedata/). The last batch of 76, one of which also appears in the selected extract, uses the pinned Cremona source and has a null API timestamp. The server requested a browser challenge on that batch. The full run checks the union against the pinned source.
- Add `--live` to either command to compare the seven stored queries with the live database. These checks pause between calls and depend on API availability. The frozen replay needs no access to the API.
- The [GP worker](verification/curve.gp) computes local data and descents. As a separate diagnostic for the 492 curves [PARI's ellmoddegree](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellmoddegree) returned the recorded degree in each case. This numerical routine returns a quotient by the square of the Manin constant. The population test takes the degrees and ranks from the data files.

The population run compares all five generated files byte for byte with this bundle. The SHA-256 of the full row list serialized by `json.dumps(rows, sort_keys=True)` is `bed622a7efc73f93f4e34685aecad63938d2c18788383dff57ff61c05a7ad745`. The finite checks supply no premise of the general argument.

### CSV fields

The first six fields are label, conductor, minimal Weierstrass coefficients, rank, torsion order and degree. The remaining fields in the examples and optional full CSV have the following meanings.

| Field | Meaning |
|---|---|
| `G` | 0 for rational two-torsion, 3 for cyclic cubic, 6 for symmetric |
| `allen` | 1 exactly on Allen's family |
| `n` | Conductor exponent at two |
| `g` | For transitive image and additive two, 1 split, 2 unramified quadratic, 4 ramified quadratic, 3 cyclic cubic, 6 symmetric. Zero elsewhere |
| `e` | Defect for potentially good rows, with 2 also used for a twist to multiplicative reduction. Zero outside the local classification |
| `s` | Binary Selmer dimension, or −1 when rational two-torsion is present and the descent is skipped |
| `w`, `v` | Number of prime divisors of the conductor and valuation of the modular degree at two |
| `b`, `extra_two` | Odd contribution and \(\delta_2\), set to zero for the rank-only row |
| `bound` | Refined lower bound for transitive image, rank otherwise |

## Build and verification

Run from this directory with TeX Live 2023 (Debian), including pxfonts and Raleway, and latexmk 4.83. The tables are included so the paper builds offline.

```sh
SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=watkins main.tex
sha256sum -c SHA256SUMS.txt
```

The [nine Lean lemmas](lean/Watkins.lean) cover the square and rectangular determinant bounds, nilpotence for two inverse branches in characteristic two, the cone exponent, three matrix calculations for (Q5) and the two final counts given their numerical premises. For (Q5) they prove the square and centrality formulas modulo four and the trace implication when the matrices commute. The Galois relation giving commutation remains a written proof. They use Lean 4.34.1 and [mathlib revision d13f23b7](https://github.com/leanprover-community/mathlib4/tree/d13f23b723b8a846827a245b89c10fc7d3f11612). From a built checkout of that mathlib revision run `lake env lean /absolute/path/to/Watkins.lean`. With this repository's prebuilt arithmetic dependencies, the tested command from the paper directory is

```sh
pkgs=../../research/arithmetic/formal/square-full/.lake/packages
LEAN_PATH=$(printf '%s:' "$pkgs"/*/.lake/build/lib/lean) lean +leanprover/lean4:v4.34.1 lean/Watkins.lean
```

## Review priorities

1. Check the use of [Fontaine–Mazur modularity at the prime 2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Fontaine-Mazur-modularity-at-the-prime-2-October-6-2026/paper.pdf) in Section 11, especially propagation from the transverse seed by Lemmas 7.4 and 7.5 and survival of the spherical coinvariant fibre.
2. Review the compact type and cycle arguments in Sections 6–10, the second integral division in Section 10, and the canonical class at the elliptic projector in Section 3.
3. Check adjoint vanishing at all modular points, the principal-series calculation, and the passage to the Néron lattice in Sections 12–13. Review Tang's input separately and arrange an independent replay of the finite comparison.

The [strict deformation argument](../../research/arithmetic/HECKE_WATKINS_STRICT.md) and [cyclic calculation](../../research/arithmetic/HECKE_WATKINS_QUATERNIONIC.md) give the research context. The standalone article develops the common argument and retains the scalar depths in both counts. The [metadata](metadata.json) records the PDF-only reading and the limits of verification.
