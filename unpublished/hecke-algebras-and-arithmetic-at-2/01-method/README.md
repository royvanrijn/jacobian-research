# Hecke Algebras and Arithmetic at 2. Volume I. Paper 1. Reconstruction from Sign Actions and Local Galois Equations

[Paper 1](reconstruction.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

The integral comparison at 431 leads to a prime-level normal form. Paired weight-one forms also give a length-twelve block with even class number.

## Reading guide

The sign and Galois arguments lead to Theorem A. Section 3 gives the real cubic examples. The prime normal form and the defect are in Section 5. Appendices A and B provide the integral calculation at 431 and the modular-symbol certificates. Section 6 treats the missing tame equation and the paired forms giving the length-twelve comparison.

Paper 1 is independent of the other articles. The supplementary sections cover P2 and P7. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [paired forms](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md).

The [cotangent calculations](../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) compare prime-level directions with squarefree length bounds.

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_prime_depth.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py)
- [check_sign_freeness.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py)
- [check_opening_operators.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py)
- [check_manin_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)
- [check_minimal_cubic_twelve.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_minimal_cubic_twelve.py)

### Rebuilding the two real cubic examples

From the [profile directory](../../../research/arithmetic/hecke-slice-profiles/) or a fresh extraction of the computations, regenerate the actions at 4481 and 11321 in a temporary directory. The comparisons test the stored tables byte for byte.

~~~sh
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
~~~

## Review

[Release scope](../README.md#release-scope) · Internal mathematical review in progress.

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

### Findings on this edition

The two division polynomials and the dyadic roots in the introduction give connected indices 1 and 2, also recovered on halves by the 431 line check. In B.1 the shallow ideal leaves the ordinary class in the quotient. Killing the full maximal ideal removes it. The resulting eigenspace dimensions are two and one respectively. The two universal top relations are unchanged on replacing the parameter by \(wP+uQ\) because \(u^2=uw^{r-1}=w^r=0\). The flat continuation and integral sign projection in item 30 still require review.

The field replay at 10487 gives the cubic and quartic readings for both orderings. The length-twelve replay gives graded dimensions \(1,4,4,3\) and distinct graded and filtered square ranks. Neither calculation certifies the general lifting argument.

### Proof checklist

- [ ] **14. Check trace descent and the inertia test at odd primes.**
  In [P7](P7.tex), verify the tame projector, ordinary quotient, weight-\(p\) trace descent and socle bound, then the determinant test. Check the orientation of local reciprocity in the principal idèle calculations at 1031 and 8699. Reproduce the three plus-symbol cuts and the correction at 8699. The integral comparison there remains open. The Kilford–Wiese dimensions serve only as comparisons.
- [x] **19a. Verify the reflection coordinates and the order-eight quotient.**
  In [the field calculation for both depths](prime-level.tex), changing the sign of \(i\) alone or changing both \(i\) and \(\sqrt\eta\) gives the two reflections. Their commutator negates the last radical. The coordinates are \(\chi_\eta,\chi_{-\eta}\), so the central bit of the even word is \(p_{10}+p_{20}\). For a relator, rotation makes the three pair counts equal and the quadratic matrix term makes their sum zero. This permits the second quotient, killing \(\tau_0\) and reading \(p_{12}\). The twelve Hilbert symbols agree with the first decision. Separately, expanding the slope law gives the fourth coboundary \(d_g(d_h+c_h)\). At 10487 both orderings give corrected cubic bit zero and quartic bit one. The field replay verifies the norm, the two corrections and even valuations at all six places.
- [ ] **30. Check the prime-level presentation, flat lift and integral sign projection.**
  In [B.1, the contact-order theorem and B.2](prime-level.tex), derive both universal top relations, construct the extra flat lift and verify the projection before reduction. Check the signed and unsigned lifts separately. Distinguish the lower-entry tests on selected fields in [P2](P2.tex) from the general lifting argument.

### Further checks

Check [integral comparison](comparison.tex) without a free Fricke sign, the paired forms at even class number and the hypotheses of the Hilbert variant. At norm 40289 distinguish the Fricke shift on the selected quaternionic module modulo two (rank two) from multiplication on the regular special fibre (rank one).

Build from this directory with `python3 ../build.py --article I.1` or compile `reconstruction.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
