# Hecke Algebras and Arithmetic at 2. Volume I. Paper 2. Integral Level Raising and Multiplicity

[Paper 2](level-raising.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Mixed old and new quotients have a type formula at scalar primes. A sextic class group certifies at least six generators at one prime level with multiplicity two.

## Reading guide

Section 2 describes simultaneous level raising. Section 4 determines the sign lattice. Section 5 treats growth at fixed multiplicity. Appendix A applies the sextic class-group test to the prime 1628697788147. P1 and P10 explain why the multiplicity at all seventeen earlier levels is two. Section 7 treats mixed quotients under the base comparison and parameter hypotheses. Appendix B gives the six-generator lower bound. Appendix C treats descent, including a nonzero example for the upper triangular subgroup. The corresponding full-image question remains open.

Paper 2 uses the comparison, real cubics, ray counts and integral input of paper 1. The supplementary sections cover P1, P3, P8, P10, P12 and P13. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [sextic test](../../../research/arithmetic/HECKE_ICOSAHEDRAL_FIVE.md) · [scalar raising](../../../research/arithmetic/HECKE_SCALAR_RAISES.md) · [six generators](../../../research/arithmetic/HECKE_ICOSAHEDRAL_SIX.md) · [descent](../../../research/arithmetic/HECKE_DESCENT_CORRECTION.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_squarefree_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py)
- [check_a5_transvection.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py)
- [check_a5_readings.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py)
- [check_a5_sextic.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_sextic.py)
- [check_scalar_raises.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_scalar_raises.py)
- [check_a5_six.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_six.py)
- [check_sl28_symbols.gp](../../../research/arithmetic/hecke-slice-profiles/replay/check_sl28_symbols.gp)
- [check_sl28_descent.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_sl28_descent.py)

## Review

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. Audit saturation for mixed quotients, the four independent characters in the sextic example and the image hypotheses in the descent tests. See the [series review record](../README.md#review).

At 212651 times 631, check both cases for the linear part of the complementary factor. The bound of 48 leaves the exact length open. The sign-product checks at 5603 and 15947 concern reduction modulo two. The integral elementary divisors and cotangent lengths require their own proofs.

In P3.2 check the eigenlattice before reduction and distinguish local Bocksteins from direct degree-two labels. In P3.3 check the real condition, the allowed inertia character and both degree-one cokernel maps. In P3.4 check the tame obstruction pairing, the relative relations over the discrete dyadic base and the comparison of the two loop rings through degree two.

In P8 verify localisation of the stabiliser pairing and regularity after each cut. In P10 check that the framed presentation captures all finite flat lifts, the precision needed for the Koszul comparison and the change to a variable unit with all signs. In P12 verify saturation and the degeneracy basis at the old cut. The compact estimate counts only Shimura classes. In P13 check the count before strict conjugation, the contribution of a trivial real restriction and the rank after changing the two lifts.

Build from this directory with `python3 ../build.py --article II` or compile `level-raising.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
