# Hecke Algebras at 2. IV. Selmer Groups, Congruences and Higher Pairings

[Paper IV](selmer.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Residual Selmer dimensions can differ arbitrarily with all signs and the connected line fixed. Joint Selmer sizes recover pairwise congruence depths. At 5603 the four rank pairs have densities 1, 13, 13, 1 divided by 28, using the December finiteness preprint. A uniform analytic tail gives all fixed joint rank moments.

## Reading guide

Sections 2 and 3 give the connected line and graph theorem. Section 4 treats prescribed pairings and Section 5 treats finite parity. Appendix A gives the squarefree order-four example. P5 includes the squarefree newform lemma. Section 6 gives unbounded gaps with fixed signs and line. Sections 7–9 treat second pairings on products of primes, shared planes and the first separation of marked images. Section 10 asks which congruences the joint law determines. Appendix B gives the squarefree exponent-eight example. Appendix C derives individual low ranks and joint densities from finiteness and a split ordinary converse. It also checks five twists at 5603. [Appendix D](rank-tails.tex) uses a Poisson average of derivatives of one parity to control large central orders. Its analytic estimate is separate from the arithmetic density argument. P5 continues through depth ten.

IV uses the two local lines of I, the raised quotients of II and class calculations of III. The supplementary sections cover P5, P6, P11 and P14. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [squarefree four](../../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md) · [fixed signs](../../../research/arithmetic/HECKE_SCALAR_SELMER.md) · [second pairings](../../../research/arithmetic/HECKE_PRIME_PAIRING.md) · [shared planes](../../../research/arithmetic/HECKE_SHARED_PLANES.md) · [joint law](../../../research/arithmetic/HECKE_JOINT_PRIMARY.md) · [squarefree eight](../../../research/arithmetic/HECKE_SQUAREFREE_EIGHT.md) · [inverse problem](../../../research/arithmetic/HECKE_SELMER_INVERSE.md) · [rank transfer](../../../research/arithmetic/HECKE_BSD.md) · [alternative dyadic converse](../../../research/arithmetic/HECKE_DYADIC_CONVERSE.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_selmer_line.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py)
- [check_squarefree_four.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_four.py)
- [check_raised_brandt.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_raised_brandt.py)
- [check_scalar_selmer.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_scalar_selmer.py)
- [check_prime_pairing.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_pairing.py)
- [check_pairing_graph.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_pairing_graph.py)
- [check_shared_planes.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_shared_planes.py)
- [check_selmer_companionship.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_companionship.py)
- [check_selmer_inverse.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_inverse.py)
- [check_dyadic_5603.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_dyadic_5603.py)
- [check_squarefree_eight.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_eight.py)
- [check_raised_reciprocity.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py)

## Review

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. Audit the isolated lifts and local Kummer conditions, the counting hypotheses, the use of preprints and the rank-zero implications. Check the two halving certificates separately. Check the joint moment and support arguments in Section 10. Audit the finiteness input, the auxiliary ordinary place and the use of Sweeting over the split quadratic field in Appendix C. Audit Appendix D at the model comparison, the growing block truncation, both ranges of the derivative average and the transfer to nonrational eigenvalues. See the [series review record](../README.md#review).

For the sieve check uniformity at square arguments and preservation of old local conditions. The certificate at 79 and 113 concerns a twist of conductor 431·79²·113². At 431·79·113 only the strict classes are verified. In P5.5 check the ramified unit calculation and the change of frame between the split places. In P11 check the Kummer conditions after projection to one place and the signs at primes dividing both conductor and discriminant. The distinction between corank and coefficient rank disappears on applying finiteness.

Build from this directory with `python3 ../build.py --article IV` or compile `selmer.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
