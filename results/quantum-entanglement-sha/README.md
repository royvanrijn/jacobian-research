# Quantum Entanglement and Error Correction in Tate–Shafarevich Groups

Roy van Rijn · [Paper](paper.pdf) · [LaTeX](main.tex) · [Metadata and hashes](metadata.json)

**Roy van Rijn** · [Hexagon preprint v3](https://hexagonmath.org/2701.00748v3) · 2 January 2027 · [Deposited files](published/)

The [original upload](quantum-sha-hexagon-2701.00748-appendix.zip) matches the ZIP digest in the public record. Page 20 of the [Hexagon PDF](published/paper.pdf#page=20) contains all 67 masks and 220 witness indices in the order given in the local certificate.

The review below is internal. Independent arithmetic replay, formal verification and external review remain open.

## What is proved

For a fixed number of qubits the paper constructs one real quadratic field before choosing the stabilizer state. A single moving prime can then give the entropy profile of that state on every cut. The exact order-four multiplicity in the two-primary Tate–Shafarevich group modulo its divisible subgroup is four times the entropy in bits in the paired construction. A bipartite graph realization uses twice the entropy.

- Sections 2 and 6 give the signed trace proof and the simultaneous prescription. They expand the [matroid trace argument](../../research/combinatorics/SELMER_MATROIDS.md), [signed variation](../../research/combinatorics/THETA_THREE_CYCLES.md) and [insertion argument](../../research/combinatorics/ONE_PRIME_PFAFFIANS.md). The [earlier stabilizer result](../../research/combinatorics/STABILIZER_ERASURES.md) includes separate small-graph checks.
- Sections 3 and 4 transfer balanced binary linear rank inequalities, characterize exhaustion of the two-primary group in the unpadded paired construction, and recover all exact support counts of stabilizers, normalizer Paulis and undetected nontrivial errors. Different physical representatives are counted separately. No odd-primary determination or general noisy decoding formula follows.
- Section 5 takes prime density before the block-length limit. The conditioned ensemble selects labelled simple graphs with a full-rank reference block. The erasure is specified independently of the graph. The ramp, fixed-gap law and binomial window concern this distribution. The transition theorem gives no finite sampling height.
- Section 7 gives the [prime-sampled distance theorem](../../research/combinatorics/QUANTUM_CODES.md) and its finite height bounds. In the Section 5 ensemble, Corollary 7.2 guarantees all erasures smaller than the target distance with high probability. Conditioning on purity to that distance preserves the independently sampled erasure limits. Theorem 7.3 instead fixes a suitable classical code and samples the physical matrix directly. The moving prime can have cubic bit length unconditionally or linear bit length under Dedekind GRH. These are sufficient cutoffs for the distance property. They imply no height for the common-field entropy realization.
- Section 8 uses a separate affine construction. The twelve primes and hence the field are identical for the five-qubit, Steane and Shor codes. Products of signed auxiliary primes vary with the cut. The five-qubit example uses the paired construction. Steane and Shor use isolated vertices with the reference and the bipartite normalization.

## Build and verification

Run in this directory with TeX Live 2023/Debian, pdfTeX 1.40.25 and latexmk 4.83. The ZIP contains only `main.tex`, which includes both data blocks in Appendix A. [certificate.txt](certificate.txt) remains the local input for the separate verification script.

```sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
python3 verify.py --jobs 8
```

[verify.py](verify.py) uses the Python 3.12.3 standard library and PARI/GP 2.15.4 via `gp`. Reduce the job count for less memory. The option `--binary` skips all GP checks, including validation of the descent data. Assertions must be enabled.

The certificate consists of 67 hexadecimal words in order, then 220 decimal witness indices. Pair and triple ordering, the twist factors, the unconditional outputs used from `ellrank`, and the two linear systems are specified in Section 8 and Appendix A. All 4,422 pair descents and 220 triple descents passed in an internal replay from a clean copy. Five additional twists with several signed factors matched their predicted dimensions and ranks. The computation derives every entry of Table 1 and compares it with the LaTeX table. The two forms are reconstructed for all 64, 256 and 1,024 site subsets and checked against the graph ranks. The subset inversion agrees with direct enumeration on every physical support. The weights and erasure counts agree with Table 2. Deliberately changing the expected first pair rank, repeating a basis vector or flipping one mask bit caused rejection.

The direct sampling example in Section 7.2 uses a different set of ten pair descents at q = 3. All ten matched the five-cycle. For each total size two through five and every feasible positive reference size, the checker enumerates all simple labelled graphs, retaining full reference rank. It compares minimum logical weight with classical distance, checks the exact commuting counts below classical distance conditional on each pair of reference blocks, and compares logical failure with the multiplicity criterion. All 1,719 retained graph cases and 21,306 erasure patterns passed. The [separate graph-code checker](../../research/combinatorics/replay/check_quantum_codes.py) also recovered 12 successes among 1,024 five-site graphs and verified the weight identities over every subspace through four physical sites.

The descents support the explicit examples. The group conclusions use the written trace and additivity arguments. The program does not compute the Tate–Shafarevich groups over the quadratic field directly. It does not test the infinite prime-density claims.

## Verification and review record

Two clean builds of the ZIP identified in [metadata.json](metadata.json) produced identical PDF bytes. The data on page 20 matched all 67 masks and 220 witness indices in `certificate.txt` row by row. Both blocks were visually checked on that page. All 21 pages rendered identically at 120 dpi to the previously inspected local PDF. The compiler reported no unresolved references, citations, font warnings or bad boxes. The two tables, transition diagram, Appendix A and bibliography were checked after revision.

**Mathematical audit.** The trace argument uses injectivity on two-torsion, the exact sum/intersection sequence and the left kernel at every level. The point Kummer part splits off by divisibility. This checks the exact-order subtraction even in the presence of higher or divisible summands. The prime argument separates old-pair changes from ordered mixed changes, checks the nonsplit places and handles empty, singleton and odd supports. The balanced-cut argument uses the even-site hypothesis. The deficiency bounds in Section 5 are marginal, with no independence assumed between the overlapping cuts. These are internal written checks.

**Antecedents.** The theorem locators and bibliography in the PDF identify the inspected results. Morgan–Smith's field-change sequence and adjunction are inputs. Morgan's twist comparison under splitting has different hypotheses at the old places and the moving transposition. Section 6 retains the local terms and proves the additional prescription. The paper derives the known paired rank, logical dimension, recovery and support transforms in the required conventions. The contribution concerns their arithmetic realization and consequences. The erasure capacity and the quantum identities are established results. No priority determination is claimed.

**PDF-only reading.** A separate context-isolated OpenAI Codex reader received just the compiled 15-page PDF with SHA-256 `a88023acab4c249b58c3039c4b9008ef7e825a6e2eed30d553d920f41213a13a` and the five reader questions. It had no research history or accompanying explanation and was instructed to consult only the PDF. This was an internal AI reading.

1. The reader identified simultaneous control, signed trace and the marked image index as the arithmetic contributions.
2. It explained the two doublings and how the failure of a second halving counts exact order-four factors.
3. It singled out the two commutator operations in Section 6.4 and asked for an explicit statement of what each preserves.
4. It identified the size dependence of the field, sparsity and ordering of the limits, the two scales and the auxiliary products in the examples.
5. It checked the field product, auxiliary indices, complement symmetry of the masks, reference example, two-adic residues and Table 2. It did not inspect the external pairing theorems or run GP. It requested the individual descent readings and a clearer account of the pullback in the trace proof.

**Changes and rechecks.** The revised article adds the data appendix, the pullback explanation, a summary of the two commutator operations and the scale of the introductory fidelity formula. The probability proof now explicitly multiplies by the reciprocal conditioning probability and restricts the full-row-rank equivalence to the full-rank event for the smaller erasure cut. Those passages and the recomputed masks were checked in the final build.

**Distance and height audit.** The proof of Theorem 7.1 cancels overlapping Fourier terms before averaging. A suitable classical code is necessary since every nonzero pure Z label from it is logical. The boundary estimate keeps the square-root factor from Stirling and uses the stated floor and ceiling. Schlingemann’s Lemma V.2 gives the graph representation. Kovalev–Dumer–Pryadko, Section V, fix a graph, whereas the direct prime sample fixes the classical space. Khesin–Lu–Shor, Theorems V.6–V.7 in version 1, give the familiar rate and a separate sparse graph question. No improvement to the quantum rate is claimed.

For the height theorem, the article gives its own sufficient fixed-prime bound from a ninth moment and greedy selection. The degree-384 field for one surviving sign has no quadratic subfields outside the fixed residual field with the fourth roots of unity. Stark, Lemma 10, pp. 146–147, therefore bounds any exceptional real zero away from one on the required discriminant scale. Thorner–Zaman, Theorem 1.1, supplies the unconditional estimate at bounded degree. Grenié–Molteni, Corollary 1.2, second inequality, supplies the conditional estimate. This argument uses fewer exceptional-zero comparisons than the earlier full-matrix counting route. The finite graph checks establish none of these analytic bounds.

**PDF-only reading of the expanded paper.** A second context-isolated OpenAI Codex reader received only the 21-page PDF with SHA-256 `42b874052af314168ee7864cb18e5ccbc0c20f116ed727d83cfd18f573d2b5e5` and the five reader questions. This was an internal AI review.

1. The reader distinguished the arithmetic sampling and simultaneous realizations from the known quantum rate.
2. It explained the signed traces and the Fourier cancellation that reduces each surviving sign to two cocycles.
3. It located the main obstacles in Section 6.4 and the passage to bounded degree in Section 7.3.
4. It distinguished the direct finite samples from the sparse conditioned ensemble and the worst-case guarantee from the independent-erasure transition.
5. The reader reconstructed the printed field product, auxiliary indices, rank, masks and Table 2. External arithmetic theorems and PARI outputs were outside that reading. The reader flagged ambiguity about which examples use descents.

The revised text distinguishes the ten pair descents from the twelve-prime certificate, expands the compressed primitive formula and explains why small independent primes need further correction for the examples. The affected passages, clean build and full checker were rechecked. External specialist review of the local comparison and analytic estimates, and independent descent replay, remain outstanding.
