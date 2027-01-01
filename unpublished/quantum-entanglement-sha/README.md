# Quantum Entanglement and Error Correction in Tate–Shafarevich Groups

Roy van Rijn · [Paper](paper.pdf) · [LaTeX](main.tex) · [Metadata and hashes](metadata.json)

Unpublished draft for mathematical review. No submission or deposit. The review below is internal. Independent arithmetic replay, formal verification and external review remain open.

## What is proved

For a fixed number of qubits the paper constructs one real quadratic field before choosing the stabilizer state. A single moving prime can then give the entropy profile of that state on every cut. The exact order-four multiplicity in the two-primary Tate–Shafarevich group modulo its divisible subgroup is four times the entropy in bits in the paired construction. A bipartite graph realization uses twice the entropy.

- Sections 2 and 6 give the signed trace proof and the simultaneous prescription. They expand the [matroid trace argument](../../research/combinatorics/SELMER_MATROIDS.md), [signed variation](../../research/combinatorics/THETA_THREE_CYCLES.md) and [insertion argument](../../research/combinatorics/ONE_PRIME_PFAFFIANS.md). The [earlier stabilizer result](../../research/combinatorics/STABILIZER_ERASURES.md) includes separate small-graph checks.
- Sections 3 and 4 transfer balanced binary linear rank inequalities, characterize exhaustion of the two-primary group in the unpadded paired construction, and recover all exact support counts of stabilizers, normalizer Paulis and undetected nontrivial errors. Different physical representatives are counted separately. No odd-primary determination or general noisy decoding formula follows.
- Section 5 takes prime density before the block-length limit. The conditioned ensemble selects labelled simple graphs with a full-rank reference block. The erasure is specified independently of the graph. The ramp, fixed-gap law and binomial window concern this distribution. There is no uniform prime-height estimate or worst-case threshold.
- Section 7 uses a separate affine construction. The twelve primes and hence the field are identical for the five-qubit, Steane and Shor codes. Products of signed auxiliary primes vary with the cut. The five-qubit example uses the paired construction. Steane and Shor use isolated vertices with the reference and the bipartite normalization.

## Build and verification

Run in this directory with TeX Live 2023/Debian, pdfTeX 1.40.25 and latexmk 4.83. The source inputs are `main.tex` and [certificate.txt](certificate.txt). The latter is printed directly in Appendix A.

```sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
python3 verify.py --jobs 8
```

[verify.py](verify.py) uses the Python 3.12.3 standard library and PARI/GP 2.15.4 via `gp`. Reduce the job count for less memory. The option `--binary` skips all GP checks, including validation of the descent data. Assertions must be enabled.

The certificate consists of 67 hexadecimal words in order, then 220 decimal witness indices. Pair and triple ordering, the twist factors, the unconditional outputs used from `ellrank`, and the two linear systems are specified in Section 7 and Appendix A. All 4,422 pair descents and 220 triple descents passed in an internal replay from a clean copy. Five additional twists with several signed factors matched their predicted dimensions and ranks. The computation derives every entry of Table 1 and compares it with the LaTeX table. The two forms are reconstructed for all 64, 256 and 1,024 site subsets and checked against the graph ranks. The subset inversion agrees with direct enumeration on every physical support. The weights and erasure counts agree with Table 2. Deliberately changing the expected first pair rank, repeating a basis vector or flipping one mask bit caused rejection.

The descents support the explicit examples. The group conclusions use the written trace and additivity arguments. The program does not compute the Tate–Shafarevich groups over the quadratic field directly. It does not test the infinite prime-density claims.

## Verification and review record

The edition identified in [metadata.json](metadata.json) was rebuilt from the stated TeX inputs with identical PDF bytes. All sixteen pages were rendered and visually inspected. The compiler reported no unresolved references, citations, font warnings or bad boxes. The two tables, transition diagram, Appendix A and bibliography were checked after revision.

**Mathematical audit.** The trace argument uses injectivity on two-torsion, the exact sum/intersection sequence and the left kernel at every level. The point Kummer part splits off by divisibility. This checks the exact-order subtraction even in the presence of higher or divisible summands. The prime argument separates old-pair changes from ordered mixed changes, checks the nonsplit places and handles empty, singleton and odd supports. The balanced-cut argument uses the even-site hypothesis. The deficiency bounds in Section 5 are marginal, with no independence assumed between the overlapping cuts. These are internal written checks.

**Antecedents.** The theorem locators and bibliography in the PDF identify the inspected results. Morgan–Smith's field-change sequence and adjunction are inputs. Morgan's twist comparison under splitting has different hypotheses at the old places and the moving transposition. Section 6 retains the local terms and proves the additional prescription. The paper derives the known paired rank, logical dimension, recovery and support transforms in the required conventions. The contribution concerns their arithmetic realization and consequences. The erasure capacity and the quantum identities are established results. No priority determination is claimed.

**PDF-only reading.** A separate context-isolated OpenAI Codex reader received just the compiled 15-page PDF with SHA-256 `a88023acab4c249b58c3039c4b9008ef7e825a6e2eed30d553d920f41213a13a` and the five reader questions. It had no research history or accompanying explanation and was instructed to consult only the PDF. This was an internal AI reading.

1. The reader identified simultaneous control, signed trace and the marked image index as the arithmetic contributions.
2. It explained the two doublings and how the failure of a second halving counts exact order-four factors.
3. It singled out the two commutator operations in Section 6.4 and asked for an explicit statement of what each preserves.
4. It identified the size dependence of the field, sparsity and ordering of the limits, the two scales and the auxiliary products in the examples.
5. It checked the field product, auxiliary indices, complement symmetry of the masks, reference example, two-adic residues and Table 2. It did not inspect the external pairing theorems or run GP. It requested the individual descent readings and a clearer account of the pullback in the trace proof.

**Changes and rechecks.** The revised article adds the data appendix, the pullback explanation, a summary of the two commutator operations and the scale of the introductory fidelity formula. The probability proof now explicitly multiplies by the reciprocal conditioning probability and restricts the full-row-rank equivalence to the full-rank event for the smaller erasure cut. Those passages and the recomputed masks were checked in the final build. This revised edition has not had a second blind reading. A specialist review of the local comparison and the independent execution of the descent calculation are the main outstanding checks before submission.
