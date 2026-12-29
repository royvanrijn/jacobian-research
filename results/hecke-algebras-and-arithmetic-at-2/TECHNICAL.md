# Hecke Algebras and Arithmetic at 2 · Technical companion

[Book and reading guide](README.md) · [Computation archive](computations.zip) · [Checksum](computations.zip.sha256)

Exploratory work for the first edition is closed. The computation archive and the baseline for comparing the text with the research use revision `fde328286`. The scope baseline is `0c0eab6bf`. The freeze on I and II was lifted for review, corrections and simplification. All five volumes are open on those terms.

The [arithmetic notes](../../research/arithmetic/) and [dependency graph](../../research/MATH_STATUS.json) record hypotheses, proof dependencies and checks. Update the relevant note and proof before moving the [research snapshot](metadata.json).

## Build and update

Use Python 3.12 with pypdf (available in the repository virtual environment) and pdfLaTeX with the AMS packages, T1 fonts, Raleway (the TeX Live package `raleway`, including its Light and Regular Type 1 fonts and `Raleway.map`), mathpazo, fix-cm, microtype, geometry, TikZ, booktabs, needspace, etoolbox and hyperref. Run these commands in the series directory.

~~~sh
python3 build.py --changes
python3 build.py --order
python3 build.py --refresh-refs
python3 bundle.py
python3 bundle.py --check
sha256sum -c computations.zip.sha256
~~~

For a single upload, use [the full monograph](sources/hecke-algebras-and-arithmetic-at-2.tex). Run `python3 build.py --monograph` to regenerate it from the chapters. Compile it alone with pdfLaTeX three times for settled references. The full build also refreshes this export. The archive `sources.zip` retains the separate articles.

The first command reports changes to the notes and computation inputs, including untracked files. The order check requires registered manuscript claims for every chapter and reports an offending path if a proof draws on a later paper or volume. It checks the recorded dependencies. Unrecorded mathematical steps still require review. Review them before changing the snapshot. A normal build checks the stored cross-references. The refresh command updates them and builds the volumes, collection and source archive. The collection includes the twelve supplements and all five Bianchi appendices. The build checks internal destinations and rejects links to a separate PDF. To build one unit use the article option with I.1, I.2, I.3, II, III, IV or V. Each exported TeX file compiles independently with three pdfLaTeX passes.

See the [computation guide](computations.md) and [commands](replay-commands.txt) for prerequisites and scope. The computation archive takes its programs and data from the pinned revision.

## Review

The review copy dated 24 December 2026 has 817 pages. Its SHA-256 is
~~~text
c3b28647fa3004590815868037570ef9b0a1b5fb48677398158576bae3c38f91
~~~
The single-file source compiled in isolation without shell escape. Its text matched the bound edition page by page after normalising whitespace and discretionary hyphens. All 126 bookmarks matched. The output contains 2,892 internal links with valid destinations, including 707 cross-paper references. The review so far is internal and used the notes and source files. A separate PDF-only blind reading has not been performed. Independent proof replay, formal verification and external review remain outstanding.

Volume I has internal findings for the numbered checks in all three papers. The [free-extension review in I.1](volume-i/01-method/TECHNICAL.md#internal-review-of-the-section-3-proofs) and the [condensed cotangent proofs in I.3](volume-i/03-products/TECHNICAL.md#internal-review-of-the-cotangent-proofs) record the scope of the additional checks. Further checks in [I.1](volume-i/01-method/TECHNICAL.md#further-checks) and [I.3](volume-i/03-products/TECHNICAL.md#further-checks) remain separate. They include the scope of integral comparison, the distribution arguments, the provenance of the stored tables and the Bianchi appendices. The next reading should use the three standalone PDFs without access to the sources.

The build checks labels and PDF destinations. The seven manuscript units, general introduction and index have been compiled separately and compared with the collection. The replay archive includes finite checks and supporting data. A successful replay of a computation establishes neither the general theorem nor an independent proof review.

The Volume I replay included the generator count on 153 stored tables, the total sign on 416 classes in 23 fields and the row criterion on the 140 prime-level tables. PARI/GP certified the 18 cubic field examples in the cotangent tests. The linear count assumes a point modulo four. The Witt checks included 36 projected reconstructions and the mixed product above 67. These are internal checks on the specified inputs.

For the first review of I and II, 67 commands completed successfully from the [computation archive](computations.zip) at the pinned source revision `881b7de93`. The [command list](replay-commands.txt) lines were 1–5, 7, 9–16, 23–28, 43–49, 51–55, 57–73, 81–86, 88–93, 104–108 and 115. The archive and member checksums matched. The second pass repeated lines 4, 23–24, 26–28 and 82, including the resolutions, the mixed cuts and the two Manin index examples. These are internal reruns of the supplied programs. The findings beside the proof checklists give the scope of the individual checks.

The expanded archive adds commands 116–119 for the proper-subfield, Brauer, paired-prime and exponent distribution examples. These and command 98 for the visibility example were rerun from the extracted archive. The review findings in III–V distinguish finite checks from the general arguments.

Commands 120–126 check the new Bianchi, multiplicity, overlapping support, graph, origin, threshold and exact count examples. Each was run on its research source and compared with the archived program. These finite checks leave the general proof reviews open.

Commands 128–129 check the two marked tables and recover the coefficients \(120,0,168\) at \(19417,2393,19417\cdot2393\). Commands 130–132 cover the fixed-prime example. The first uses stored coefficients, the second regenerates the 30 singletons and a control product, and the last regenerates all 185 products. The full internal rerun from the archive reproduced the table. Interpreting the coefficients as second pairing bits uses (BSD0).

Command 133 computes exact finite distances for the sparse basis model through width ten and enclosures for the Hellinger affinity through width 64. The polar matrix in this check is uniform. Transferring the result to primes is a separate limiting argument.

Command 134 regenerates the Bianchi trace ranks and integral operator spans for I.3, Appendix H. It uses no table of Hecke values.

The numbers preserve the order of the 31 `next_steps` entries at `6b2f1ee3d`. The original six checklists contain 34 checks for those entries. Items 20 and 21 stay with the general pairing arguments in IV. Volume V has its own additional review tasks. Three items have two parts. Item 01 separates the local calculation from geometric detection, 19 separates the reflection quotient from the random-word law, and 31 separates central restriction from its application at 17831.

| Source | Review items |
|---|---|
| [I.1 · Reconstruction](volume-i/01-method/TECHNICAL.md#review) | 14, 19a, 30 |
| [I.2 · Level raising](volume-i/02-level-raising/TECHNICAL.md#review) | 01a, 02, 03, 04, 07, 08, 09, 11, 12, 13, 18, 22, 27, 28, 31a |
| [I.3 · Products](volume-i/03-products/TECHNICAL.md#review) | 01b, 10, 19b, 29, 31b |
| [II · Integral geometry](volume-ii/TECHNICAL.md#review) | 05, 17, 23 |
| [III · Selmer groups](volume-iii/TECHNICAL.md#review) | 06, 15, 16, 24, 25, 26 |
| [IV · Randomness and extremes](volume-iv/TECHNICAL.md#review) | 20, 21 |
| [V · Limits of reconstruction](volume-v/TECHNICAL.md#review) |  |

All 34 inherited checks have an internal finding beside the relevant step. The additional review tasks in the volume guides are tracked separately. Each linked checklist gives the proof location, the specific argument to check and the limits of any finite tests. An unchecked box means that proof review is outstanding. Some mathematical questions have since been answered under stated hypotheses, including geometric detection (01b) and the rank-one result at 5603 (06). The [research graph](../../research/MATH_STATUS.json) records mathematical status separately.

Blind reading, external review, independent replay and formal verification remain outstanding. The Zenodo deposit records the book as it stood before the two additions listed above.

Commands 135–140 were run internally from the extracted archive and their output compared with the research copies. They cover the local label and matrix calculations, graph completions and marked isometries, the carries and small lifting fibres, the spin sieve identities, the quartic invariants and the local and residue calculations. See the chapter reviews for the limits of these checks.
