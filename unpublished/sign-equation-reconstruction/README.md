# Sign–Equation Reconstruction

Five working papers by Roy van Rijn on reconstructing local Hecke algebras at two.

[Read the collection](sign-equation-reconstruction.pdf) · [Download standalone TeX files](sources.zip) · [Download scripts and data](computations.zip) · [Computational index](computations-index.pdf) · [Checksum](computations.zip.sha256)

## The story at 431

Two elliptic curves agree on the parity of the point count at every good odd prime. They even agree on the integer coefficient at two. Why does the local algebra have four dimensions when the good odd traces span only three?

Paper I identifies the extra direction with the ordinary unit. It also recovers the different connected lines of the two curves. Paper IV uses those lines to explain the two finite Selmer dimensions, one and zero. Paper V returns to the same integral order and finds the coefficient condition on the missing differential. For this route read I §§1, 4–5, IV §§1–2 and V §2.

## The five papers

The first paper proves the method. Each subsequent paper cites only earlier papers. The rightmost column lists the direct dependencies. The index sits outside the papers.

| Paper | Question | Pages | Uses |
|---|---|---:|---|
| [I. Hecke algebras at 2](01-method/reconstruction.pdf) · [Source](01-method/) | When do the signs and local equations determine the integral order? | 89 | None |
| [II. Integral level raising](02-level-raising/level-raising.pdf) · [Source](02-level-raising/) | Which old and new equations compose, and how can the number of generators grow at fixed multiplicity? | 95 | I |
| [III. What determines a Hecke product?](03-products/products.pdf) · [Source](03-products/) | What do class groups, units and governing fields determine about multiplication? | 82 | I, II |
| [IV. Selmer graphs and lifting to higher powers of two](04-selmer/selmer.pdf) · [Source](04-selmer/) | Which marked classes survive a common twist? | 61 | I, II, III |
| [V. The Manin index from four-torsion](05-manin/manin.pdf) · [Source](05-manin/) | Which integral Fourier expansions are pullbacks of differentials? | 19 | I, II, IV |

To work on one paper in isolation, extract its single TeX file from [sources.zip](sources.zip). Each file includes its own definitions, bibliography and the numbers of any earlier results cited. It compiles with three passes of pdfLaTeX. The editable sources in the paper directories are split by section. Make revisions there and regenerate the archive.

## Where the proofs live

The [monograph](../hecke-blocks/) remains the active research manuscript pending a switch to the series. The [research notes](../../research/arithmetic/) and [mathematical status](../../research/MATH_STATUS.json) remain the sources for proof status and evidence. The series is an editorial snapshot at revision `3b5784250`. It includes the [squarefree exponent-four example](../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md) and the [sextic calculation](../../research/arithmetic/HECKE_ICOSAHEDRAL_FIVE.md).

| Paper | Monograph material | Supplementary sections |
|---|---|---|
| I | Chapters 2–5, the two real cubics of Chapter 6, the prime sample, the ray count and the fixed-level calculations from Appendix B | P2, P7 |
| II | Chapters 11–15, minimal comparison, cohomology and the Hilbert examples | P1, P3, P8, P10, P12, P13 |
| III | Chapters 6–10, Appendices A and C, the pencil and its derived action at 17831 | P9 and the application from P3 |
| IV | Chapters 16–19 and the squarefree newform lemma used again in V | P5, P6, P11, P14 |
| V | Chapter 20, using the integral 431 certificate from I and the squarefree lemma from IV | P4 |

Each opening replaces the corresponding part of the original overview. The appendix letters, local theorem numbers and parts of P3 have changed. The comparative table and the guide to computations are in the separate index. At the seventeen icosahedral levels, the minimal comparison now gives the conclusion directly. The column argument remains useful as a separate test. The sextic argument gives five generators at one prime and leaves unboundedness at prime level open.

## Build and update

Run the following commands in this directory. The complete build uses pdfLaTeX with the AMS packages, T1 fonts, microtype, geometry, TikZ, booktabs, needspace, etoolbox and hyperref. The collection was built with Python 3.12 and pypdf 7.1.0. The article-only build needs Python and TeX. The papers share the typography in [signs.tex](signs.tex). The build typesets the collection cover in pdfLaTeX and links its contents to the papers and computational index.

~~~sh
python3 build.py --changes
python3 build.py --order
python3 build.py --article II
python3 build.py
python3 bundle.py
python3 bundle.py --check
~~~

The first command reports changes to the monograph, Hecke notes and computation files since the recorded snapshot, including uncommitted changes. Review those differences before moving the snapshot in [metadata.json](metadata.json). It does not import changes. The order check rejects references to later papers. If labels move, use `python3 build.py --refresh-refs` to update [references.tex](references.tex) and rebuild the PDFs and standalone sources. Rebuild the computations archive afterward so its index agrees.

The [computation guide](computations.md) describes replay commands, dependencies and the limits of the stored data. The archive takes its programs and data from the pinned Git revision. The decoder uses relative input and output paths. The working manuscript and research scripts remain unchanged. No Zenodo registration or release has taken place.

## Review

These are working drafts. Each standalone source was compiled in an isolated directory and compared page by page with the corresponding paper. The combined copy was checked for internal link destinations. The transfer check covered all original theorem and proof labels, bibliography keys and named scripts. These checks cover document structure.

From a clean extraction the checks for the named operators at 4481 and 11321, the Selmer lines and the squarefree exponent-four example ran successfully. Decoding the 153 stored tables with limit 6000 reproduced the supplied file byte for byte. The full computational suite, including the new sextic certificate, has not been independently replayed for this edition. The stored tables retain the qualifications in Paper III.

Each paper lists specific review questions in its own directory. A blind reading of each PDF, a proof audit across papers and external review remain outstanding. There is no claim of formal verification or publication.
