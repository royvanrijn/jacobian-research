# Sign–Equation Reconstruction

Five working papers by Roy van Rijn on reconstructing local Hecke algebras at two.

[Read the collection](sign-equation-reconstruction.pdf) · [Download standalone TeX files](sources.zip) · [Download scripts and data](computations.zip) · [Computational index](computations-index.pdf) · [Checksum](computations.zip.sha256)

## The story at 431

Two elliptic curves agree on the parity of the point count at every good odd prime. They even agree on the integer coefficient at two. Why does the local algebra have four dimensions when the good odd traces span only three?

Paper I identifies the extra direction with the ordinary unit. It also recovers the different connected lines of the two curves. Paper IV uses those lines to explain the two finite Selmer dimensions, one and zero. Paper V returns to the same integral order and finds the coefficient condition on the missing differential. For this route read I §§1, 4–5, IV §§1–2 and V §2.

At higher levels the same story has a second turn. Even after fixing the signs and the connected line, the toric lines at new scalar primes can change. Read II §7 and IV §6 for the unbounded gap in residual Selmer dimensions. V §4 compares the optimal quotient and its embedded dual at the same level with two added primes.

## The five papers

The first paper proves the method. Each subsequent paper cites only earlier papers. The rightmost column lists the direct dependencies. The index sits outside the papers.

| Paper | Question | Pages | Uses |
|---|---|---:|---|
| [I. Hecke algebras at 2](01-method/reconstruction.pdf) · [Source](01-method/) | When do the signs and local equations determine the integral order? | 97 | None |
| [II. Integral level raising](02-level-raising/level-raising.pdf) · [Source](02-level-raising/) | How does a scalar prime change the simultaneous new quotient? | 117 | I |
| [III. What determines a Hecke product?](03-products/products.pdf) · [Source](03-products/) | What do class groups, units and governing fields determine about multiplication? | 103 | I, II |
| [IV. Selmer graphs and lifting to higher powers of two](04-selmer/selmer.pdf) · [Source](04-selmer/) | Can signs and a connected line bound residual Selmer dimensions? | 115 | I, II, III |
| [V. The Manin index from four-torsion](05-manin/manin.pdf) · [Source](05-manin/) | Which integral Fourier expansions are pullbacks of differentials? | 27 | I, II, IV |

To work on one paper in isolation, extract its single TeX file from [sources.zip](sources.zip). Each file includes its own definitions, bibliography and the numbers of any earlier results cited. It compiles with three passes of pdfLaTeX. The editable sources in the paper directories are split by section. Make revisions there and regenerate the archive.

## Where the proofs live

These five papers are the active manuscript. Record results, evidence, qualifications and open questions in the [research notes](../../research/arithmetic/) and [mathematical status and proof graph](../../research/MATH_STATUS.json). Update the corresponding paper and any later paper that uses it. Keep the [monograph](../hecke-blocks/) frozen for its historical references. The series and its computations use research revision `6c28fcaef`. The graph retains the earlier sources and points the proof routes to the articles.

| Paper | Further results and their scope |
|---|---|
| I | [Balanced sign equations](01-method/balanced-signs.tex) and paired forms give a length-twelve comparison under hypotheses allowing even class number. |
| II | [Mixed old and new conditions](02-level-raising/scalar-primes.tex) give type \(3^{1+s}\) under the base hypotheses, with \(s\) counting scalar primes required new. [Four characters](02-level-raising/six-generators.tex) give at least six generators at one prime level. Unboundedness at prime level and the full-image [descent question](02-level-raising/descent.tex) remain open. |
| III | [Marked powers](03-products/filtered-powers.tex) distinguish the ordinary mark from good odd traces at 4799. The [real action](03-products/real-restriction.tex) and [split comparison](03-products/split-comparison.tex) give two further limits. The latter leaves open an action through a proper quotient. |
| IV | [Fixed signs and line](04-selmer/scalar-lines.tex) allow unbounded residual Selmer gaps. The [second pairing law](04-selmer/prime-pairings.tex) counts products of primes. Both single-prime outcomes occur, with their frequencies still open. See also [shared planes](04-selmer/shared-planes.tex), the [joint primary law modulo divisible subgroups](04-selmer/companionship.tex), the [exponent-eight curve](04-selmer/exponent-eight.tex) and [depth ten](04-selmer/P5.tex). |
| V | The [sign bound](05-manin/sign-bound.tex) gives a maximum Manin index of four at prime levels through 4751. The [optimal quotient and its embedded dual](05-manin/polarisation.tex) have residual multiplicities 18 and 2 at \(431\cdot41\cdot61\). |

### Concordance with the earlier manuscript

| Paper | Monograph material | Supplementary sections |
|---|---|---|
| I | Chapters 2–5, the two real cubics of Chapter 6, the prime sample, the ray count and the fixed-level calculations from Appendix B | P2, P7 |
| II | Chapters 11–15, minimal comparison, cohomology and the Hilbert examples | P1, P3, P8, P10, P12, P13 |
| III | Chapters 6–10, Appendices A and C, the pencil and its derived action at 17831 | P9 and the application from P3 |
| IV | Chapters 16–19 and the squarefree newform lemma used again in V | P5, P6, P11, P14 |
| V | Chapter 20, using the integral 431 certificate from I and the squarefree lemma from IV | P4 |

Each opening replaces the corresponding part of the original overview. The appendix letters, local theorem numbers and parts of P3 have changed. The comparative table and the guide to computations are in the separate index. At the seventeen icosahedral levels, the minimal comparison now gives the conclusion directly. The column argument remains useful as a separate test.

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

The first command reports changes to the Hecke notes and computation files since the recorded snapshot, including uncommitted changes. Review those differences before moving the snapshot in [metadata.json](metadata.json). It does not import changes. The order check rejects references to later papers. If labels move, use `python3 build.py --refresh-refs` to update [references.tex](references.tex) and rebuild the PDFs and standalone sources. Rebuild the computations archive afterward so its index agrees.

The [computation guide](computations.md) describes replay commands, dependencies and the limits of the stored data. The archive takes its programs and data from the pinned Git revision. The decoder uses relative input and output paths. Maintain the [command list](replay-commands.txt) here when adding programs. Neither build reads the monograph. No Zenodo registration or release has taken place.

## Review

Each standalone TeX export was compiled in isolation. Its text and rendered pages matched the corresponding PDF. The combined copy was checked for internal link destinations. All 179 labelled statements in the earlier manuscript have matching article labels. The article catalogue includes 57 further statements from the current revision of the research notes since the initial split. These checks cover document structure and traceability.

A clean extraction passed the checksums and selected checks for the opening operators, Selmer lines, squarefree exponent four, the length-twelve block, six generators, the pairing graph, the real bar action, prime pairings, shared planes and scalar Selmer lines. The full suite has not been independently replayed for this edition. The stored tables retain the qualifications in Paper III.

Each paper lists specific review questions in its own directory. A blind reading of each PDF, a proof audit across papers and external review remain outstanding. There is no claim of formal verification or publication.
