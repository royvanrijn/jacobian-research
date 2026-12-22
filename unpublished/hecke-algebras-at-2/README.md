# The Arithmetic of Hecke Algebras at 2

Five working papers by Roy van Rijn. The method introduced in Paper I is **Sign–Equation Reconstruction**. It combines local Galois equations with an independent calculation of the sign action.

[Read the collection](hecke-algebras-at-2.pdf) · [Download standalone TeX files](sources.zip) · [Download scripts and data](computations.zip) · [Computational index](computations-index.pdf) · [Checksum](computations.zip.sha256)

## The story at 431

Two elliptic curves agree on the parity of the point count at every good odd prime. They even agree on the integer coefficient at two. Why does the local algebra have four dimensions when the good odd traces span only three?

Paper I identifies the extra direction with the ordinary unit. It also recovers the different connected lines of the two curves. Paper IV uses those lines to explain the two finite Selmer dimensions, one and zero. Paper V returns to the same integral order and finds the coefficient condition on the missing differential. For this route read I §§1, 4–5, IV §§1–2 and V §2.

At higher levels the same story has a second turn. Even after fixing the signs and the connected line, the toric lines at new scalar primes can change. Read II §7 and IV §6 for the unbounded gap in residual Selmer dimensions. V §4 compares the optimal quotient and its embedded dual at the same level with two added primes.

## The five papers

The first paper proves the method. Each subsequent paper cites only earlier papers. The rightmost column lists the direct dependencies. The index sits outside the papers.

| Paper | Question | Pages | Uses |
|---|---|---:|---|
| [I. Reconstruction from Sign Actions and Local Galois Equations](01-method/reconstruction.pdf) · [Source](01-method/) | When do the signs and local equations determine the integral order? | 97 | None |
| [II. Integral Level Raising and Multiplicity](02-level-raising/level-raising.pdf) · [Source](02-level-raising/) | How does a scalar prime change the simultaneous new quotient? | 117 | I |
| [III. What Determines a Hecke Product?](03-products/products.pdf) · [Source](03-products/) | What do class groups, units and governing fields determine about multiplication? | 110 | I, II |
| [IV. Selmer Groups, Congruences and Higher Pairings](04-selmer/selmer.pdf) · [Source](04-selmer/) | Which congruences can be recovered from Selmer groups? | 141 | I, II, III |
| [V. The Manin Index from Four-Torsion](05-manin/manin.pdf) · [Source](05-manin/) | Which integral Fourier expansions are pullbacks of differentials? | 27 | I, II, IV |

To work on one paper in isolation, extract its single TeX file from [sources.zip](sources.zip). Each file includes its own definitions, bibliography and the numbers of any earlier results cited. It compiles with three passes of pdfLaTeX. The editable sources in the paper directories are split by section. Make revisions there and regenerate the archive.

## Where the proofs live

The five papers are the manuscript for this project. The [research notes](../../research/arithmetic/) give proof details and reproducible inputs. The [dependency graph](../../research/MATH_STATUS.json) records the scope, hypotheses and status of each result. In the notes, a Roman numeral identifies the paper. For example, Theorem III.4.4 is Theorem 4.4 of Paper III.

When a result changes, update the relevant note, checker and graph record, then revise the paper that proves it. Check later papers that use the result. The mathematical snapshot is recorded in [the series metadata](metadata.json).

| Paper | Further results and their scope |
|---|---|
| I | [Balanced sign equations](01-method/balanced-signs.tex) and paired forms give a length-twelve comparison under hypotheses allowing even class number. |
| II | [Mixed old and new conditions](02-level-raising/scalar-primes.tex) give type \(3^{1+s}\) under the base hypotheses, with \(s\) counting scalar primes required new. [Four characters](02-level-raising/six-generators.tex) give at least six generators at one prime level. Unboundedness at prime level and the full-image [descent question](02-level-raising/descent.tex) remain open. |
| III | [Marked powers](03-products/filtered-powers.tex) distinguish the ordinary mark from good odd traces at 4799. The [real action](03-products/real-restriction.tex) and [split comparison](03-products/split-comparison.tex) give two further limits. [One excess relation](03-products/bianchi-relations.tex) excludes the minimal integral comparison over both fields of discriminants −7 and −31. Actions through proper quotients remain open. |
| IV | [Fixed signs and line](04-selmer/scalar-lines.tex) allow unbounded residual Selmer gaps. The [second pairing law](04-selmer/prime-pairings.tex) counts products of primes. Both single-prime outcomes occur, with their frequencies still open. See also [shared planes](04-selmer/shared-planes.tex), the [joint primary law](04-selmer/companionship.tex), the [exponent-eight curve](04-selmer/exponent-eight.tex) and [depth ten](04-selmer/P5.tex). The [inverse problem](04-selmer/inverse-selmer.tex) recovers congruence depths from Selmer sizes. [Five twists at 5603](04-selmer/dyadic-converse.tex) realise all four rank pairs. Their densities follow from the December finiteness preprint and P11. Appendix C uses Sweeting for the analytic orders and gives the probability that the rational Kummer lines coincide. [Appendix D](04-selmer/rank-tails.tex) proves the analytic tail bound and gives all fixed joint rank moments. |
| V | The [sign bound](05-manin/sign-bound.tex) gives a maximum Manin index of four at prime levels through 4751. The [optimal quotient and its embedded dual](05-manin/polarisation.tex) have residual multiplicities 18 and 2 at \(431\cdot41\cdot61\). |

### Supplementary proofs

| Paper | Proofs |
|---|---|
| I | [P2 on raised reciprocity](01-method/P2.tex) and [P7 on the ordinary unit in odd characteristic](01-method/P7.tex) |
| II | [P1 on integral comparison](02-level-raising/P1.tex), [P3 on group cohomology and the defect](02-level-raising/P3.tex), [P8 on Hilbert primes](02-level-raising/P8.tex), [P10 on minimal lifting](02-level-raising/P10.tex), [P12 on the full ideal](02-level-raising/P12.tex) and [P13 on class multiplicity](02-level-raising/P13.tex) |
| III | [P9 on minimal dihedral comparison](03-products/P9.tex), [Appendix B on the pencil at 17831](03-products/pencil.tex) and [Appendix C on reciprocity at 231519](03-products/reciprocity.tex) |
| IV | [P5 on squarefree levels](04-selmer/P5.tex), [P6 on counting by conductor](04-selmer/P6.tex), [P11 on twists](04-selmer/P11.tex) and [P14 on prime labels](04-selmer/P14.tex) |
| V | [P4 on the connected lattice and four-torsion](05-manin/P4.tex) |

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

The [computation guide](computations.md) describes replay commands, dependencies and the limits of the stored data. The archive takes its programs and data from the pinned Git revision. The decoder uses relative input and output paths. Maintain the [command list](replay-commands.txt) here when adding programs. No Zenodo registration or release has taken place.

## Review

Each standalone TeX export was compiled in isolation. Its text and rendered pages matched the corresponding PDF. The combined copy was checked for internal link destinations. The dependency graph indexes 260 declarations in the series, including one proof component. These checks cover document structure and traceability.

A clean extraction passed the checksums and selected checks for the opening operators, Selmer lines, squarefree exponent four, the length-twelve block, six generators, the pairing graph, the real bar action, prime pairings, shared planes, scalar Selmer lines, inverse Selmer examples and five twists at 5603. The full suite has not been independently replayed for this edition. The stored tables retain the qualifications in Paper III.

Each paper lists specific review questions in its own directory. A blind reading of each PDF, a proof audit across papers and external review remain outstanding. There is no claim of formal verification or publication.
