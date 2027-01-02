# Rigidity of the two Petersen colouring counterexamples of order 52

[Five-page paper](petersen-rigidity.pdf) · [LaTeX source](main.tex) · [Computational supplement and replay instructions](../../research/combinatorics/PETERSEN_52.md)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2701.01869v1) · 2 January 2027 · [Deposited files](published/)

Theorem 1 answers the bridgeless-target
question of Goedgebeur et al., §5.4. Proposition 3 gives explicit
odd-fibre maps to smaller graphs for some choices in their infinite
construction. The minimum counterexample order and the remaining
replacement choices are separate questions.

## Build and evidence

Run in this directory with latexmk 4.83, pdfTeX 1.40.25 and TeX Live
2023/Debian. The figure is drawn in the source with TikZ.

~~~sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=petersen-rigidity -interaction=nonstopmode -halt-on-error main.tex
~~~

A clean build from the TeX file alone reproduced the PDF byte for byte.
All five pages were rendered and inspected. The final log has no unresolved
references or box warnings. [Metadata](metadata.json) pins the edition.

The supplement contains the bounds and completeness arguments, commands,
checksums, exact graph descriptions and negative controls. Run its commands
from the repository or extracted archive root. The optional PDF tracing
step needs PyMuPDF 2.1, installed in the Python environment used for it.
The census driver downloads the public streams if absent. Allow 2.8 GB
locally. No bulk graph files are included in the paper.

- **Source comparison.** Checked arXiv:2608.10028v4, Figures 4 and 6–9,
  Theorem 6 and the switch, Lemma 7, Theorem 8 and §5.4. The vector
  drawing, both C++ inputs and both House of Graphs records agree under
  explicit permutations. The ordered boundary sets also agree.
- **Scope of prior work.** Ma et al., arXiv:2305.08619v1, Lemma 3.2,
  Theorems 3.3, 3.4, 3.7 and Corollary 3.8 supply the lifting and
  characterization. They leave the exclusion of smaller targets for
  these graphs. Šámal, arXiv:1212.6909v1, Lemmas 2.7 and 2.11 give
  related gluing arguments. His Lemma 3.1 requires two critical snarks
  of equal size and cyclic edge-connectivity at least four. It does
  not exclude smaller targets. The comparison establishes no priority.
- **Census.** Checked arXiv:1206.6690v3, §§2–4, Table 2 and Observation
  8.3. Every one of 27,205,766 listed graphs through 34 passed the new
  colour assignment and star check. Completeness of the lists is imported.
- **Finite proof.** Both enumerations gave the stated counts and three
  exact partitions per graph for all eight switch choices. Both rely on
  Lemma 2. The forced edge is verified in the paper. The two replacement
  maps were checked on every internal edge and port. Their use for
  unbounded orders follows by substitution in the written proof.

## PDF-only reading and review tasks

An isolated internal AI reader received only the five-page PDF with
SHA-256 `cb8e11cd7e806801aec614b67f10f64842630b1d6da0eac29e69a4c1893400a8`
and the five blind-reading questions. It identified the map-level result
and nonrigid replacements, explained the singleton-crossing argument,
and located the key connectivity lemma and the enumeration on pp. 2–4.
It could check the double use of the edge directly. It identified the
order and replacement limits and the need for the supplement and cited
sources to verify Table 1, the graph identification, census and lifting.
It requested an explicit account of the effect of Theorem 3.4 on equal
and larger targets and clarification of the direct edge from 4 to 10.
Both passages were revised and rechecked on pp. 1 and 3. The final
edition received layout and source review by the authoring assistant.

No independent replay, formal verification or human review is claimed.
A specialist should check the lifting hypotheses and singleton-exit
argument, replay the enumeration against the two drawings, and inspect
the port order in Figure 9.
