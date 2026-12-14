# Counting Arithmetic Progressions of Powerful Numbers

[Paper](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) · [Review record](verification.json)

For every fixed \(k\ge4\), the count of increasing progressions of
positive powerful integers through \(X\) is
\[
 A_k(X)=C_k\sqrt X-B_k X^{1/3}+O_{k,\varepsilon}(X^{3/11+\varepsilon}).
\]
Both constants are positive. [Theorems 1.1 and 1.2](paper.pdf#page=1)
distinguish this total from the subpower count with coprime first term
and difference. The latter includes all pairwise coprime progressions.

[Theorem 2.1](paper.pdf#page=2) counts reduced progressions whose least
powerful multiple fits below \(X\). The [three counts](paper.pdf#page=5)
use the first four entries at every length. If all three are too large,
[Lemma 4.1](paper.pdf#page=5) selects a divisor or leaves two cases for
the limiting exponents. The [proof on page 6](paper.pdf#page=6) uses a direct count in
one case and selects three root factors in the other. The exact
limiting cost is \(12/11\) in base \(X^{1/4}\). The [multiplier
sum](paper.pdf#page=6) proves Theorem 1.1 with the two constants.
For Theorem 1.2 the one-variable \(abc\) inequality suffices alongside
Dujella's bound.

[Theorem 6.1](paper.pdf#page=7) gives the **conditional refinement**
to \(1/4+\varepsilon\) with the same constants. It assumes (U) on
rational points of curves of fixed genus at least two and (E) on
elliptic points avoiding the origin outside specified places of good
reduction. Section 6 explains the dependence on Caporaso, Harris and
Mazur and the OpenAI and Goel preprints. [Lemma 6.2](paper.pdf#page=8)
treats uniformity as the matching curves vary. Neither hypothesis
enters Theorems 1.1 or 1.2.

See the [research proof](../../research/arithmetic/ERDOS_937_POWERFUL_PROGRESSIONS.md)
for the shorter one-term argument and the
[companion paper on Erdős 943](../square-full-sums-and-triples/) for the
pointwise estimates and the additive triple problem.

## Counting supplement

[Lean archive](erdos937-lean.zip) · [Source and replay guide](../../research/arithmetic/formal/powerful-progressions/README.md)

After extraction run `bash replay.sh` in the erdos937-lean directory. The
seven audited declarations cover the common factor criterion, two
polynomial identities, the selection lemma, its exact bound and obstruction, and
the weighted consequence of the pointwise bound. The elliptic estimate,
radical applications, matching argument and final asymptotic are written arguments.
The proof of #943 is reused through its isolated SquareFull modules.

The [finite check](../../research/arithmetic/formal/powerful-progressions/check.py)
runs separately with Python 3.10 or later. Its rows give the length,
number of reduced pairs and total count from page 7 at \(X=10^5\).
To regenerate the archive run `python3 bundle.py` in the counting source
directory. The builder checks the digest of the companion archive first.

## Erdős 937 existence replay

[Comparator archive](erdos937-palomar.zip) · [Challenge](palomar/Erdos937Challenge.lean) · [Replay instructions](palomar/README.md)

Bajpai, Bennett and Chan proved the infinitude of four-term coprime
progressions. Formal Conjectures links to the existing Lean proof in
plby/lean-proofs. The archive reproduces that result under its original
target `Erdos937.erdos_937`, including all six pairwise conditions.
The replay uses the Palomar challenge and solution layout. Run
`python3 prepare.py` in the extracted directory to fetch and adapt the
two hash-pinned upstream modules before building. The proof files are
downloaded at replay time. The upstream project has no verified
project-wide licence here. This package is for local comparison only.
No registration or submission has been made. Rebuild the archive with
`python3 palomar/export.py` from this paper directory.

## Build and review

Run in this directory with TeX Live and latexmk.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

The bibliography is included. The paper is a draft. The review record
distinguishes local tests from independent review. A PDF-only reading
and specialist review of the counting proof remain outstanding.
