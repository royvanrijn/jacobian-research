# Hecke Algebras and Arithmetic at 2

Four volumes by Roy van Rijn. Working edition for mathematical review.

[Read the collection](hecke-algebras-and-arithmetic-at-2.pdf) · [Standalone TeX](sources.zip) · [Computational index](computations-index.pdf) · [Scripts and data](computations.zip) · [Checksum](computations.zip.sha256)

## Reading order

| Volume | Pages | Main question |
|---|---:|---|
| [I. Reconstruction and Structure](volume-i.pdf) | 356 | How do sign actions and local Galois equations determine a Hecke algebra? |
| [II. Integral Geometry and Modular Quotients](volume-ii/volume-ii.pdf) | 47 | How does one rational packet give three different multiplicities? |
| [III. Selmer Groups, Congruences and Rational Points](volume-iii/volume-iii.pdf) | 116 | Which congruences and rational lines can Selmer statistics recover? |
| [IV. Higher Reciprocity and Tate–Shafarevich Groups](volume-iv/volume-iv.pdf) | 137 | How large can the exponent become if every rational group is fixed? |

## Following the curve of conductor 431

Start with the two curves in [I.1](01-method/introduction.tex). Their point counts have the same parity at the good odd primes. Tracking the three nonzero points of order two gives a short way into each volume.

| Question | Route |
|---|---|
| Which point reduces to the identity on each curve? | I.1 §§1, 4–5 and [II §1](volume-ii/connected.tex) |
| What happens when we add the images of the two points labelled 3? | [II §2 and P4.b](volume-ii/P4.tex) give the missing differential. Follow the same block through §§3–6 to compare multiplicities 2, 8 and 18. |
| Can a point on one factor give a class of order 32 on the other? | Take 431 · 31 in [III §§4, 9–10](volume-iii/reciprocal.tex). At 431 · 13, [§11](volume-iii/logarithms.tex) asks how the logarithms behave once the rational lines are fixed. |
| Can seven quartic subfields tell us whether an element of order eight appears? | Follow the [twist by 19417](volume-iv/prime-pairings.tex) through IV §§10–13. [§14](volume-iv/distribution.tex) counts the groups, [§15](volume-iv/brauer.tex) doubles the torsor and [§16](volume-iv/paths.tex) returns to the untwisted curve. |

## Release scope

**Volumes I and II are closed to new results for this edition.** The baseline is the four manuscript units at `101fcac3a`. Corrections to proofs, hypotheses, attributions, examples and exposition remain in scope. A gap may require a narrower statement. New results belong in the research notes and graph until a later edition.

The one possible exception is the Bianchi comparison in [I.3, Appendices E–G](03-products/README.md#review). The existing relation counts and the conditional kernel statements remain distinct. Any proposed extension needs its own proof and evidence check before inclusion. No Bianchi extension is assumed here. Volumes III and IV remain open to development.

## Where the proofs live

Volume I contains three separately compilable papers. The prefix I.2 in a reference means the second paper of Volume I. A prefix II, III or IV identifies a volume. The numbers P1–P14 identify supplementary proofs. Each result has one proof location in the series. The build checks citations and follows every registered proof route through the research graph, including intermediate results in the notes. Imported theorems can be cited independently in several texts.

Three distinctions matter when reading the first paper.

- The type-three calculation and multiplicity two at prime level use the [socle and sign formula](01-method/prime-level.tex). [Theorem C](02-level-raising/old-and-new.tex) gives persistence at raised levels.
- The [integral order at norm 40289](01-method/comparison.tex) gives defect four at the six original points. [Changing Hilbert level](02-level-raising/ramification.tex) preserves it.
- The [length-twelve proof](01-method/balanced-signs.tex) tests both primitives directly, including row 557. The [half-ideal criterion](02-level-raising/P1.tex) has different dyadic hypotheses.

1. [Reconstruction from Sign Actions and Local Galois Equations](01-method/reconstruction.pdf) · [Sources](01-method/) · 102 pages
2. [Integral Level Raising and Multiplicity](02-level-raising/level-raising.pdf) · [Sources](02-level-raising/) · 125 pages
3. [What Determines a Hecke Product?](03-products/products.pdf) · [Sources](03-products/) · 128 pages

The method in the first paper is **Sign–Equation Reconstruction**. Local Galois equations bound the products, and the sign action supplies the independent lower bound. Read I.1 §§1, 4–5 for the example at 431. I.3 Appendices E–G follow the comparison over two imaginary quadratic fields. The final kernel calculation assumes the existence of a marked representation.

[Volume II](volume-ii/) uses only the first two papers of Volume I. Chapter 1 contains the [local calculation and squarefree quotient lemma](volume-ii/connected.tex). Chapters 2–3 compare the Manin index, the optimal quotient and its embedded dual. Chapters 4–6 treat integral transfer, component groups, polarisations and isogeny minima. At level 431 · 41 · 61 the embedded dual, Shimura Jacobian and optimal quotient have multiplicities 2, 8 and 18.

[Volume III](volume-iii/) uses Volumes I and II. The [graph construction](volume-iii/graphs.tex) and [inverse Selmer argument](volume-iii/inverse-selmer.tex) are here. The rank transfer uses the December finiteness preprint and the split ordinary converse. At 5603 the limiting correlation is −6/7 in absolute discriminant order. Chapter 9 compares the rational Kummer lines.

[Volume IV](volume-iv/) opens with the four-cycle at 431 and develops the higher pairing argument. Readers interested in the sharp exponent can follow Chapters 1–3, 5 and 10–12. For the specified curve, the maximum over totally real multiquadratic fields of degree n = 2ʳ, r ≥ 1, is 4n when every rational character twist has rank zero and two-primary group (ℤ/4)². The restricted three-cycle family has a different sharp bound. The individual prime law and the one-prime saving in Chapters 7–8 require the short character sum hypothesis.

The chapter guides link the supporting notes, including the slice tables in I.3 and the alternative dyadic converse in III. The [weighted comparison for squared Hecke eigenvalues](../../research/arithmetic/HECKE_WEIGHTED_BANK_COMPARISON.md) belongs to the separate fixed-shift problem.

The [arithmetic notes](../../research/arithmetic/) and [dependency graph](../../research/MATH_STATUS.json) record hypotheses, proof dependencies and checks. Update the relevant note and proof before moving the [research snapshot](metadata.json).

## Build and update

Use Python 3.12 with pypdf (available in the repository virtual environment) and pdfLaTeX with the AMS packages, T1 fonts, Marcellus (including its Type 1 fonts and map), mathpazo, fix-cm, microtype, geometry, TikZ, booktabs, needspace, etoolbox and hyperref. Run these commands in the series directory.

~~~sh
python3 build.py --changes
python3 build.py --order
python3 build.py --refresh-refs
python3 bundle.py
python3 bundle.py --check
sha256sum -c computations.zip.sha256
~~~

The first command reports changes to the notes and computation inputs, including untracked files. The order check requires registered manuscript claims for every chapter and reports an offending path if a proof draws on a later paper or volume. It checks the recorded dependencies. Unrecorded mathematical steps still require review. Review them before changing the snapshot. A normal build checks the stored cross-references. The refresh command updates them and builds all volumes, the combined copy and the source archive. To build one unit use the article option with I.1, I.2, I.3, II, III or IV. Each exported TeX file compiles independently with three pdfLaTeX passes.

See the [computation guide](computations.md) and [commands](replay-commands.txt) for prerequisites and scope. The computation archive takes its programs and data from the pinned revision.

## Review

**Volume I is a candidate for an editorial freeze.** The numbered internal checks below have findings in all three papers. Further checks in [I.1](01-method/README.md#further-checks) and [I.3](03-products/README.md#further-checks) remain separate. They include the scope of integral comparison, the distribution arguments, the provenance of the stored tables and the Bianchi appendices. The mathematical snapshot is unchanged. The next reading should use the three standalone PDFs without access to the sources.

The build checks labels and PDF destinations. The six manuscript units and the index have been compiled separately and compared with the collection. The replay archive includes finite checks and supporting data. A successful replay of a computation establishes neither the general theorem nor an independent proof review.

For the first review of I and II, 67 commands completed successfully from the [computation archive](computations.zip) at the pinned source revision `881b7de93`. The [command list](replay-commands.txt) lines were 1–5, 7, 9–16, 23–28, 43–49, 51–55, 57–73, 81–86, 88–93, 104–108 and 115. The archive and member checksums matched. The second pass repeated lines 4, 23–24, 26–28 and 82, including the resolutions, the mixed cuts and the two Manin index examples. These are internal reruns of the supplied programs. The findings beside the proof checklists give the scope of the individual checks.

The expanded archive adds commands 116–119 for the proper-subfield, Brauer, paired-prime and exponent distribution examples. These and command 98 for the visibility example were rerun from the extracted archive. The review findings in III and IV distinguish finite checks from the general arguments.

The numbers preserve the order of the 31 `next_steps` entries at `6b2f1ee3d`. The six checklists below contain 34 checks for those entries. Three items have two parts. Item 01 separates the local calculation from geometric detection, 19 separates the reflection quotient from the random-word law, and 31 separates central restriction from its application at 17831.

| Source | Review items |
|---|---|
| [I.1 · Reconstruction](01-method/README.md#review) | 14, 19a, 30 |
| [I.2 · Level raising](02-level-raising/README.md#review) | 01a, 02, 03, 04, 07, 08, 09, 11, 12, 13, 18, 22, 27, 28, 31a |
| [I.3 · Products](03-products/README.md#review) | 01b, 10, 19b, 29, 31b |
| [II · Integral geometry](volume-ii/README.md#review) | 05, 17, 23 |
| [III · Selmer groups](volume-iii/README.md#review) | 06, 15, 16, 24, 25, 26 |
| [IV · Higher reciprocity](volume-iv/README.md#review) | 20, 21 |

A tick records an internal check of the specified step, with the finding beside it. Each linked checklist gives the proof location, the specific argument to check and the limits of any finite tests. An unchecked box means that proof review is outstanding. Some mathematical questions have since been answered under stated hypotheses, including geometric detection (01b) and the rank-one result at 5603 (06). The [research graph](../../research/MATH_STATUS.json) records mathematical status separately.

Blind reading, external review, independent replay and formal verification remain outstanding. These volumes are drafts. No public deposit has been made.
