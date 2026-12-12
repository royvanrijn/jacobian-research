# Minimal cones and interior regularity for planar fractional perimeter

The paper classifies nonconstant planar minimizing cones for the equal-weight
fractional perimeter throughout \(0<s<1\). It also proves full interior
regularity for finite equal-weight planar minimizing partitions with free
volumes. The junction proof gives three \(C^{1,\alpha}\) arcs meeting at
\(120^\circ\), a unique labelled tangent and \(O(r^s)\) decay of the normalized
extension energy excess.

[Review PDF](planar-fractional-perimeter-cones.pdf) ·
[Hexagon source ZIP](planar-fractional-perimeter-cones-hexagon-source.zip) ·
[Hexagon field values](hexagon-metadata.json) ·
[Manuscript metadata](metadata.json) ·
[Review record](verification.json) ·
[SHA-256 checksums](SHA256SUMS.txt)

## Upload to Hexagon

1. Read the review PDF and the [review record](verification.json). Sign in to
   [Hexagon’s submission page](https://hexagonmath.org/submit) using your ORCID.
2. Start a new deposit and upload the [source ZIP](planar-fractional-perimeter-cones-hexagon-source.zip).
   Its only member and TeX entry point is `main.tex`. Hexagon compiles the
   pdfLaTeX source. Use the local PDF to compare the preview.
3. Copy the title and abstract from the `fields` object of
   [hexagon-metadata.json](hexagon-metadata.json), interpreting its JSON escapes
   as ordinary TeX. Choose `math.AP` (Analysis of PDEs) and cross-list
   `math.OC` (Optimization and Control) if desired. Enter the supplied tags and
   MSC codes in the corresponding fields, where offered. The contributor entry
   follows previous deposits for Roy van Rijn, ORCID 0009-0000-2808-0645.
4. Declare OpenAI ChatGPT and OpenAI Codex under tools and copy the provenance
   statement. The prepared text-origin value is “Primarily AI-generated”.
   Confirm it against the version you submit. Choose the human-understanding
   disclosure based on what a human has actually checked and understood in
   this edition, and confirm the contributor credit and authority to deposit.
   Select the distribution license yourself. CC BY 4.0 follows earlier
   deposits.
5. Check the compiled preview against the local PDF, including both theorems,
   Figure 1, the angular discrepancy table, the junction energy estimates and
   the bibliography. Confirm
   correctness, interest, citation accuracy, distribution rights, and the
   venue’s deposition terms before submitting. Use “Initial deposit” if a
   version note is requested.

Hexagon accepts pdfLaTeX sources, links contributions to ORCID and screens
deposits before publication. The analytic proofs and primary dependencies
are also recorded in the research notes on
[cone classification](../../research/plurality-stability/PLANAR_FRACTIONAL_CONES.md)
and [interior regularity](../../research/plurality-stability/PLANAR_FRACTIONAL_INTERIOR_REGULARITY.md).
[Hexagon’s official deposit and source requirements](https://hexagonmath.org/about)

## Build and verify

Run from this directory or from a clean extraction of the source ZIP.

```sh
SOURCE_DATE_EPOCH=1797033600 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=planar-fractional-perimeter-cones main.tex
```

Run `sha256sum -c SHA256SUMS.txt` from this directory to check the retained
deliverables. The PDF was built with TeX Live 2023 / pdfTeX 1.40.25 and
latexmk 4.83 on Ubuntu 24.04 WSL.

## Submission record

Prepared locally for author review and upload. After submitting, record the
identifier, date and pending status in the metadata and move the bundle to
`results/` following the [repository workflow](../../working-guide/REPOSITORY.md#prepare-a-paper-bundle).
When the deposit is public, verify its record and retain the exact downloadable
PDF and source in `published/` with their checksums and deposit metadata.
