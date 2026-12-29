# Build and verification for planar fractional perimeter

[Paper](planar-fractional-perimeter-cones.pdf) · [Overview](README.md) · [Review record](verification.json) · [Checksums](SHA256SUMS.txt)

## Reproduce the paper

The [source archive](planar-fractional-perimeter-cones-hexagon-source.zip) contains only `main.tex`, including the figure, table and bibliography. Run the following command in a clean extraction. The recorded environment uses Ubuntu 24.04, TeX Live 2023, pdfTeX 1.40.25 and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1797033600 FORCE_SOURCE_DATE=1 latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=planar-fractional-perimeter-cones main.tex
```

The build reproduced all 11 pages of the local PDF byte for byte. Run `sha256sum -c SHA256SUMS.txt` in the paper directory to check the retained files. The [edition record](verification.json) also identifies the source, ZIP and PDF by their SHA-256 digests.

## Review scope

Both proofs are analytic. The [internal review](verification.json) covers the cited results, the mathematical arguments and an isolated reading of the compiled paper. Independent specialist review remains open, particularly for the following steps.

- [Sections 3–4](planar-fractional-perimeter-cones.pdf#page=3) compare the two moving faces and turn the gain into a competitor that changes the partition only in a bounded region.
- [Section 6](planar-fractional-perimeter-cones.pdf#page=6) reduces the interface on small annuli to three smooth arcs.
- [Sections 7–9](planar-fractional-perimeter-cones.pdf#page=8) estimate the spherical energy and radial filling, then derive uniqueness of the labelled tangent and regularity up to the junction.

## Hexagon preprint

[Hexagon v1](https://hexagonmath.org/2612.11065v1) · [Deposited files and checksums](published/) · [Public metadata](published/hexagon-metadata.json)

Hexagon published the preprint on 29 December 2026 under CC BY 4.0. The [prepared fields](hexagon-metadata.json), [review record](verification.json) and [checksums](SHA256SUMS.txt) describe the local package. Hexagon compiled the [public PDF](published/paper.pdf) separately.
