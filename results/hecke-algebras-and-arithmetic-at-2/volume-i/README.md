# Volume I · Reconstruction and Structure

[Read Volume I](volume-i.pdf) · [Series](../README.md) · [Shared typesetting](../signs.tex) · [Cross-references](../references.tex)

Each paper has its own directory. Its main TeX file sets the title and lists the sections in reading order. Edit each section in the file named there.

| Paper | Source | Review |
|---|---|---|
| I.1 · [Reconstruction from Sign Actions and Local Galois Equations](01-method/reconstruction.pdf) | [main.tex](01-method/main.tex) | [Paper 1](01-method/README.md#review) |
| I.2 · [Integral Level Raising and Multiplicity](02-level-raising/level-raising.pdf) | [main.tex](02-level-raising/main.tex) | [Paper 2](02-level-raising/README.md#review) |
| I.3 · [What Determines a Hecke Product?](03-products/products.pdf) | [main.tex](03-products/main.tex) | [Paper 3](03-products/README.md#review) |

From this directory, run `python3 ../build.py --article I.1` for the first paper. Use `I.2` or `I.3` for the others. Run `python3 ../build.py` to rebuild the complete volume and collection. See the [series build guide](../README.md#build-and-update) for prerequisites and changes to cross-references.
