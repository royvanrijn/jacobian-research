# Erdős Problem 943 and the Asymptotics of Square-Full Triples

**Published preprint · 14 December 2026 · [Hexagon 2612.02061v1](https://hexagonmath.org/2612.02061v1)**

[Published PDF](published/paper.pdf) · [Deposited files and checksums](published/) · [Palomar proof](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-18-000012&version=1)

[Local PDF](paper.pdf) · [LaTeX source](main.tex) · [Metadata](metadata.json) · [Review record](verification.json)

## Draft and submission history

| Date and time (UTC) | Event |
|---|---|
| 2026-12-13 10:01:03 | [First standalone draft committed](https://github.com/royvanrijn/jacobian-research/commit/43ddef08fa3a3c3b3784b1de0d875fd815898803). This draft assumed the truncated Vojta inequality on products of projective lines. |
| 2026-12-13 22:44:50 | Palomar received the [Lean proof of the Erdős 943 upper bound](https://github.com/royvanrijn/jacobian-research/commit/6f4b70168ca5613fe06c02062d35f09acc12c220). The time comes from the submission receipt. |
| 2026-12-14 15:20 | Hexagon received [the paper’s source archive](Erdos-943-source.zip) and assigned `hexagon:2612.02061`. |
| 2026-12-14 20:15:43 | Hexagon published [version 1](https://hexagonmath.org/2612.02061v1) under CC BY 4.0. |
| 2026-12-18 06:21:04 | Palomar registered [the Lean proof of the Erdős 943 upper bound](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-18-000012&version=1). |

The [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) source archive contains only `main.tex`, identical to the repository source.
The Lean supplements below are separate from the Hexagon submission.

## Counts and notation

For an ordered positive square-full triple \(a_1+a_2=a_3\le X\), write
\(a_i=x_i^2y_i^3\) with \(y_i\) squarefree. Let \(P\) impose primitive
entries, \(Q\) primitive roots \(x_i\), and \(A\) no gcd condition.

## Truncation without the joint radical estimate

[Theorem 1.3](paper.pdf#page=2) gives the conic main terms
\(c_{\mathrm{BVV}}\sqrt X\) and \(C\sqrt X\) for \(P\) and \(Q\)
restricted to \(\max y_i\le X^v\), \(0<v<1/6\), with saving
\(\min(v/2,1/2-3v)\) up to \(\varepsilon\). The saving equals
\(1/14\) at \(v=1/7\). In particular
\[
 Q(X)\ge(C-o(1))\sqrt X,\qquad
 A(X)\ge(C/2)\sqrt X\log X-O(\sqrt X).
\]
Section 4 establishes the densities and a summable bound. Lemma 5.1
and [Appendix A](paper.pdf#page=15) give the uniform error
\(O_\varepsilon((4d_1d_2d_3)^\varepsilon U^{1/4}\log(2+U))\).
A divisor sum imposes the content on lattices of parameters.
Dividing by the modulus on each lattice before reducing the height
form removes the need to bound the initial rational point.
The inversion (8) on page 8 keeps all common divisors supported on
the cube factors. The inversion on p. 209 of [Browning and Van Valckenborgh](https://doi.org/10.1080/10586458.2011.605733)
keeps only the term with common divisor one. This changes some leading
terms. Their Theorem 1.2 still follows by positivity and the identification
of (2–2) in Section 4.2. Identity (11) on page 12 restores common squares.
Both identities hold without any conjectural input. [Lemma 5.2](paper.pdf#page=10)
classifies least square-full representatives and their multipliers
unconditionally.

## Pointwise theorem and full counts

[Theorem 1.1](paper.pdf#page=1) proves the upper bound in Erdős 943
and its analogue for bounded differences. Section 2 specializes
OpenAI's Lean theorem on joint radicals [11] to positive rational
points. In each dimension \(m\ge2\) the bound is
\(O_{m,\varepsilon}(X^\varepsilon\operatorname{rad}(N)^{2/m})\).
Taking \(m\) sufficiently large gives the subpower bound.

[Corollary 3.1](paper.pdf#page=5) bounds the count with some \(y_i>T\)
by \(O_\varepsilon(X^{1/2+\varepsilon}/\sqrt T)\). At \(T=X^{1/7}\)
this matches the truncated error. [Theorem 1.2](paper.pdf#page=2)
therefore gives error \(O_\varepsilon(X^{3/7+\varepsilon})\) for
both full primitive counts and
\[
 A(X)=(C/2)\sqrt X\log X+D\sqrt X+O_\varepsilon(X^{7/16+\varepsilon}).
\]
The joint law of the normalized logarithm of the gcd and the cube
factors has sharp uniform error \(O(1/\log X)\).
[Section 6.3](paper.pdf#page=14) gives the distinct-ratio count
and the limiting proportion with square gcd.

[Theorem 5.4](paper.pdf#page=11) gives an alternative argument using
only four factors, with savings \(1/22\) for \(P,Q\) and \(1/24\)
for \(A\). [Corollary 5.5](paper.pdf#page=12) isolates
[a remaining family](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md#a-remaining-family-in-dimension-three)
for a proof using only three factors.

## Lean source supplement

[Download the ZIP](erdos943-lean.zip) or see the
[proof and replay guide](../../research/arithmetic/formal/square-full/README.md).
From the extracted erdos943-lean directory run

~~~sh
bash replay.sh --kernel
LEAN_NUM_THREADS=3 lake env leanchecker -v SquareFull
~~~

The ZIP contains local sources, checksums and a locked Lake manifest.
The first run downloads the compiler and dependencies, including OpenAI's
Lean package at the commit in [11]. The [benchmark check](../../research/arithmetic/formal/square-full/README.md#formal-conjectures)
uses the immutable Formal Conjectures tag `bench-v1-lean4.27.0` and
the definition modules from tag `v4.33.1`. These modules match the
revision in [12], which also supplies the later 7/18 statement.
The proof accounts for the two possible extra representations involving zero.
The pointwise theorem and the real-height tail are fully proved in Lean.
The finite conic decompositions, common-square sum and gcd inequalities
are also checked. The formal transfer theorems take estimates for the
truncated conic sums as inputs. The density calculation, uniform conic
estimate, four-factor alternative, second term and limiting laws use
written proofs.

To rebuild the ZIP after replay in the repository, run
~~~sh
cd research/arithmetic/formal/square-full
python3 bundle.py ../../../../results/square-full-sums-and-triples/erdos943-lean.zip
~~~

## Palomar project for Erdős problem 943

[Download the isolated project](erdos943-palomar.zip) or read the
[statement](palomar/Erdos943Challenge.lean) and [proof guide](palomar/README.md).
The only target is `Erdos943.erdos_943`. The project uses Lean 4.35.0-rc2
and a pinned compatibility port of OpenAI's joint radical theorem.
It includes its own proof of the divisor estimate. Apache-2.0 applies to
the isolated source snapshot only.

The [registry record](https://data.palomar-registry.org/entries/PALOMAR-2026-12-18-000012-v1.json) identifies
the [exact source snapshot](https://github.com/royvanrijn/jacobian-research/tree/6f4b70168ca5613fe06c02062d35f09acc12c220) and
[mechanical verification run](https://github.com/PalomarRegistry/PalomarSubmission/actions/runs/49174353494).
The registration covers the upper bound for sums. The triple asymptotics
and joint law rely on the written proofs.

To reproduce the check, use the extracted `erdos943-palomar` directory as
the project root with `comparator.json` as the Comparator configuration.

Rebuild the archive from this paper directory with `python3 palomar/export.py`.
The script derives the solution from the canonical Lean development.
For an additional comparison with the benchmark and two deletion tests,
first replay the original supplement in the repository as above. Then from
the built, extracted Palomar project run `lake env python3 -B` with the absolute
path to [palomar/check.py](palomar/check.py) as the script argument.

## Numerical checks

[Section 7](paper.pdf#page=14) compares exact counts through \(10^9\)
with partial sums of the constants. [Appendix B](paper.pdf#page=17)
derives the local factors and proves the normalized error \(O_T(X^{-1/6})\)
at fixed least product cutoff \(T\). The [finite-height comparison](paper.pdf#page=14)
separates the weights of multiplier classes missing at \(T=30\) from the
errors on classes already represented. It also shows how smaller heights
contribute to the large negative residual for \(A\). The sign of \(D\)
remains open. The [reproduction instructions](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md#numerical-comparisons)
distinguish finite checks from the asymptotic claims.

The [pointwise proof](../../research/arithmetic/ERDOS_943_TRUNCATED_VOJTA.md)
and [triple estimates](../../research/arithmetic/SQUAREFULL_TRIPLE_ASYMPTOTICS.md)
record the supporting arguments. The [higher-order paper](../../unpublished/powerful-triple-asymptotics/)
is separate.

## Build and review

Run in this directory with TeX Live and latexmk.

~~~sh
latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

The bibliography is included in the source. The build needs no other
project files. Section 5.1 compares the published text of [3]. Section 4.3
distinguishes the sharper box estimate in arXiv Lemma 3 from journal
Lemma 4.1. Either suffices for the stated asymptotics. The normalization in Section 4.2,
the inversion, Appendix A and the local factors still need independent
specialist review.
