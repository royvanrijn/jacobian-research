# Erdős 937 as a Comparator replay

The single target `Erdos937.erdos_937` is infinitude of pairs of naturals
with positive difference, four powerful entries and all six pairwise
coprimalities. The assertion comes from Formal Conjectures. The proof
is the existing formalization in plby/lean-proofs, adapted locally to
Lean 4.35.0-rc2. The quantitative theorems are separate.

Run in the extracted erdos937-palomar directory with Python 3.10 or later,
Elan, Git, internet access and Linux bubblewrap.

~~~sh
python3 prepare.py
python3 check.py
lake exe cache get
lake build
lake env lean Audit.lean
lake comparator
~~~

`prepare.py` fetches two SHA-256 pinned upstream files and writes the
ported modules beside this guide. It makes the imports public, exposes
the definitions needed across modules, adjusts two conversion proofs and
moves the axiom audit into its own file. The proof uses an elliptic orbit,
reduction modulo 73 and distinct 5-adic valuations to obtain infinitely
many parameters, then proves finite fibres to the resulting progressions.
`check.py` compares the challenge to Formal Conjectures v4.33.1 and
dafc97c41c5b3807281840878d096534769e7876, dropping the earlier affirmative
wrapper. It also checks the definitions, two deletion controls and the
absence of challenge imports and placeholders in the generated solution.
The challenge's deliberate placeholder is confined to the question.
Comparator checks agreement and replays the solution in the Lean kernel.

The archive contains a replay recipe. It downloads the proof from its
authors' repository on demand. The upstream elliptic module declares
Apache-2.0, and the companion file identifies its authors without a
licence statement. No blanket licence or authority to register that proof
is asserted. See `formalization.yaml` for credit. This is a local check,
with no registry submission or endorsement by the upstream authors.
