# Counting powerful progressions in Lean

Run `bash replay.sh` from the extracted erdos937-lean archive with Elan,
Git and Python 3.10 or later on Linux. For a cached build use
`bash replay.sh --cached`. The latter skips only the Mathlib cache download.
The replay checks the source hashes, compiles the proofs, checks their
transitive axioms and runs a separate exact illustration.

* `admissible` classifies the common factor prime by prime for a positive
  family that has a unit at every prime.
* `quartic` and `elliptic` verify the two polynomial transformations.
* `narrow` uses limiting logarithms in base X^(1/4). If the three direct
  exponents exceed 1, some tested sum lies in (u,1] or one of two cases
  holds. The first has a=b=c and d=h=3a. The second has a=b=c=d
  and 1/3 < (h-a)/2 <= a. Ties are allowed. The passage to limiting
  exponents, the lattice count and the arguments on curves are written proofs.
* `threeElevenths` gives the main exponent over the reals. Either a
  direct count costs strictly less than 12/11 or a subset of the eight
  positions has weight in (u,12/11]. Equality is needed only at
  a=b=c=d=4/11 and h=12/11. The positions in `weights` distinguish ties.
* `balancedFloor` proves that every admissible subset at that point
  costs at least 12/11. This is a limitation of the selection method.
* `weighted_bound` proves the weighted sum and bounded difference estimate
  with an explicit rescaled height, using the pointwise theorem from #943.

These are components of the counting argument. The elliptic point bound,
shared radical application to four terms, analytic summations and final
asymptotic remain written proofs. The existence proof is a separate replay.

The counting sources are maintained under research/arithmetic/formal/powerful-progressions.
The archive builder imports the SquareFull modules and dependency pins of
the isolated #943 project. Its Apache-2.0 licence is included. The OAI library
at the locked Erdos208 revision supplies the joint radical bound, via the
Lean 4.35.0-rc2 compatibility port of OpenAI's Lean project. No statement
or solution of problem 208 is imported. The counting reductions were
developed with ChatGPT and Codex under Roy van Rijn's direction.

The numerical check prints length, number of reduced pairs, and total for
lengths four through seven at height 100000. It enumerates the first two
entries among all square times cube values, tests the rest by membership,
then independently checks every observed multiplicity by prime division.
It proves no asymptotic estimate.
