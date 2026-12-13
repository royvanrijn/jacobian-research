"""Assemble the isolated Palomar project from the canonical Lean development."""
from hashlib import sha256
from pathlib import Path
import re
import zipfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "research/arithmetic/formal/square-full/SquareFull"
COMPONENTS = ("Count", "Determinant", "Grid", "Large", "Reduction", "Rational",
              "Product", "Pointwise")
CHALLENGE = "Erdos943Challenge.lean"
SOLUTION = "Erdos943Solution.lean"


def port(name):
    """Expose the existing declarations in the new module system."""
    text = (SOURCE / f"{name}.lean").read_text()
    imports, body = re.split(r"\n(?!import )", text, maxsplit=1)
    if name == "Rational":
        imports = imports.replace("Arith.Place.Value", "Arith.Place.Value\n"
                                  "import OAI.NumberTheory.Transcendence.Arith.Place.Product")
    if name == "Pointwise":
        imports = imports.replace("OAI.NumberTheory.Ostmann.Arithmetic.DivisorGrowth",
                                  "SquareFull.Divisors")
        body = body.replace("OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow 5", "tau_fifth")
    imports = imports.replace("import ", "public import ")
    return f"module\n\n{imports}\n\n@[expose] public section\n\n{body}"


def solution_definitions(challenge):
    """Share the exact definitions without importing the challenge theorem."""
    header = challenge[:challenge.index("/-!")]
    definitions = challenge[challenge.index("@[expose]"):challenge.index("open AdditiveCombinatorics")]
    # Adapted from FormalConjecturesForMathlib/Combinatorics/Additive/Convolution.lean
    # at dafc97c41c5b3807281840878d096534769e7876, Apache-2.0. No simp attribute.
    return header + definitions + """namespace AdditiveCombinatorics
open Finset Set

open scoped Classical in
lemma sumRep_def (A : Set ℕ) (n : ℕ) :
    sumRep A n = ((antidiagonal n).filter (fun (p : ℕ × ℕ) ↦ p.1 ∈ A ∧ p.2 ∈ A)).card := by
  simp only [sumRep, sumConv, indicatorOne, indicator, mul_ite, mul_one, mul_zero]
  push_cast [← ite_and, card_filter, and_comm]
  congr!

end AdditiveCombinatorics
"""


def solution():
    original = (SOURCE / "Erdos943.lean").read_text()
    start = original.index("open AdditiveCombinatorics Nat Filter")
    end = original.index("theorem erdos_943.variants.")
    proof = original[start:end].rstrip()
    # Sets have a structure wrapper on the submission toolchain.
    proof = proof.replace("sumRep Powerful", "sumRep {n | Powerful n}")
    proof = proof.replace("sumRep_def Powerful", "sumRep_def {n | Powerful n}")
    proof = proof.replace("Nat.Full.zero_right _", "by simp [Nat.Powerful, Nat.Full]")
    return """module

public import SquareFull.FCDefs
public import SquareFull.Pointwise
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

@[expose] public section

""" + proof + "\n\nend Erdos943\n"


def project():
    files = {f"SquareFull/{name}.lean": port(name) for name in COMPONENTS}
    for path in (CHALLENGE, "Audit.lean", "comparator.json", "formalization.yaml",
                 "lakefile.toml", "lake-manifest.json", "lean-toolchain", "README.md"):
        files[path] = (HERE / path).read_text()
    files[".gitignore"] = ".lake/\n"
    files["LICENSE"] = (HERE / "Apache-2.0.txt").read_text()
    files["SquareFull/Divisors.lean"] = (HERE / "Divisors.lean").read_text()
    files["SquareFull/FCDefs.lean"] = solution_definitions(files[CHALLENGE])
    files[SOLUTION] = solution()
    signature = files[CHALLENGE].split("theorem erdos_943 :", 1)[1].split(":= by", 1)[0]
    if f"theorem erdos_943 :{signature}:= by" not in files[SOLUTION]:
        raise ValueError("The solution and the independent challenge disagree")
    for path, text in files.items():
        if not path.endswith(".lean"):
            continue
        if re.search(r"\b(sorry|sorryAx|admit)\b|(?m:^\s*(?:public )?axiom )", text) and path != CHALLENGE:
            raise ValueError(f"Unexpected placeholder or axiom in {path}")
        if path != CHALLENGE and "import Erdos943Challenge" in text:
            raise ValueError(f"Challenge imported in {path}")
    return {path: text.encode() for path, text in files.items()}


def assemble():
    destination = HERE.parent / "erdos943-palomar.zip"
    files = project()
    with zipfile.ZipFile(destination, "w") as archive:
        for path, data in sorted(files.items()):
            info = zipfile.ZipInfo("erdos943-palomar/" + path, (2026, 12, 13, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    print(sha256(destination.read_bytes()).hexdigest(), destination.name)


if __name__ == "__main__":
    assemble()
