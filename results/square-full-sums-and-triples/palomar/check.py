"""Audit an extracted, built ZIP against the benchmark and original upstream sources."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from export import CHALLENGE, SOLUTION, SOURCE, project

sys.path.insert(0, str(SOURCE.parent))
from pins import BENCH_REV, SPEC_REV, OAI, git

TARGET = "Erdos943.erdos_943"
FC = SOURCE.parent / ".lake/packages/formal_conjectures"
ORIGINAL = SOURCE.parent / ".lake/packages/OAI"
PORT = Path(".lake/packages/Erdos208")


def check_statement():
    challenge = Path(CHALLENGE).read_text()
    for module, names in [
        ("Data/Nat/Full", ["def Full ", "abbrev Powerful "]),
        ("Combinatorics/Additive/Convolution", ["def sumConv ", "noncomputable def sumRep "]),
        ("Algebra/Group/Indicator", ["noncomputable def indicatorOne "]),
    ]:
        for rev in (BENCH_REV, SPEC_REV):
            upstream = git(FC, "show", f"{rev}:FormalConjecturesForMathlib/{module}.lean")
            for name in names:
                rows = [s for s in upstream.splitlines() if s.startswith(name)]
                if len(rows) != 1 or rows[0] not in challenge.splitlines():
                    raise ValueError(f"{name} differs from {rev}")
    for rev in (BENCH_REV, SPEC_REV):
        text = git(FC, "show", f"{rev}:FormalConjectures/ErdosProblems/943.lean")
        head = "theorem erdos_943 :"
        question = text.split(head, 1)[1].split(":= by", 1)[0]
        if rev == BENCH_REV:
            question = question.removeprefix(" answer(sorry) ↔")
        expected = question.replace("sumRep Powerful", "sumRep {n | Powerful n}")
        if head + expected + ":= by" not in challenge:
            raise ValueError(f"The challenge differs from {rev}")
    print("Both upstream propositions and five definitions match after the Set notation change.")


def check_port():
    paths = sorted((PORT / "OAI").rglob("*.lean"))
    differences = []
    for path in paths:
        name = path.relative_to(PORT).as_posix()
        old = subprocess.check_output(["git", "show", f"{OAI}:lean/{name}"], cwd=ORIGINAL)
        if old != path.read_bytes():
            differences.append(name.removeprefix("OAI/NumberTheory/Transcendence/"))
    if len(paths) != 646 or differences != [
        "Arith/Place/Defs.lean", "Arith/Place/Value.lean",
        "Schanuel/TensorHeight/FiniteGeneration.lean", "Schanuel/TensorHeight/Weights.lean",
    ]:
        raise ValueError(f"Unexpected OpenAI port ({len(paths)} files): {differences}")
    print("OpenAI source differences confined to the four reviewed compatibility files.")


def controls():
    product = Path("SquareFull/Product.lean").read_text()
    proof = Path(SOLUTION).read_text()
    missing = "OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound"
    without_input = product.replace(
        "public import OAI.NumberTheory.Vojta.Unbounded.LinearForms.Bounds\n", "")
    without_proof = proof[:proof.index("theorem erdos_943 :")] + f"#check {TARGET}\nend Erdos943\n"
    with tempfile.TemporaryDirectory(dir=".lake") as folder:
        for name, text, identifier in [
            ("NoBounds", without_input, missing), ("NoProof", without_proof, TARGET)
        ]:
            path = Path(folder).resolve() / (name + ".lean")
            path.write_text(text)
            test = subprocess.run(["lean", "-R", str(path.parent), str(path)],
                                  text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if test.returncode == 0 or not re.search(
                r"Unknown (?:constant|identifier) .?" + re.escape(identifier), test.stdout
            ):
                raise ValueError(f"Unexpected {name} result\n{test.stdout}")
            print(f"{name}: Lean rejected missing {identifier}")


if __name__ == "__main__":
    for relative, expected in project().items():
        if Path(relative).read_bytes() != expected:
            raise ValueError("Project file changed: " + relative)
    check_statement()
    check_port()
    controls()
