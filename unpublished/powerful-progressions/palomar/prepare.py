from pathlib import Path
import hashlib
from urllib.request import urlopen

REV = "dfe2d78128b493c572cf525b1b8edf4897fb7664"
BASE = f"https://raw.githubusercontent.com/plby/lean-proofs/{REV}/src/latest/ErdosProblems/"
PINS = {
    "Erdos937/Erdos937Elliptic.lean": "689ff4ec8e8616c9e17a8acae1ef4b889a287044defed35493b0d4341b3892d5",
    "Erdos937.lean": "011f4584b60505bf78a1228013fe1dd8bf1ee0389d3501c8ff3f119100dce566",
}


def fetch(name):
    with urlopen(BASE + name, timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != PINS[name]:
        raise ValueError(f"Unexpected revision of {name}")
    return data.decode()


def module(text):
    lines = text.splitlines(keepends=True)
    first, *_, last = [i for i, line in enumerate(lines) if line.startswith("import ")]
    lines[first:last+1] = ["module\n\n"] + ["public " + s for s in lines[first:last+1]] + [
        "\n@[expose] public section\n"]
    return "-- Adapted for Lean 4.35.0-rc2 from plby/lean-proofs at " + REV + "\n" + "".join(lines)


def prepare(root):
    elliptic, solution = map(fetch, PINS)
    # The current convert tactic discharges this reflexive goal automatically.
    elliptic = elliptic.replace("  case e'_2 => rfl\n", "")
    elliptic = elliptic.replace("private def shortCurve ", "def shortCurve ")
    solution = solution.replace("import ErdosProblems.Erdos937.Erdos937Elliptic", "import Elliptic937")
    # convert leaves just the residue-field equality for the positive coefficient.
    solution = solution.replace("  · norm_num [shortB]\n  · decide", "  · decide")
    solution = solution.replace("\nlemma orbit_sample_old_ratio_reduces73",
                                "\nprivate lemma orbit_sample_old_ratio_reduces73")
    solution = solution.replace("#print axioms Erdos937.erdos_937\n", "")
    (root / "Elliptic937.lean").write_text(module(elliptic))
    (root / "Erdos937Solution.lean").write_text(module(solution))


if __name__ == "__main__":
    prepare(Path(__file__).resolve().parent)
