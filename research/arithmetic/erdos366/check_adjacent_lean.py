"""Check Erdos366AdjacentFull.lean against the Family 385 Beal formalization.

The argument is a checkout of openai/math at the pinned release in which the modules
listed below are already built, for example by verify_erdos_939_height.py.  With --build
the modules are built first.  The checker runs Lean on the file and compares the axiom
list of each theorem.  It makes no proof export and no verified-mode replay.
See ERDOS_366_FULL_NEIGHBORS.md.
"""
import argparse
from pathlib import Path
import subprocess

RELEASE = "d8a83e95f2784780115951f4e26343f0de305676"
MODULES = ("SpectralBound.Inequality", "Cyclic.LocalEstimate", "Cyclic.Bridge", "Cyclic.Rational")
SOURCE = Path(__file__).resolve().with_name("Erdos366AdjacentFull.lean")
THEOREMS = ("six_then_three", "three_then_six", "five_then_three", "three_then_five",
            "erdos_366_six_full", "erdos_366_weaker_six_full", "no_consecutive_four_full")
AXIOMS = "[propext, Classical.choice, Quot.sound]"


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("math", type=Path)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    root = args.math.resolve()
    project = root / "lean"
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    require(head == RELEASE, f"wrong revision {head}")
    tracked = subprocess.check_output(["git", "status", "--porcelain", "--untracked-files=no"], cwd=root)
    require(not tracked, "changed sources in the release checkout")
    if args.build:
        subprocess.run(["lake", "build", *(f"+OAI.NumberTheory.Beal.{m}:olean" for m in MODULES)],
                       cwd=project, check=True)
    for module in MODULES:
        olean = project / ".lake/build/lib/lean/OAI/NumberTheory/Beal" / (module.replace(".", "/") + ".olean")
        require(olean.is_file(), f"module {module} is not built")
    run = subprocess.run(["lake", "env", "lean", str(SOURCE)], cwd=project,
                         stdout=subprocess.PIPE, text=True)
    lines = run.stdout.splitlines()
    require(run.returncode == 0, "Lean rejected the file:\n" + run.stdout)
    require(not any("sorry" in line or "error" in line for line in lines), run.stdout)
    for name in THEOREMS:
        expected = f"'Erdos366Adjacent.{name}' depends on axioms: {AXIOMS}"
        require(expected in lines, f"axiom check failed for {name}")
        print(expected)
    print(f"Lean accepted {SOURCE.name} at {RELEASE[:8]}; {len(THEOREMS)} axiom lists checked.")


if __name__ == "__main__":
    main()
