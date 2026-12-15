"""Build the Family 385 height proof and replay the proof of the reduction.

Inputs are checkouts of openai/math and leanprover/lean4export, and the Linux
bin directory for Lean 4.36.0. See ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md.
The numeric search in the premise is deliberately outside this verifier.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

RELEASE = "d8a83e95f2784780115951f4e26343f0de305676"
EXPORTER = "076e8e57707e813375e8f9da8bf989799ace9680"
LEAN = "5045d0056413266e57c625dcd7c365b10e377c52"
KERNELS = {
    "con-ron": "4e5616d94374cae37324dad2594f6230c2bb2297240249fc78ff508f3bc5acef",
    "con-leche": "a6380d68b4fb364189821dd4692569c11536de0a1e3aaefea06028c0d67bb193",
}
MODULES = ("SpectralBound.Inequality", "Cyclic.LocalEstimate", "Cyclic.Bridge", "Cyclic.Rational")
SOURCE = Path(__file__).resolve().with_name("Erdos939.lean")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def revision(root, commit):
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True)
    require(head.strip() == commit, f"wrong revision in {root}")
    status = subprocess.check_output(["git", "status", "--porcelain"], cwd=root)
    require(not status, f"changed sources in {root}")


def check_export(path):
    # The exporter writes name components before their uses. Inspect all axiom
    # declarations and check that all three named theorems actually have proofs.
    names = [""]
    axioms = set()
    theorems = set()
    with path.open("rb") as data:
        meta = json.loads(next(data))["meta"]
        require(meta["lean"]["githash"] == LEAN, "unexpected toolchain")
        for line in data:
            if not line.startswith((b'{"in":', b'{"axiom":', b'{"thm":')):
                continue
            obj = json.loads(line)
            if "in" in obj:
                part = obj.get("str") or obj["num"]
                parent = names[part["pre"]]
                component = part.get("str") if "str" in part else str(part["i"])
                require(obj["in"] == len(names), "nonsequential name")
                names.append(f"{parent}.{component}" if parent else component)
            elif "axiom" in obj:
                axioms.add(names[obj["axiom"]["name"]])
            else:
                thm = obj["thm"]
                name = names[thm["name"]]
                if name.startswith("Erdos939.") and "value" in thm:
                    theorems.add(name)
    require(axioms == {"propext", "Classical.choice", "Quot.sound"}, axioms)
    for name in ("fourFullHeight", "sumHeight", "exclusionOfScan"):
        require("Erdos939." + name in theorems, f"missing proof of {name}")
    print("Proof export SHA-256", digest(path), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("math", "exporter", "bin"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    project = args.math.resolve() / "lean"
    revision(project.parent, RELEASE)
    revision(args.exporter, EXPORTER)
    for name, expected in KERNELS.items():
        require(digest(args.bin / name) == expected, f"wrong checker {name}")

    def lake(*cmd, **kwargs):
        return subprocess.run(["lake", *cmd], cwd=project, check=True, **kwargs)

    lake("build", *(f"+OAI.NumberTheory.Beal.{m}:olean" for m in MODULES))
    exporter = args.exporter.resolve() / ".lake/build/bin/lean4export"
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        local = work / SOURCE.name
        shutil.copyfile(SOURCE, local)
        result = lake("env", "lean", f"--root={work}", "-o", work / "Erdos939.olean",
                      local, stdout=subprocess.PIPE, text=True)
        print(result.stdout, end="")
        for theorem in ("fourFullHeight", "sumHeight", "exclusionOfScan"):
            msg = f"'Erdos939.{theorem}' depends on axioms: [propext, Classical.choice, Quot.sound]"
            require(msg in result.stdout.splitlines(), f"axiom check failed for {theorem}")
        export = work / "height.ndjson"
        with export.open("wb") as stream:
            lake("env", "bash", "-ec", 'export LEAN_PATH="$1:$LEAN_PATH"; exec "$2" '
                 'Erdos939 -- Erdos939.exclusionOfScan', "export", work, exporter, stdout=stream)
        check_export(export)
        for name in KERNELS:
            run = subprocess.run([args.bin / name, "--verified", "--jobs=5", export],
                                 capture_output=True, text=True)
            report = run.stdout + run.stderr
            print(report, end="", flush=True)
            require(run.returncode == 0 and f"{name}: accepted " in report
                    and "declarations (--verified)" in report, f"replay failed for {name}")


if __name__ == "__main__":
    main()
