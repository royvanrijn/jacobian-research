"""Rebuild the Nam & Nam size result using the existing #939 Lean dependencies.

Arguments are clean checkouts of NathanNam/erdos366-conditional and openai/math.
Build the Beal modules as for check_adjacent_lean.py first. Only the import
closure of Consecutive.lean is needed. No search or conditional theorem is used.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from graphlib import TopologicalSorter
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

NAM = "786dd577ad972747f004230426daedb5290c8178"
MATH = "d8a83e95f2784780115951f4e26343f0de305676"
AXIOMS = "[propext, Classical.choice, Quot.sound]"


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def checkout(root, revision):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=root, text=True).strip()

    require(git("rev-parse", "HEAD") == revision, f"wrong revision in {root}")
    require(not git("status", "--porcelain", "--untracked-files=no"), f"dirty sources in {root}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nam", type=Path)
    parser.add_argument("math", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    nam, math = args.nam.resolve(), args.math.resolve()
    checkout(nam, NAM)
    checkout(math, MATH)
    lean = math / "lean"
    libs = [lean / ".lake/build/lib/lean"]
    for package in json.loads((nam / "lake-manifest.json").read_text())["packages"]:
        source = lean / ".lake/packages" / package["name"]
        checkout(source, package["rev"])
        libs.append(source / ".lake/build/lib/lean")
    version = subprocess.check_output(["lean", "--version"], cwd=nam, text=True)
    require("version 4.34.1," in version, version)
    print(version.strip(), flush=True)

    # The pinned project files use one import per line. Reject a changed closure.
    graph, shared = {}, set()

    def visit(name):
        if name in graph or name in shared:
            return
        path = Path(name.replace(".", "/") + ".lean")
        content = (nam / path).read_bytes()
        if name.startswith("OAI."):
            require(content == (lean / path).read_bytes(), f"source mismatch {name}")
            require((libs[0] / path.with_suffix(".olean")).is_file(), f"build {name} first")
            shared.add(name)
        else:
            graph[name] = []
        for dep in re.findall(r"^(?:public )?import (?:all )?([\w.]+)", content.decode(), re.M):
            if (nam / (dep.replace(".", "/") + ".lean")).is_file():
                visit(dep)
                if name in graph and dep in graph:
                    graph[name].append(dep)

    visit("Consecutive")
    require((len(graph), len(shared)) == (43, 809), "unexpected import closure")
    print("Matched 809 OAI sources. Reusing compiled OAI and Mathlib.", flush=True)
    with tempfile.TemporaryDirectory() as out:
        env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, [out, *libs])))

        def build(name):
            run = subprocess.run(["lean", "-j2", "-DautoImplicit=false", "-DwarningAsError=true",
                                  "-o", f"{out}/{name}.olean", f"{name}.lean"],
                                 cwd=nam, env=env, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True)
            require(run.returncode == 0, f"{name}: {run.stdout}")
            if name == "Consecutive":
                for theorem in ("comparison", "uniform", "original_bound", "three_three",
                                "powerful_three", "by_square_part"):
                    line = f"'Consecutive366.{theorem}' depends on axioms: {AXIOMS}"
                    require(line in run.stdout.splitlines(), run.stdout)
                print(run.stdout, end="")

        order = TopologicalSorter(graph)
        order.prepare()
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            while order.is_active():
                batch = order.get_ready()
                list(pool.map(build, batch))
                order.done(*batch)
                print("Built", *batch, flush=True)

        bridge = Path(__file__).resolve().with_name("NamCenter.lean")
        run = subprocess.run(["lean", "-DwarningAsError=true", str(bridge)], cwd=nam, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        require(run.returncode == 0 and
                f"'NamCenter.width_three' depends on axioms: {AXIOMS}" in run.stdout.splitlines(),
                run.stdout)
        print(run.stdout, end="")


if __name__ == "__main__":
    main()
