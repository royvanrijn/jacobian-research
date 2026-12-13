"""Replay the pinned EffectiveABC solution and compare the narrow #935 interface.

Run with Python 3.12, an export directory and the Linux Lean 4.36.0 bin
directory. See EFFECTIVE_ABC_POWERFUL_NUMBERS.md for exact inputs and scope.
This is not a Lean compiler or a comparison of the entire Mathlib closure.
"""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
from functools import cache
import hashlib
import json
from pathlib import Path
import subprocess

CHECKERS = {
    "con-leche": "a6380d68b4fb364189821dd4692569c11536de0a1e3aaefea06028c0d67bb193",
    "con-ron": "4e5616d94374cae37324dad2594f6230c2bb2297240249fc78ff508f3bc5acef",
}
EXPORTS = {
    "challenge": "789d48512cf1f4b789714467da754b13258cb6ee7dd31d18f8a60c6eb45aca81",
    "solution": "d7b6cb7657ced57815da34b6ff8e9aa106d4dde956e75b874bec68fa5c65c23b",
}
PREFIX = "OAI.NumberTheory.ABC."
TARGET = PREFIX + "Effective.log_radical_bound"
DEFS = {PREFIX + k for k in ("radical", "Effective.wittLength",
                             "Effective.digitCount", "Effective.heightThreshold")}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_hash(path, expected):
    with path.open("rb") as source:
        actual = hashlib.file_digest(source, "sha256").hexdigest()
    require(actual == expected, f"digest mismatch: {path} ({actual})")


def interface(path, solution):
    # The exports assign unrelated local numbers to names, levels and terms.
    # Retain byte offsets so only the five small trees need to be expanded.
    names = [()]
    levels = [("zero",)]
    offsets = array("Q")
    axioms = set()
    declarations = {}

    def label(idx):
        return ".".join(str(x) for x in names[idx])

    with path.open("rb") as stream:
        pos = 0
        for line in stream:
            obj = json.loads(line)
            if "ie" in obj:
                require(obj["ie"] == len(offsets), "nonsequential term id")
                offsets.append(pos)
            elif "in" in obj:
                require(obj["in"] == len(names), "nonsequential name id")
                if "str" in obj:
                    item = obj["str"]
                    names.append(names[item["pre"]] + (item["str"],))
                else:
                    item = obj["num"]
                    names.append(names[item["pre"]] + (item["i"],))
            elif "il" in obj:
                require(obj.pop("il") == len(levels), "nonsequential level id")
                (kind, value), = obj.items()
                if kind == "param":
                    levels.append((kind, names[value]))
                elif kind == "succ":
                    levels.append((kind, levels[value]))
                else:
                    require(kind in ("max", "imax"), kind)
                    levels.append((kind, *(levels[i] for i in value)))
            elif "axiom" in obj:
                axioms.add(names[obj["axiom"]["name"]])
            elif "thm" in obj or "def" in obj:
                kind = "thm" if "thm" in obj else "def"
                decl = obj[kind]
                key = label(decl["name"])
                if key == TARGET or key in DEFS:
                    require(tuple(key.split(".")) == names[decl["name"]], key)
                    require(key not in declarations and not decl["levelParams"], key)
                    require(kind == ("thm" if key == TARGET else "def"), key)
                    declarations[key] = decl
            pos += len(line)

        require(set(declarations) == DEFS | {TARGET}, str(declarations.keys()))
        expected = {("propext",), ("Classical", "choice"), ("Quot", "sound")}
        if not solution:
            expected.add(("sorryAx",))  # statement template only
        require(axioms == expected, str(axioms))

        @cache
        def term(i):
            stream.seek(offsets[i])
            node = json.loads(stream.readline())
            require(node.pop("ie") == i, "bad term offset")
            (tag, v), = node.items()
            if tag in ("bvar", "natVal", "strVal"):
                return tag, v
            if tag == "const":
                return tag, names[v["name"]], tuple(levels[u] for u in v["us"])
            if tag == "sort":
                return tag, levels[v]
            if tag == "app":
                return tag, term(v["fn"]), term(v["arg"])
            if tag in ("lam", "forallE"):
                return tag, v["binderInfo"], term(v["type"]), term(v["body"])
            if tag == "proj":
                return tag, names[v["typeName"]], v["idx"], term(v["struct"])
            if tag == "letE":
                return tag, v["nondep"], term(v["type"]), term(v["value"]), term(v["body"])
            raise ValueError(tag)

        # Ignore bound variable names (the indices are retained) and theorem
        # proof bodies. Compare the full defining values of all four definitions.
        result = {key: (term(d["type"]), None if key == TARGET else term(d["value"]))
                  for key, d in declarations.items()}
        term.cache_clear()
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports", type=Path)
    parser.add_argument("bin", type=Path)
    args = parser.parse_args()
    challenge = Path(__file__).parent / "sources/openai-effective-abc-challenge-0a7d702b.lean"
    verify_hash(challenge, "6a2d2b454bceeb687029a981fb7bbbaa9acbdcc2249794799e371364b87cdc87")
    paths = {k: args.exports / f"EffectiveABC.{k}.ndjson" for k in EXPORTS}
    for key, path in paths.items():
        verify_hash(path, EXPORTS[key])

    def replay(name):
        tool = (args.bin / name).resolve(strict=True)
        verify_hash(tool, CHECKERS[name])
        run = subprocess.run([tool, "--verified", "--jobs=6", paths["solution"]],
                             text=True, capture_output=True, check=True)
        accepted = f"{name}: accepted 100030 declarations (--verified)"
        require(accepted in (run.stdout + run.stderr).splitlines(), run.stdout + run.stderr)
        return accepted

    with ThreadPoolExecutor(max_workers=2) as pool:
        checks = [pool.submit(replay, name) for name in CHECKERS]
        a = interface(paths["challenge"], False)
        b = interface(paths["solution"], True)
        for key in a:
            require(a[key] == b[key], f"interface mismatch: {key}")
        for task in checks:
            print(task.result())
    print("Matched the target type and four definitions. Solution axioms: Classical.choice, Quot.sound, propext.")


if __name__ == "__main__":
    main()
