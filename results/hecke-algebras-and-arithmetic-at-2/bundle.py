"""Pack or check the portable computations from the recorded research snapshot."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
META = json.loads((ROOT / "metadata.json").read_text())
REV = META["computation_snapshot"]
BASE = "research/arithmetic/hecke-slice-profiles"
OUT = ROOT / "computations.zip"
PREFIX = "hecke-algebras-and-arithmetic-at-2/"
CODE = re.compile(r"\b[A-Za-z0-9_]+\.(?:py|gp|cpp|sh)\b")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def sources():
    """Package the maintained replay code, its helper modules, and exact data."""
    paths = ["replay", "fingerprint", "data", "src/decode2.py",
             "check_arithmetic_fingerprints.py", "check_slice_profiles.py"]
    archive = git("archive", "--format=zip", f"{REV}:{BASE}", *paths)
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        files = {f.filename: z.read(f) for f in z.infolist() if not f.is_dir()}
    # Only the historical table decoder needs path substitutions. Never write
    # to the stored input tables. Keep its mathematical operations unchanged.
    path = "src/decode2.py"
    decoder = files[path].decode()
    before = "'/home/claude/kw/records.json'"
    after = "'/home/claude/kw/decoded_gf2_%s.json'"
    assert before in decoder and after in decoder
    files[path] = decoder.replace(before, "'data/records.json'").replace(
        after, "'decoded_gf2_%s.json'").encode()
    # Keep the identities next to their proof in the notes. Export their
    # literal GP blocks so a reader can run them without the repository.
    for note, target, count in (("VARIETIES", "quartics", 1), ("NORMS", "norms", 2)):
        path = f"research/arithmetic/HECKE_KUMMER_{note}.md"
        blocks = re.findall(rb"```gp\n(.*?)```", git("show", f"{REV}:{path}"), re.S)
        if len(blocks) != count:
            raise ValueError(f"Expected {count} GP blocks in {path}")
        files[f"replay/check_kummer_{target}.gp"] = b"".join(blocks)
    # Export the cotangent checks in proof order. The later field
    # examples call the GP function defined in the transverse case.
    note = "research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md"
    text = git("show", f"{REV}:{note}")
    for lang, count in (("gp", 4), ("py", 3)):
        blocks = re.findall(rb"^~~~" + lang.encode() + rb"\n(.*?)^~~~$", text, re.M | re.S)
        if len(blocks) != count:
            raise ValueError(f"Expected {count} {lang} blocks in {note}")
        code = b"\n".join(blocks)
        if lang == "py":
            code = code.replace((BASE + "/data").encode(), b"data")
        files[f"replay/check_cotangent_rows.{lang}"] = code
    return files


def commands(files):
    by_name = {Path(p).name: p for p in files}
    commands = (ROOT / "replay-commands.txt").read_text().splitlines()
    rows = ["# Computations by volume and paper", "",
            "Use the commands below from the extracted directory. The paper lists",
            "identify programs cited by name. Some programs serve several papers.",
            "See computations-index.pdf for the full list of levels and inputs.", ""]
    for folder in META["papers"]:
        d = ROOT / folder
        m = json.loads((d / "metadata.json").read_text())
        rows += ["## " + m["number"] + ". " + m["short_title"], ""]
        by_section = {}
        for tex in sorted(d.glob("*.tex")):
            if tex.name == "computations.tex":
                continue
            for name in set(CODE.findall(tex.read_text().replace(r"\allowbreak{}", "").replace(r"\_", "_"))):
                by_section.setdefault(by_name[name], []).append(tex.stem)
        for path, sections in sorted(by_section.items()):
            rows.append(f"- [{path}]({path}) ({', '.join(sections)})")
        rows.append("")
    rows += ["## Individual replay commands", "",
             "Choose one command at a time. Some require many hours or several GiB.",
             "Read the script header for its inputs, runtime and possible output files.",
             "Use a fresh extraction for any run that regenerates stored data.", "",
             "~~~sh", *commands, "~~~", ""]
    for line in commands:
        names = CODE.findall(line)
        if not names or not all(by_name[name] in line for name in names):
            raise ValueError(f"Unresolved command {line}")
    return "\n".join(rows).encode()


def package():
    files = sources()
    files["COMMANDS.md"] = commands(files)
    files["computations-index.pdf"] = (ROOT / "computations-index.pdf").read_bytes()
    files["README.md"] = (ROOT / "computations.md").read_bytes()
    files["SOURCE.txt"] = (f"royvanrijn/jacobian-research\n{REV}\n{BASE}\n").encode()
    files["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {path}\n"
        for path, data in sorted(files.items())).encode()
    packed = io.BytesIO()
    with zipfile.ZipFile(packed, "w") as archive:
        for path, data in sorted(files.items()):
            item = zipfile.ZipInfo(PREFIX + path, (2026, 12, 23, 0, 0, 0))
            item.create_system = 3
            mode = 0o755 if path.endswith(".sh") else 0o644
            item.external_attr = (0o100000 | mode) << 16
            archive.writestr(item, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(packed) as archive:
        assert archive.testzip() is None
        assert all(archive.read(PREFIX + path) == data for path, data in files.items())
    print(len(files), "files including", sum(bool(CODE.fullmatch(Path(p).name)) for p in files),
          "programs and supporting code,", sum(p.startswith("data/") for p in files), "data files")
    return packed.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compare without writing.")
    check = parser.parse_args().check
    content = package()
    digest = hashlib.sha256(content).hexdigest() + "  " + OUT.name + "\n"
    checksum = OUT.with_suffix(".zip.sha256")
    if check:
        if OUT.read_bytes() != content or checksum.read_text() != digest:
            raise SystemExit("The archive or its digest differs from this build.")
    else:
        OUT.write_bytes(content)
        checksum.write_text(digest)
    print(digest, end="")


if __name__ == "__main__":
    main()
