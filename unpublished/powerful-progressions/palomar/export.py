"""Package only the local replay recipe. Fetch upstream code at replay time."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
FILES = ("README.md", "formalization.yaml", "comparator.json", "lean-toolchain",
         "lake-manifest.json", "lakefile.toml", "Audit.lean", "Erdos937Challenge.lean",
         "check.py", "prepare.py", "Apache-2.0.txt")


if __name__ == "__main__":
    target = HERE.parent / "erdos937-palomar.zip"
    with ZipFile(target, "w") as archive:
        for name in sorted(FILES):
            info = ZipInfo("erdos937-palomar/" + name, (2026, 12, 14, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, (HERE/name).read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=9)
    print(sha256(target.read_bytes()).hexdigest(), target.name)
