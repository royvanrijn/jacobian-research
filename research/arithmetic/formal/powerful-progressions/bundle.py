"""Build the counting ZIP from this directory and the checked 943 dependency."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
BASE = ROOT / "results" / "square-full-sums-and-triples/erdos943-palomar.zip"
TARGET = ROOT / "unpublished" / "powerful-progressions/erdos937-lean.zip"


def project():
    if sha256(BASE.read_bytes()).hexdigest() != "c3371d66c07d0aa711ce6466fb908e100aa1896092a12ecaf018529468e08f63":
        raise ValueError("Check the updated 943 dependency before repinning")
    with ZipFile(BASE) as z:
        prefix = "erdos943-palomar/"
        files = {path[len(prefix):]: z.read(path) for path in z.namelist()
                 if path.startswith(prefix+"SquareFull/") and not path.endswith("/FCDefs.lean")}
        for name in ("lean-toolchain", "LICENSE"):
            files[name] = z.read(prefix+name)
        manifest = json.loads(z.read(prefix+"lake-manifest.json"))
        manifest["name"] = "Counting937"
        files["lake-manifest.json"] = (json.dumps(manifest, indent=1)+"\n").encode()
        lake = z.read(prefix+"lakefile.toml").decode().split("[[lean_lib]]")[0]
        lake = lake.replace("Powerful943", "Counting937")
        lake = lake.replace('["Erdos943Challenge", "Erdos943Solution"]', '["Counting"]')
        files["lakefile.toml"] = (lake+'[[lean_lib]]\nname = "SquareFull"\n\n'
                                  '[[lean_lib]]\nname = "Counting"\n').encode()
    for name in ("Counting.lean", "Audit.lean", "README.md", "check.py", "replay.sh"):
        files[name] = (HERE / name).read_bytes()
    files["SHA256SUMS"] = "".join(f"{sha256(b).hexdigest()}  {n}\n"
                                   for n,b in sorted(files.items())).encode()
    return files


if __name__ == "__main__":
    with ZipFile(TARGET, "w") as archive:
        for path, data in sorted(project().items()):
            info = ZipInfo("erdos937-lean/" + path, (2026, 12, 14, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    print(sha256(TARGET.read_bytes()).hexdigest(), TARGET.name)
