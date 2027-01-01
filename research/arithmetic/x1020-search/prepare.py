"""Prepare an empty scratch directory with the exact archived search helpers."""

import hashlib
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REV = "8cea0cf2ad1a546fffe25ef8017f5199b8b2be2a"
SHA = {
    "newfamily/scan_rational_nagao_tables_v2.cpp": "f72a59097d4725b174efdeb4e3adbd21d90d1b2867b8dea3471d628e7796d6f9",
    "half_lattice_pointed_sieve.py": "a605962e85ac0db03cfd875e7c36b17faaa059046bf6ba78d49578ee785868e4",
    "alternate_quartic_covers.py": "598f7556333c9d8462f251d97a6d132e0bd672a11861f8c2f142fc4588abe9e5",
    "run_curve385_iterated_half_lattice_search.sage": "c916fa99cb54dc4a0fc2f4965d2a5e55fd22d566392e02659a31a389c382a664",
}


def main():
    if any(Path.cwd().iterdir()):
        raise ValueError("Run prepare.py inside an empty scratch directory")
    for path, digest in SHA.items():
        data = subprocess.check_output(
            ["git", "show", REV + ":research/elliptic-curves/cas/" + path], cwd=HERE
        )
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(path)
        if path.endswith(".sage"):
            # Isolate the CVP routine from the historical experiment driver.
            body = (
                data.decode()
                .split("class CosetOracle:", 1)[1]
                .split("def canonical_height_gram", 1)[0]
            )
            Path("oracle.py").write_text(
                "from fpylll import Enumeration,GSO,IntegerMatrix\nfrom typing import Sequence\nclass CosetOracle:"
                + body
            )
        else:
            Path(Path(path).name).write_bytes(data)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-march=native",
            "-std=c++17",
            "scan_rational_nagao_tables_v2.cpp",
            "-o",
            "scan",
        ],
        check=True,
    )


if __name__ == "__main__":
    main()
