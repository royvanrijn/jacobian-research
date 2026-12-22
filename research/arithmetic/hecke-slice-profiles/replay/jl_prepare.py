"""Rebuild both Brandt sets and lift the T3 primary subspaces. Run via check_jl_minima.py."""

from sage.all import GF, matrix
from sage.env import SAGE_LOCAL
from check_integral_jl import classes, shells
from pathlib import Path
import numpy as np
from scipy.linalg.blas import sgemm
import subprocess as sp
import os, sys


def adapt(m):
    t = np.fromfile(m + "3", dtype=np.int32).reshape(-1, 4)
    f = open(m + "b", "rb")
    d = int.from_bytes(f.read(4), "little")
    a = np.unpackbits(
        np.fromfile(f, dtype=np.uint8).reshape(len(t), -1), bitorder="little", axis=1
    )[:, :d].copy()
    piv = {}
    for i, row in enumerate(np.packbits(a, axis=1)):
        x = int.from_bytes(row, "little")
        while x:
            j = x.bit_length() - 1
            if j not in piv:
                piv[j] = x, i
                break
            x ^= piv[j][0]
        if len(piv) == d:
            break
    idx = [i for x, i in piv.values()]

    def mat(x):
        return matrix(GF(2), np.array(x, dtype=np.int32))

    h = mat(a[idx]).inverse() * mat(a[idx] ^ np.bitwise_xor.reduce(a[t[idx]], axis=1))
    p = h
    A = matrix(GF(2), 0, d)
    while True:
        A = A.stack(p.right_kernel().basis_matrix())
        if not p:
            break
        p *= h
    B = A[list(A.pivot_rows())].T
    k = B.inverse() * h * B
    print(k.rank(), d, flush=True)
    B = np.array(B, dtype=np.uint8)
    with open(m + "c", "wb") as f:
        f.write(int(d).to_bytes(4, "little"))
        for j in range(0, len(a), 4000):
            V = sgemm(1.0, a[j : j + 4000], B).astype(np.uint32)
            np.packbits(
                np.pad(V & 1, ((0, 0), (0, (-d) % 64))), axis=1, bitorder="little"
            ).tofile(f)


def run():
    assert __debug__ and sys.byteorder == "little"
    src = Path(__file__).resolve().parent
    prefix = str(SAGE_LOCAL)
    cc = [
        os.environ.get("CXX", "g++"),
        "-O3",
        "-march=native",
        "-std=c++17",
        "-fopenmp",
    ]
    # Specialise the existing primary-space code to the two finite sets.
    s = (src / "integral_jl.cpp").read_text()
    assert s.count("const int n = 93312;") == 1
    Path("primary.cpp").write_text(
        s.replace(
            "const int n = 93312;\nint main() {",
            "int main(int argc,char** argv) { const int n=atoi(argv[1]);",
        )
    )
    for f, g in [(Path("primary.cpp"), "primary"), (src / "jl_lift.cpp", "lift")]:
        sp.run(
            cc
            + [
                f,
                "-I" + prefix + "/include",
                "-L" + prefix + "/lib",
                "-Wl,-rpath," + prefix + "/lib",
                "-lm4ri",
                "-o",
                g,
            ],
            check=True,
        )
    sp.run(
        cc
        + [
            "-fsanitize=signed-integer-overflow",
            "-fno-sanitize-recover=all",
            src / "jl_definite.cpp",
            "-o",
            "definite",
        ],
        check=True,
    )
    sp.run(cc + ["-shared", "-fPIC", src / "jl_mul.cpp", "-o", "fast.so"], check=True)
    sp.run(["./definite"], check=True)
    flags = classes(shells([1, 3, 5, 2, 7, 41, 61, 13, 17, 23, 11, 19, 29, 31, 37, 43]))
    flags[3].tofile("m3")
    np.savez("flags", **{str(q): x for q, x in flags.items()})
    del flags
    for m, n in [("m", 93312), ("h", 86000)]:
        with open(m + "3", "rb") as r, open(m + "b", "wb") as w:
            sp.run(["./primary", str(n)], check=True, stdin=r, stdout=w)
        adapt(m)
        sp.run(["./lift", m, str(n), "30"], check=True)


if __name__ == "__main__":
    run()
