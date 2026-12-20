"""Relative symbols at 354871, no reconstruction or upper dimension as input."""

from io import BytesIO

from check_7223_symbols import Composite
from PIL import Image
from sage.all import GF, identity_matrix
from sage.matrix.matrix_mod2_dense import unpickle_matrix_mod2_dense_v2

REV = bytes(int(f"{255 - i:08b}"[::-1], 2) for i in range(256))


def packed(rows, n):
    if len(rows) * n > 125000000:
        mid = len(rows) // 2
        return packed(rows[:mid], n).stack(packed(rows[mid:], n))
    buf = BytesIO()
    raw = b"".join(z.to_bytes((n + 7) // 8, "little").translate(REV) for z in rows)
    image = Image.frombytes("1", (n, len(rows)), raw)
    del raw
    image.save(buf, format="PNG", compress_level=0)
    data = buf.getvalue()
    M = unpickle_matrix_mod2_dense_v2(len(rows), n, data, len(data), False)
    assert unpack(M) == rows
    return M


def unpack(B):
    image = Image.open(BytesIO(B.__reduce__()[1][2])).convert("1")
    raw = image.tobytes().translate(REV)
    n = B.ncols()
    k = (n + 7) // 8
    return [
        int.from_bytes(raw[i : i + k], "little") & ((1 << n) - 1)
        for i in range(0, len(raw), k)
    ]


def primary(T):
    n = T.nrows()
    L = T.augment(identity_matrix(GF(2), n))
    L.echelonize()
    piv = [j for j in L.pivots() if j < n]
    rank = len(piv)
    assert len(L.pivots()) == n
    pre = L[:rank, n:]
    img = L[:rank, :n]
    K = L[rank:, n:]
    del L
    B = K
    while True:
        coeff = B.matrix_from_columns(piv)
        span = (B + coeff * img).left_kernel().basis_matrix()
        C = K.stack((span * coeff) * pre)
        print("preimage", C.nrows(), flush=True)
        if C.nrows() == B.nrows():
            break
        assert C.nrows() > B.nrows()
        B = C
    return reduced(B)


def reduced(B):
    if B.is_immutable():
        B = B.__copy__()
    B.echelonize()
    assert len(B.pivots()) == B.nrows()
    return B


def restr(T, B):
    tb = B * T
    M = tb.matrix_from_columns(B.pivots())
    assert M * B == tb
    return M


def calc():
    a = [1, 2, 7, 128, 255, 256, 1024, 1821]
    T = packed(a, 11)
    assert unpack(T) == a
    assert all(int(T[i, j]) == (a[i] >> j) & 1 for i in range(8) for j in range(11))
    M = Composite(11, 32261)
    n = len(M.free)
    assert n == 64525
    print("relative", n, flush=True)

    def full(p):
        ans = packed(M.hecke(p), n)
        print("operator", p, flush=True)
        return ans

    B = primary(full(2) + 1)
    assert B.nrows() == 1369
    print("T2", B.nrows(), flush=True)
    B = reduced(primary(restr(full(3), B)) * B)
    assert B.nrows() == 265
    print("T3", B.nrows(), flush=True)
    maps = {}
    for p in (7, 2, 3, 5, 11, 13):
        maps[p] = restr(full(p), B)
        if p == 7:
            t = maps[7]
            b = primary((t**4 + t + 1) * (t**4 + t**3 + t**2 + t + 1))

            # Changing echelon basis necessitates recomputing T7
            B = reduced(b * B)
            maps[7] = restr(full(7), B)
            print("T7", B.nrows(), flush=True)

    return maps


def orbit(A):
    T = A[7]
    n = T.nrows()
    assert n == 256
    for i, p in enumerate([T**4 + T + 1, T**4 + T**3 + T**2 + T + 1]):
        B = (p**128).left_kernel().basis_matrix()
        assert B.nrows() == 128
        D = {k: restr(m, B) for k, m in A.items()}
        t = D[7] ** 256
        one = identity_matrix(GF(2), 128)
        assert not (t**4 + t + 1 if i == 0 else t**4 + t**3 + t**2 + t + 1)
        generators = []
        for k, m in D.items():
            for n1 in D.values():
                assert m * n1 == n1 * m
            c = m**256
            a = next(
                j
                for j in range(16)
                if c == sum((t**b for b in range(4) if j >> b & 1), 0 * one)
            )
            print(k, a)
            generators.append(c + m)

        def basis(X):
            P = {}
            keep = []
            for x in X:
                b = int.from_bytes(
                    Image.open(BytesIO(x.__reduce__()[1][2]))
                    .convert("1")
                    .tobytes()
                    .translate(REV),
                    "little",
                )
                while b:
                    j = b.bit_length()
                    if j not in P:
                        P[j] = b
                        keep.append(x)
                        break
                    b ^= P[j]
            return keep

        E = [one, t, t**2, t**3]
        while True:
            F = basis(E + [g * a for g in generators for a in E])
            if len(F) == len(E):
                break
            E = F
        assert len(E) == 64
        print("algebra", len(E))
        H = []
        while E:
            F = basis(g * a for g in generators for a in E)
            assert len(F) < len(E)
            assert (len(E) - len(F)) % 4 == 0
            H.append((len(E) - len(F)) // 4)
            E = F
        assert H == [[1, 4, 5, 3, 2, 1], [1, 4, 4, 3, 3, 1]][i]
        print("orbit", i, H)


if __name__ == "__main__":
    orbit(calc())
