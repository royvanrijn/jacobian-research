"""Binary checks for STABILIZER_ERASURES.md. Run from the root with Python 3."""
from math import comb

from check_arithmetic_interlace import rank
from check_code_l_values import apply
from check_quantum_codes import matrix
from check_selmer_cuts import dot


def check_graph(graph, *, wheel=False):
    n = len(graph)
    labels = range(1 << n)
    full = (1 << n) - 1
    # Enumerate graph stabilizers, retaining both halves of each Pauli label.
    words = [(x, apply(graph, x)) for x in labels]
    supported = [[(x, z) for x, z in words if not (x | z) & ~a] for a in labels]
    # H is the fundamental adjacency of [I | graph]. Use the two principal
    # blocks for complementary twist supports, before taking any ranks.
    h = [row << n for row in graph] + graph
    forms, mult = [], []
    for a in labels:
        u = (full ^ a) | (a << n)
        forms.append([row & (u if u >> i & 1 else ~u) for i, row in enumerate(h)])
        mult.append(rank(forms[-1]))
        assert mult[a] % 4 == 0
        assert len(supported[a]) << (mult[a] // 4) == 1 << a.bit_count()
        if wheel:
            assert mult[a] == 4 * min(a.bit_count(), n - a.bit_count())

    tests = 0
    for ref in labels:
        if len(supported[ref]) != 1:  # reference must be maximally mixed
            continue
        physical = supported[full ^ ref]
        for t in labels:
            if t & ref:
                continue
            # Directly enumerate the physical centralizer supported on t.
            local = [x for x in labels if not x & ~t]
            centralizer = {(x, z) for x in local for z in local
                           if all(dot(x, b) == dot(z, a) for a, b in physical)}
            assert centralizer == {(x & t, z & t) for x, z in supported[ref | t]}
            delta = mult[ref] + mult[t] - mult[ref | t]
            assert delta >= 0 and delta % 4 == 0
            assert len(centralizer) == len(supported[t]) << (delta // 4)
            # Annihilator of the sum of kernels = intersection of row spaces.
            codim = mult[ref] + mult[t] - rank(forms[ref] + forms[t])
            assert 2 * codim == delta
            tests += 1
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graphs = tests = 0
    for n in range(1, 6):
        for bits in range(1 << comb(n, 2)):
            tests += check_graph(matrix(n, bits))
            graphs += 1
    print(graphs, "graphs through five vertices,", tests, "reference/erasure pairs")
    # Five rim vertices followed by the hub.
    wheel = [(1 << ((i - 1) % 5)) | (1 << ((i + 1) % 5)) | 32 for i in range(5)]
    print("Six-vertex wheel,", check_graph(wheel + [31], wheel=True), "pairs")
