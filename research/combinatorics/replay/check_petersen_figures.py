"""Cross-check Figs. 6–8 of arXiv:2608.10028v4, HoG and both C++ inputs."""
from hashlib import sha256
from itertools import combinations
from math import dist
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions")

# entity.canonicalForm at https://houseofgraphs.org/api/graphs/{id}, 2026-12-29.
# Each map is graph6 index -> checker vertex. No isomorphism library needed.
HOG = {
    57278: (
        'ss?GO?@?O??@?A???????????@???G??C?@H??C???A??_???_B??_C??_@G?@_??A????O??G@???O?_??c?_??C??B???????@?O????@????C?_???A__???@_??_?????GC?????I?????@????_?A?G???@????C?A??????A??????BG?????B?C??????CG??????CA??????OH??????GC',
        (20, 33, 22, 23, 0, 1, 5, 8, 9, 13, 45, 47, 48, 37, 32, 31, 35, 39, 41, 38, 40, 28, 44, 42, 43, 46,
         49, 29, 12, 15, 14, 11, 10, 34, 4, 3, 2, 7, 6, 26, 30, 36, 27, 50, 16, 19, 51, 25, 18, 24, 21, 17)),
    57244: (
        'ss?GO???W@???O?C????C??K??_??G????@@?????A?_?A_???Q???K??@O?C??H@???o?a???AO????H????C????@??????C??_@?A?????O?G?_?????_????GO???????????K?????@O????K???????c??????g??????P??_?????Gc??????KO??????_O?????A?A???????H???????D',
        (5, 7, 0, 3, 14, 12, 11, 41, 40, 38, 37, 20, 36, 44, 25, 28, 30, 26, 27, 46, 49, 42, 43, 31, 48, 47,
         32, 29, 45, 35, 39, 33, 22, 23, 21, 50, 17, 13, 15, 9, 10, 8, 34, 18, 24, 51, 16, 19, 2, 4, 6, 1)),
}

# Fig. 6 in paint order. Within each of the three clockwise arms, first
# the outer square, then the joint, then the inner square. Each perimeter
# starts at its upper right corner and proceeds counterclockwise in the
# orientation of the top arm. The three centre dots overprint each other.
LOCAL = (0, 1, 2, 7, 4, 6, 3, 5, 16, 8, 9, 10, 15, 12, 14, 11, 13)
PHI = tuple(b + x for b in (0, 17, 34) for x in LOCAL) + (51,)


def edge(i, j):
    assert i != j
    return min(i, j), max(i, j)


def relabel(edges, perm):
    assert sorted(perm) == list(range(52))
    return {edge(perm[i], perm[j]) for i, j in edges}


def squares(switched):
    # Manual transcription. Perimeters have two crossbars between midpoints.
    edges = set()
    for b in (0, 17, 34):
        for a in (b, b + 9):
            edges.update(edge(a + i, a + (i+1) % 8) for i in range(8))
            edges.update([edge(a+1, a+5), edge(a+3, a+7)])
        edges.update([edge(b+4, b+11), edge(b+6, b+8),
                      edge(b+8, b+9), edge(b+8, 51)])
        c = (b+17) % 51
        x, y = (13, 2) if switched and b == 17 else (2, 13)
        edges.update([edge(b, c+x), edge(b+15, c+y)])
    assert len(edges) == 78
    return edges


def trace(pdf):
    import pymupdf
    assert sha256(pdf.read_bytes()).hexdigest() == (
        '655b396ef336b37e04169e0c58f6f283e2e2a8ef15aa21a57b9ae360553fa3b7')
    with pymupdf.open(pdf) as doc:
        page = doc[8].get_drawings()
        drawing = [p for p in page if p['rect'].y1 < 255]
        dots = [p['rect'] for p in drawing if p['type'] == 'fs']
        assert len(dots) == 54
        centres = [((r.x0+r.x1)/2, (r.y0+r.y1)/2) for r in dots]
        assert all(dist(centres[i], centres[17]) < .5 for i in (35, 53))
        points = [v for i, v in enumerate(centres) if i % 18 != 17] + [centres[17]]

        def vertex(pt):
            choices = [i for i, v in enumerate(points) if dist(v, pt) < 1.25]
            assert len(choices) == 1
            return choices[0]

        edges = []
        curves = []
        for p in drawing:
            if p['type'] == 'fs':
                continue
            items = p['items']
            a, z = items[0][1], items[-1][-1]
            if p['color'] == (0, 0, 0):
                # Split the thin black segments at dots only. A crossing
                # of two segments without a dot contributes no vertex.
                assert len(items) == 1 and items[0][0] == 'l'
                on = sorted((dist(a, v), i) for i, v in enumerate(points)
                            if i in (vertex(a), vertex(z)) or
                            dist(a, v)+dist(v, z) < dist(a, z)+.05)
                assert {on[0][1], on[-1][1]} == {vertex(a), vertex(z)}
                edges.extend(edge(u, v) for (_, u), (_, v) in zip(on, on[1:]))
            elif p['color'][1]:  # green polyline
                edges.append(edge(vertex(a), vertex(z)))
            else:  # each outer or inner arc has a blue half and a red half
                curves.append((vertex(a), z, p['color'][0]))
        assert len(edges) == 72 and len(curves) == 12
        for u, x, r in curves:
            matches = [v for v, y, s in curves if r != s and dist(x, y) < .5]
            assert len(matches) == 1
            if not r:
                edges.append(edge(u, matches[0]))
        assert len(set(edges)) == len(edges) == 78

        # Figs. 7 and 8 only draw the arms as discs. Match the bottom
        # blue and red arcs by their colour-change points. In each disc
        # the outer tip is lower on the page than the inner one.
        def bottom(paths, floor):
            red, blue = [], []
            for p in paths:
                if p['type'] != 's' or p['rect'].y0 < floor:
                    continue
                a, z = p['items'][0][1], p['items'][-1][-1]
                if p['color'][0]:
                    red.append((z.y, a))
                if p['color'][2]:
                    blue.append((a.y, z))
            assert len(red) == len(blue) == 2
            return [(i, j) for i, (_, x) in enumerate(sorted(blue))
                    for j, (_, y) in enumerate(sorted(red)) if dist(x, y) < .5]

        assert bottom(page, 435) == [(0, 0), (1, 1)]
        assert bottom(doc[10].get_drawings(), 160) == [(0, 1), (1, 0)]
        assert set(edges) == squares(False)
        switched = set(edges) - {edge(17, 36), edge(32, 47)}
        switched.update([edge(17, 47), edge(32, 36)])
        assert switched == squares(True)
        print('PDF: 52 dots after merging the centre, 78 edges, F2–F3 switch checked')


def graph6(s):
    assert len(s) == 222 and s[0] == 's'
    pairs = ((i, j) for j in range(52) for i in range(j))
    bits = ((ord(c)-63) >> k & 1 for c in s[1:] for k in reversed(range(6)))
    return {pair for pair, bit in zip(pairs, bits, strict=True) if bit}


def diameter(edges):
    d = [[0 if i == j else 1 if edge(i, j) in edges else 52
          for j in range(52)] for i in range(52)]
    for k in range(52):
        for row in d:
            for j in range(52):
                row[j] = min(row[j], row[k]+d[k][j])
    return max(map(max, d))


def checker_inputs():
    # Build an adapter to the original graph constructors, without invoking
    # their search entry points. The renamed main functions are never called.
    source = """
#define main unused_first
#include "check_petersen_52.cpp"
#undef main
#define main unused_second
#include "check_petersen_words.cpp"
#undef main
int main() {
    for (int mask : {0, 2}) {
        auto g = make_graph(mask);
        Audit a(mask);
        for (int v = 0; v < 52; ++v) {
            assert(g[v] == a.adj[v]);
            cout << g[v] << " ";
        }
        cout << endl;
    }
}
"""
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/'inputs'
        subprocess.run(['g++', '-std=c++20', '-Wno-return-type', '-I',
                        str(Path(__file__).resolve().parent), '-x', 'c++', '-', '-o', exe],
                       input=source, text=True, check=True)
        for line in subprocess.check_output([exe], text=True).splitlines():
            rows = list(map(int, line.split()))
            assert len(rows) == 52
            yield {(i, j) for i, j in combinations(range(52), 2) if rows[i] >> j & 1}


if __name__ == '__main__':
    if len(sys.argv) == 2:
        trace(Path(sys.argv[1]))
    else:
        assert len(sys.argv) == 1
        print('No PDF argument. Checking the transcription and certificates only.')
    for (num, mask, ident, diam), target in zip(
            [(6, 0, 57278, 8), (8, 2, 57244, 7)], checker_inputs(), strict=True):
        drawing = squares(mask != 0)
        code, perm = HOG[ident]
        assert relabel(drawing, PHI) == target == relabel(graph6(code), perm)
        assert diameter(target) == diam
        assert relabel(drawing, (PHI[1], PHI[0])+PHI[2:]) != target
        print(f'Fig. {num}: mask {mask}, HoG {ident}, diameter {diam}, 78/78 edges')
