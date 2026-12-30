"""Replay the three-projection obstruction in KEMPE_THREE.md (standard library)."""
from collections import Counter
from string import ascii_letters

from check_kempe_common import (
    CENTRE, bits, conflicts, mask, parts, projections, proper, strands, switch_search,
)
from check_kempe_cuts import complete, components, vertices
from check_kempe_five import verify_surface

ROWS = (
    "bJCeS,aJHGS,mGHMO,iksujt,aCPRS,yzECB,oqAzMO,ikpwAz,dkhzt,dtyFu,"
    "dihps,zEJHM,cGQDO,vILDQN,gqrxILO,hksxrw,gorwA,oqwpx,dkpxu,dizyj,"
    "djFxs,nIxFN,hprqA,orpsuFvI,fztjFKB,fytihAgMlE,gqwhz,fyKPC,aePBfEJ,"
    "mOLnQ,fzlJC,juxvNKy,bHcmQRS,bGcMlJ,nvxoL,abHlEC,yBPQNF,nDOoI,"
    "cHlzgO,nvFKQ,cmDLogM,eCBKQR,mDnNKPRG,ePQGS,abGRe"
)
OLD = "313100323203100332203211310213200230110323212"
NEW = "202111232002011132332300201302311321001232303"
V = (1 << 45) - 1
RIM = mask("gorwA")
E = V ^ RIM ^ CENTRE


def instance():
    assert CENTRE == mask("q")
    rows = ROWS.split(",")
    assert len(rows) == len(OLD) == len(NEW) == 45
    assert all(len(set(row)) == len(row) for row in rows)
    links = [list(map(ascii_letters.index, row)) for row in rows]
    faces = {tuple(sorted((i, j, row[k - 1]))) for i, row in enumerate(links)
             for k, j in enumerate(row)}
    assert verify_surface(faces) == list(map(set, links))
    adj = list(map(mask, rows))
    v = ascii_letters.index("q")
    assert rows[v] == "gorwA" and OLD[v] == "3"
    assert [len(rows[j]) for j in links[v]] == [6, 7, 5, 5, 5]
    assert "".join(OLD[j] for j in links[v]) == "30210"
    ring = "hpxILOMz"
    assert {i for i in vertices(E) if adj[i] & RIM} == set(vertices(mask(ring)))
    for i, ch in enumerate(ring):
        assert adj[ascii_letters.index(ch)] & mask(ring) == mask(ring[i-1] + ring[(i+1) % 8])
    assert len(list(components(adj, E))) == 1
    x, y = bits(OLD)
    assert proper(adj, V ^ CENTRE, x, y)
    for a, marks in ((x, "gw"), (y, "gr")):
        assert RIM & a == mask(marks)
        assert any(p & RIM == mask(marks) for p in components(adj, a ^ CENTRE))
        assert next(complete(adj, a), None) is None
    return adj, x, y


def count_marks(a, w):
    assert a & w & CENTRE
    return ((a ^ w) & a & RIM).bit_count()


def separated(adj, d, pairs):
    """Some named pair has equal d but lies in different components."""
    blocks = list(parts(adj, V, d))
    assert len(blocks) >= 3
    return any((d & p) in (0, p) and all(b & p != p for b in blocks) for p in map(mask, pairs))


def check_witness(adj, x, y, near):
    # The last held bit is z. Read the other coordinate w for the repair.
    w, z = bits(NEW)
    t = (x ^ mask("xFK")) & E
    assert z in near and w not in near and proper(adj, V, w, z)
    assert mask("xFK") in parts(adj, E, y)
    assert proper(adj, E, t, y)
    assert (y ^ z) & E == mask("jpt")
    assert {mask("jt"), mask("p")} <= set(parts(adj, E, t))
    assert proper(adj, E, t, z)
    assert (t ^ w) & E == E ^ mask("djkpxFK")
    assert mask("djkpxFK") in parts(adj, E, z)
    for a, sizes in ((x, [6, 39]), (y, [21, 24])):
        assert count_marks(a, w) == 2
        assert sorted(b.bit_count() for b in parts(adj, V, a ^ w)) == sizes
    print("held y, t, z", y, t, z, "repair w", w)


def contact_example():
    rows = ("bcdefg,acihg,abijd,acjkle,adlmnf,aenog,abhof,bgopi,bcjrqph,cdkri,"
            "djrsl,demsk,elstn,efopqtm,fghpn,hiqno,ipntr,ijkstq,klmtr,mnqrs").split(",")
    links = [list(map(ascii_letters.index, row)) for row in rows]
    faces = {tuple(sorted((i, j, row[k - 1]))) for i, row in enumerate(links)
             for k, j in enumerate(row)}
    assert verify_surface(faces) == list(map(set, links))
    adj = list(map(mask, rows))
    all_v = (1 << len(adj)) - 1
    old = "23131012021032313320"
    new = "23131010201032310321"
    assert len(rows) == len(old) == len(new) == 20
    x, y = bits(old)
    w, z = bits(new)
    rim = list(map(ascii_letters.index, "irtnp"))
    assert CENTRE == mask("q") and adj[ascii_letters.index("q")] == mask("irtnp")
    assert [len(rows[i]) for i in rim] == [7, 6, 5, 7, 5]
    assert "".join(old[i] for i in rim) == "03021" and x & y & CENTRE
    outside = all_v ^ mask("qirtnp")
    assert proper(adj, all_v ^ CENTRE, x, y)
    for a, path in ((x, "rkdcbgop"), (y, "rsmn")):
        assert mask(path) & a == mask(path)
        assert all(mask(j) & adj[ascii_letters.index(i)] for i, j in zip(path, path[1:]))
        assert next(complete(adj, a), None) is None
    u = outside & ((adj[rim[0]] & y & ~x) | (adj[rim[2]] & x & ~y))
    assert u == mask("hj") and outside & ~x & ~y == mask("fl")
    assert all(not adj[i] & mask("hjfl") for i in vertices(u))
    assert proper(adj, all_v, w, z) and proper(adj, outside, x, z)
    assert y ^ z == mask("qihj") and len(list(parts(adj, all_v, y ^ z))) == 2
    assert y & mask("irtnp") == mask("rn")
    print("contact example", len(adj), "vertices, high repair through both marks")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    adj, x, y = instance()
    total, targets = projections(adj)
    assert (total, len(targets)) == (81368, 62370)
    print("full colourings and target cuts", total, len(targets))
    near = set()
    for name, f, other, lengths, sizes, distinct, success, hits in (
        ("x", x, y, [10, 60], [8, 16, 16, 16], 49, 0, (0, 0)),
        ("y", y, x, [8, 8, 15, 40], [4]*4 + [8]*8 + [32]*4, 136, 34, (32, 24)),
        ("x+y", x ^ y, x, [19, 22, 30], [4, 8, 8, 16, 16, 16, 16, 32], 97, 29, (27, 27)),
    ):
        choices, count, reached = switch_search(adj, E, f, other)
        assert (choices, count, len(reached)) == (sizes, distinct, success)
        paths = strands(adj, E, f)
        assert list(map(len, paths)) == lengths
        assert reached == {z for z in targets if not conflicts(paths, z)}
        assert not near & reached
        near.update(reached)
        assert tuple(sum(count_marks(a, z) > 0 for z in reached) for a in (x, y)) == hits
        print(name, "phases", choices, "distinct", count, "targets", len(reached), "marked", hits)

    assert len(near) == 63
    for z in near:
        assert all(((f ^ z) & E) not in (0, E) and not proper(adj, E, f, z)
                   for f in (x, y, x ^ y))
        assert separated(adj, x ^ z, ("iI", "aI", "lm"))
        assert separated(adj, y ^ z, ("pt", "DP", "jP", "hj"))

    def repair(a, w):
        hits = count_marks(a, w)
        return hits if hits and len(list(parts(adj, V, a ^ w))) == 2 else 0

    scores = {w: (repair(x, w), repair(y, w)) for w in targets}
    for i, expected in enumerate(((4200, 3415), (5284, 5665))):
        counts = Counter(pair[i] for pair in scores.values())
        assert (counts[1], counts[2]) == expected
        print("ordinary repairs", "xy"[i], counts[1] + counts[2], "through both", counts[2])
    assert sum(pair == (2, 2) for pair in scores.values()) == 494

    # Each full palette orbit has exactly three cuts. Normalize at q.
    def norm(w):
        return w if w & CENTRE else V ^ w

    orbits = {frozenset((z, norm(u), norm(z ^ u))) for z in near for u in complete(adj, z)}
    assert len(orbits) == 230
    assert all(len(t) == 3 and t <= targets and len(t & near) == 1 for t in orbits)
    joint = sum(any(scores[w] == (2, 2) for w in t) for t in orbits)
    assert joint == 8
    print("reachable full colourings", len(orbits), "joint repairs through both", joint)
    check_witness(adj, x, y, near)
    contact_example()


if __name__ == "__main__":
    main()
