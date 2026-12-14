"""Directed checks for mergers of Gaussian triple-tie groups, EM1–EM4."""

from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 144
    A, pi = arb, arb.pi()
    k, a, s = A(".091"), A(".14"), A(".28")
    eps = A(".061")*A(".12")**2
    T = A(".242")*s+2*eps/s
    scale = (-a*a/2-A(".00105")).exp()*a/3
    assert 1/pi < A(".319")
    g = [2*T]
    for _ in range(2):
        g.append(((g[-1]+A(".319")*s)**2+T*T).sqrt())
    g.append(A(".3658"))
    assert g[0] < g[1] < g[2] < g[3]

    def cost(h, cap, threshold):
        # CF (3), with a bound on each gradient and one chord projection.
        p = ((4*cap*cap+T*T).sqrt()+(cap*cap+T*T).sqrt()
             +(cap*cap+4*T*T).sqrt()+A("1e-30"))
        for x, y in [(0, 0), (cap, cap/2), (cap/2, cap), (cap, cap)]:
            v, u = [A(x), A(y)-x, -A(y)], [T, -T, A(0)]
            for j in range(3):
                assert sum(((v[i]-v[i-1])*(v[i]-v[i-1]) +
                            (u[(i+j) % 3]-u[(i+j-1) % 3])**2).sqrt()
                           for i in range(3)) < p

        def upper(length, beta):
            m = length/(2*pi)
            assert m < A(".6001")
            return (k*a).cosh()/a*(
                2*(eps+beta+2*a*m/3+(A(".6001")-m)*a*a/4)+A(".478")*h
                + k*(A(".20")*h*4*a/(3*pi)+cap*a*a/pi))

        price = A(".08")*h + A(".12")*h*4*A(".24")*h/(pi*A(".9")*threshold*a)
        large = upper(p, price)
        assert upper(2*threshold+4*T, A(".2")*h) < large
        return large

    rows = {}
    for h in (8, 6, 4, 2, 1):
        cs = [cost(A(h)/1000, cap, A(d))
              for cap, d in zip(g, [".16", ".31", ".50", ".52"])]
        assert cs[0] < cs[1] < cs[2] < cs[3]
        rows[h] = [c/scale for c in cs]
        if h == 8:
            assert cs[0] < A(".231") and cs[1] < A(".305")
            assert cs[2] < A(".380") and cs[3] < A(".396")
            print("Disk costs", *(c.str(9) for c in cs))

    G = [(-(s*j)**2/2).exp()/(k*s*j/2).cosh() for j in range(133)]
    lo = [(-k*s*j).exp() for j in range(133)]
    hi = [(k*s*j).exp() for j in range(133)]

    def tree(h, edges, roots):
        """Unit tree edges. Return the lower row sum per root square."""
        n = len(edges)+1
        adj = [[] for _ in range(n)]
        for i, j in edges:
            adj[i].append(j)
            adj[j].append(i)
        assert all(len(adj[i]) >= 3 for i in roots)
        residual = [A(0) for _ in roots]
        distances = []
        for i in range(n):
            dist = [-1]*n
            dist[i] = 0
            todo = [i]
            for u in todo:
                for v in adj[u]:
                    if dist[v] < 0:
                        dist[v] = dist[u]+1
                        todo.append(v)
            assert len(todo) == n
            distances.append(dist)
        for dist in distances:
            r = min(dist[i] for i in roots)
            coeff = sum(G[j] for j in dist)-rows[h][min(3, r)]
            assert coeff > 0 or coeff < 0
            share = coeff*(lo[r] if coeff > 0 else hi[r])
            ix = [j for j, i in enumerate(roots) if dist[i] == r]
            for j in ix:
                residual[j] += share/len(ix)
        return residual

    # Two distinct branches with a three-edge continuation at both ends.
    for q in range(1, 125):
        edges = [(i, i+1) for i in range(q+6)]
        edges.extend([(3, q+7), (q+3, q+8)])
        assert all(x > A(".6") for x in tree(8, edges, [3, q+3]))
    print("Two attachment sites, separations 1 through 124 passed")

    # A virtual return of length two between sites q steps apart.
    # No gradient discounts at the two sites. Each half pays against
    # the nearer site's squared density weight, splitting ties.
    for pad, first in [(0, 23), (1, 12), (2, 9), (3, 8), (4, 7)]:
        for q in range(first, 131-2*pad):
            side = [A(0), A(0)]
            indices = range(-pad, q+pad+1)
            for i in indices:
                d = min(abs(i), abs(i-q))
                val = sum(G[min(abs(i-j), abs(i)+2+abs(q-j), abs(i-q)+2+abs(j))]
                          for j in indices)-rows[8][3]
                assert val > 0 or val < 0
                share = val*(lo[d] if val > 0 else hi[d])
                if 2*i <= q:
                    side[0] += share/(2 if 2*i == q else 1)
                if 2*i >= q:
                    side[1] += share/(2 if 2*i == q else 1)
            assert all(x > A(".06") for x in side)
    print("Return exclusions passed for all five end margins")

    # Trial points for the supporting planes. No optimizer is needed.
    vectors = {
        (3, 3): [[3079, 3674, 4158], [5367, 5308, 5265], [6253, 5698, 5362]],
        (4, 3): [[1929, 2695, 3364, 3929], [3764, 4202, 4502, 4715],
                 [4587, 4654, 4688, 4704]],
        (4, 2): [[1179, 1835, 2470, 3058], [2410, 3035, 3524, 3903]],
        (5, 2): [[697, 1394, 2089, 2745, 3340], [1711, 2477, 3101, 3597, 3988]],
        (4, 1): [[521, 920, 1351, 1799]],
        (5, 1): [[247, 663, 1118, 1597, 2084]],
        (6, 1): [[52, 495, 978, 1488, 2004, 2509]],
    }

    def correction(n, lengths):
        def weight(i, j):
            return (-((i+j)**2*s*s+k*s*(i+j))/2).exp()

        total = A(0)
        for j in lengths:
            z = [A(0)]+[A(v)/10000 for v in vectors[n, len(lengths)][j-1]]
            assert len(z) == n+1
            grad = [A(0) for _ in z]
            for i in range(1, n+1):
                q = s*s*i*j
                v = (q*(1-z[i])).exp()
                total += 4*weight(i, j)*(v-1)
                grad[i] -= 4*weight(i, j)*v*q
                for l in range(1, n+1):
                    q = s*s*i*l
                    v = (q*(z[i]+z[l])**2/2).exp()
                    b = 2*weight(i, l)/len(lengths)
                    total += b*(v-1)
                    der = b*v*q*(z[i]+z[l])
                    grad[i] += der
                    grad[l] += der
            total -= sum(abs(v)+v*x for v, x in zip(grad, z))
        return total

    targets = iter(["2.51", "3.34", "1.57", ".68", "1.32", "1.55", "2.16", ".39"])
    for h, n, lengths in [(8, 4, [1, 1]), (8, 4, [1, 2, 3]), (8, 5, [1, 2]),
                          (6, 3, [1, 2, 3]), (6, 4, [1, 2]), (4, 6, [1]),
                          (2, 5, [1]), (1, 4, [1])]:
        edges = [(i, i+1) for i in range(2*n)]
        last = n
        for idx, j in enumerate(lengths, 2*n+1):
            edges.append((n if j == 1 else last, idx))
            last = idx
        base, = tree(h, edges, [n])
        gain = correction(n, lengths)
        assert base+gain > A(next(targets))
        if h == 8 and n == 5:
            assert base < A("-3.10") and gain > A("4.67")
        print(h, n, lengths, "base, correction, total",
              base.str(8), gain.str(8), (base+gain).str(8))


if __name__ == "__main__":
    verify()
