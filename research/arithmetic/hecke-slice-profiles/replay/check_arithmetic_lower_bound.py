#!/usr/bin/env python3
"""Verify two theta-series witnesses at each of 5447 and 8759 by integer arithmetic.

Requires only Python 3.12. See "An arithmetic lower bound from norm counts"
in HECKE_SLICE_PROFILES.md for modularity, the cusp operation and localisation.
No modular symbols or Hecke tables are inputs.
"""
from itertools import product
from math import isqrt


# One bit per line X, in order (1,0),...,(1,q-1),(0,1), first h=1 then h=3
# when present. The two masks select the preimages for w^5 and abw.
WITNESSES = {
    5447: (
        "4a205007f3fe9afb5bc12acfc8d619e85cf457219fcfa404e525ddec8731ff6f"
        "22801c73679bca6f55789cfac7512ace8",
        "1ee697ba8cdcf225963947f8ed3c055761ae334e7a458efe27c01befb3fadbef"
        "104042538ca6315c350a6eb77956dea59c4",
    ),
    8759: (
        "dd75ed048d66b381ea57dbbe8eee4ece856ab2bc8c19d34bdf09c828e6e65"
        "bfb2228d0b2df4ba74c1655914ae4ff0d97d8000000000000000000000000000000000000000"
        "000000000000000000627d661e00e1a25cc841358eab962bfe36baf445b9bc625930ef37102c",
        "4d23f15cde3ce5bb4ff9f58f1c70e98b196a85c3d78087bc8092844872a095"
        "1dbab0b30f8cdda6354e5dad921339d89f280000000000000000000000000000000000000000"
        "0000000000000000006697ec889f4a9509398d62b604003dcda1ac401d580485411ea9649d5c",
    ),
}


def require(test, label):
    if not test:
        raise ValueError(label)


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in A[1:]])
               for j, x in enumerate(A[0]) if x)


def mm(A, B):
    return [tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*B)) for row in A]


def gram(A, m, p, h):
    # Q = (a^2 + mb^2 + pc^2 + mpd^2)/(16h) on the rows of A.
    D = [tuple(x*y for x, y in zip(row, (1, m, p, m*p))) for row in A]
    raw = mm(D, list(zip(*A)))
    require(all(v % (8*h) == 0 for row in raw for v in row), "integral Gram matrix")
    G = [tuple(v//(8*h) for v in row) for row in raw]
    require(all(G[j][j] % 2 == 0 for j in range(4)), "even lattice")
    return G


def check_level(G, N):
    require(det(G) == N*N, "discriminant")
    for i in range(4):
        for j in range(i+1):
            minor = det([r[:j] + r[j+1:] for k, r in enumerate(G) if k != i])
            require(minor % (N * (2 if i == j else 1)) == 0, "level")


def matrix(x, t, p):
    a, b, c, d = x
    return ((a+t*b, -p*(c+t*d)), (c-t*d, a-t*b))


def check_lines(A, m, p, q, t, h):
    # The kernel of (-2,1) M(x) X modulo q has index q.
    coeff = [tuple(y-2*x for x, y in zip(*matrix(row, t, p))) for row in A]
    for X in range(q+1):
        v = [(g if X == q else f+g*X) % q for f, g in coeff]
        pivot = next(j for j, x in enumerate(v) if x)
        inv = pow(v[pivot], -1, q)
        K = [tuple((q if i == j else -v[i]*inv % q) if j == pivot else int(i == j)
                   for j in range(4)) for i in range(4)]
        require(det(K) == q and all(sum(x*y for x, y in zip(row, v)) % q == 0
                                   for row in K), "line kernel")
        check_level(gram(mm(K, A), m, p, h), p*q)


def vectors(A, m, p, limit):
    """One sign of every nonzero vector up to the numerator bound, by triangular rows."""
    require(all(A[i][i] > 0 and not any(A[i][i+1:]) for i in range(4)), "triangular")
    for z in range(isqrt(limit//(m*p))//A[3][3]+1):
        a0, b0, c0, d = [z*x for x in A[3]]
        rem = limit - m*p*d*d
        r = isqrt(rem//p)
        low = -r if d else 0
        for c in range(low + (c0-low) % A[2][2], r+1, A[2][2]):
            y = (c-c0)//A[2][2]
            rem2 = rem - p*c*c
            r2 = isqrt(rem2//m)
            left = -r2 if d or c else 0
            start = left + (b0+y*A[2][1]-left) % A[1][1]
            for b in range(start, r2+1, A[1][1]):
                x = (b-b0-y*A[2][1])//A[1][1]
                rest = p*m*d*d + p*c*c + m*b*b
                r3 = isqrt(limit-rest)
                lo = -r3 if d or c or b else 1
                start = lo + (a0+y*A[2][0]+x*A[1][0]-lo) % A[0][0]
                for a in range(start, r3+1, A[0][0]):
                    yield (a, b, c, d), rest+a*a


def series(A, m, p, q, t, h, bound):
    """Bit n of each output is half the nonconstant theta coefficient modulo two."""
    inv = [0] + [pow(x, -1, q) for x in range(1, q)]
    rows = [0]*(q+1)
    common = 0
    for (a, b, c, d), num in vectors(A, m, p, 16*h*bound):
        bit = 1 << (num//(16*h))
        f = (c-t*d-2*(a+t*b)) % q
        g = (a-t*b+2*p*(c+t*d)) % q
        if g:
            rows[-f*inv[g] % q] ^= bit
        elif f:
            rows[q] ^= bit
        else:
            common ^= bit
    return [row ^ common for row in rows]


def divide_rows(rows, A, k):
    """Solve 4k R A = rows over Z by back substitution, or return None."""
    out = []
    for row in rows:
        rem = list(row)
        v = [0]*4
        for i in reversed(range(4)):
            v[i], r = divmod(rem[i], 4*k*A[i][i])
            if r:
                return None
            for j in range(i+1):
                rem[j] -= 4*k*v[i]*A[i][j]
        out.append(tuple(v))
    return out


def neighbours(lattices, i, m, p, q, t, s):
    """Find integral similarities and verify the full isotropic partition modulo s."""
    h, A = lattices[i]
    G = gram(A, m, p, h)
    maps = []
    for j, (k, F) in enumerate(lattices):
        for v, num in vectors(lattices[0][1], m, p, 16*s*h*k):
            if num != 16*s*h*k:
                continue
            a, b, c, d = v
            W = [(a,b,c,d), (-m*b,a,-m*d,c), (-p*c,p*d,a,-b), (-m*p*d,-p*c,m*b,a)]
            R = divide_rows(mm(F, W), A, k)
            if R is None:
                continue
            # R is a map on coefficient rows from the j-th lattice to the i-th.
            plane = {tuple(x % s for x in row) for row in R}
            if any(plane <= P for _, _, P in maps):
                continue
            P = {(0,)*4}
            for row in R:
                P = {tuple((x+a*y) % s for x, y in zip(u, row)) for u in P for a in range(s)}
            require(len(P) == s*s and abs(det(R)) == s*s, "image index")
            require(all(len(P & prev) == 1 for _, _, prev in maps), "plane overlap")
            require(gram(mm(R, A), m, p, h) ==
                    [tuple(s*x for x in row) for row in gram(F, m, p, k)], "similarity")
            M = matrix(v, t, p)
            require(det(M) % q, "line permutation")
            for x, y in zip(F, mm(R, A)):
                left = mm(matrix(x, t, p), M)
                right = matrix(y, t, p)
                require(all((left[r][l]-4*k*right[r][l]) % q == 0
                            for r in range(2) for l in range(2)), "line transport")
            maps.append((j, M, P))
            if len(maps) == s+1:
                break
        if len(maps) == s+1:
            break
    require(len(maps) == s+1, "missing neighbours")
    union = set().union(*(P for _, _, P in maps))
    # Enumerate independently, using that s is odd.
    diag = [(a*a*G[0][0]) % s for a in range(s)]
    zeros = set()
    for b, c, d in product(range(s), repeat=3):
        v = (0,b,c,d)
        u = sum(v[j]*G[j][0] for j in range(1,4))
        w = sum(v[j]*G[j][k]*v[k] for j in range(1,4) for k in range(1,4))
        for a in range(s):
            if (diag[a]+2*a*u+w) % s == 0:
                zeros.add((a,b,c,d))
    require(union == zeros, "isotropic partition")
    return maps


def operator(lattices, m, p, q, t, s):
    columns = []
    for i in range(len(lattices)):
        maps = neighbours(lattices, i, m, p, q, t, s)
        for X in range(q+1):
            v = 0
            for j, M, _ in maps:
                a, b = [(y if X == q else x+y*X) % q for x, y in M]
                image = b*pow(a, -1, q) % q if a else q
                v ^= 1 << (j*(q+1)+image)
            columns.append(v)
    return columns


def apply(columns, x):
    result = 0
    while x:
        bit = x & -x
        result ^= columns[bit.bit_length()-1]
        x ^= bit
    return result


def reduced_count(N):
    count = 0
    for a in range(1, isqrt(N//3)+1):
        for b in range(-a, a+1):
            c, r = divmod(b*b+N, 4*a)
            if r == 0 and a <= c and (b >= 0 or (abs(b) < a and a < c)):
                count += 1
    return count


def minimum(N, p, k):
    """Minimum of the form attached to the kth power of a prime above split p."""
    a, b = 1, 1
    for _ in range(k):
        b = next(b+2*a*j for j in range(p) if ((b+2*a*j)**2+N) % (4*a*p) == 0)
        a *= p
    while True:
        b = (b+a) % (2*a) - a
        c, r = divmod(b*b+N, 4*a)
        require(not r, "integral form")
        if a <= c:
            return a
        a, b = c, -b


def check_classes(N):
    h, g, r, factors = ((108, 13, 23, (2, 3)) if N == 8759 else
                        (60, 11, 3, (2, 3, 5)))
    require(reduced_count(N) == h and minimum(N, g, h) == 1, "class count")
    require(all(minimum(N, g, h//d) > 1 for d in factors), "class generator")
    require(minimum(N, 2, h//2) > 1 and minimum(N, r, h//2) == 1, "2-primary orders")
    require(minimum(N, r, h//4) == (19 if N == 8759 else 1), "corrected trace")
    print(f"PASS {N}: cyclic class group of order {h}, generator above {g}")


def check_prefix(T, rows, s, bound):
    """Cross-check every neighbour sum where the direct q-expansion rule fits."""
    length = bound//s
    for theta, col in zip(rows, T, strict=True):
        expected = 0
        for n in range(1, length+1):
            c = theta >> (n*s)
            if n % s == 0:
                c ^= theta >> (n//s)
            expected |= (c & 1) << n
        require((apply(rows, col) ^ expected) % (1 << (length+1)) == 0, "Hecke prefix")


def eigenform(N, bound):
    """Residual eigenform via cubic splitting and the weight-two recursions."""
    u, v = {8759: (18, 16), 5447: (-14, 40)}[N]
    require(u*u-4*u**3+4*v-27*v*v-18*u*v == -4*N, "polynomial discriminant")
    values = [0, 1]
    for n in range(2, bound+1):
        p = next((r for r in range(2, isqrt(n)+1) if n % r == 0), n)
        k = n//p
        if k == 1:
            values.append(int((2*N) % p == 0 or
                              all((((x-1)*x+u)*x+v) % p for x in range(p))))
        else:
            c = values[p]*values[k]
            if (2*N) % p and k % p == 0:
                c ^= values[k//p]
            values.append(c)
    return sum(c << n for n, c in enumerate(values))


def verify(N):
    if N == 8759:
        p, q, m = 19, 461, 1
        lattices = [
            (1, [(4,0,0,0), (0,4,0,0), (2,0,2,0), (0,2,0,2)]),
            (3, [(12,0,0,0), (0,12,0,0), (-2,-8,2,0), (-4,-2,0,2)]),
        ]
        primes = (7, 13, 23)
    else:
        p, q, m = 13, 419, 2
        lattices = [(1, [(4,0,0,0), (0,4,0,0), (2,2,2,0), (2,1,0,1)])]
        primes = (3, 5, 11)
    require(p*q == N and all(all(x % d for d in range(2, isqrt(x)+1))
                              for x in (p, q, *primes)), "primes")
    check_classes(N)
    t = next(x for x in range(q) if (x*x+m) % q == 0)
    bound = (p+1)*(q+1)//6
    target = eigenform(N, bound)
    require(target & 2 and target >> (23 if N == 8759 else 3) & 1, "eigenform")
    require([target >> s & 1 for s in primes] ==
            ([0, 1, 1] if N == 8759 else [1, 0, 1]), "residual traces")
    rows = []
    for h, A in lattices:
        check_lines(A, m, p, q, t, h)
        rows.extend(series(A, m, p, q, t, h, bound))
    T = {s: operator(lattices, m, p, q, t, s) for s in primes}

    for s in primes:
        check_prefix(T[s], rows, s, bound)

    def act(s, x):
        return apply(T[s], x)

    def w(x):
        return act(13, x) ^ x if N == 8759 else act(3, act(11, x)) ^ x

    def a(x):
        return act(23, x) ^ act(13, act(13, x)) if N == 8759 else act(3, x) ^ x

    def b(x):
        return act(7 if N == 8759 else 5, x)

    for i, mask in enumerate(WITNESSES[N]):
        # Start with (T_s - (s+1)) Theta/2. Only positive coefficients
        # are stored, already divided by two, and s+1 is even.
        z = act(23 if N == 8759 else 3, int(mask, 16))
        y = w(z)
        fourth = w(w(w(y)))
        pair = (apply(rows, w(fourth)), apply(rows, a(b(y))))
        require(pair == ((target, 0), (0, target))[i], f"{N} witness {i}")
        relations = [w(w(a(z))), w(w(b(z))), a(a(z)) ^ fourth, b(b(z)) ^ fourth]
        require(not any(apply(rows, r) for r in relations), f"{N} kernel identities {i}")
    print(f"PASS {N}: {len(rows)} lattices, all Hecke partitions at {primes}, "
          f"four kernel identities and (F,0), (0,F) through {bound}, F has {target.bit_count()} odd coefficients")


if __name__ == "__main__":
    for level in (8759, 5447):
        verify(level)
