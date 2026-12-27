"""Integer checks for ERDOS_404_MATCHED_HIGH_MOMENTS.md. Run with assertions."""
from collections import Counter
from itertools import product


def val(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def coefficients(distances):
    c, t = [1], [0]
    for d in distances:
        t.append(c[-1]-d*t[-1])
        c.append(-d*c[-1])
    return c, t


def coset(c, t, L, derivative, modulus):
    # The sign of L matters in the derivative carry.
    r = c % abs(L)
    return r, (t-(c-r)//L*derivative) % modulus


def dual_grid():
    tests = 0
    carry_needed = 0
    for p, ds in [(3, [5, 4, 3]), (3, [10, 9]), (5, [7, 6, 5]),
                  (7, [8, 7]), (257, [257])]:
        v, w = coefficients(ds)
        L, L1 = v[-1], w[-1]
        g = val(L, p)
        for j in range(g+1):
            m = p**j
            mod = abs(L)*m
            seen = set()
            for h, z in product(range(abs(L)), range(m)):
                # theta_i = alpha v_i + beta w_i in units 1/mod.
                alpha = ((m*h-z*L1)*(1 if L > 0 else -1)) % mod
                beta = z*abs(L)
                seen.add((alpha, beta))
                phase = [(alpha*a+beta*b) % mod for a, b in zip(v, w)]
                assert phase[-1] == 0
                assert all((phase[i+1]+d*phase[i]-beta*v[i]) % mod == 0
                           for i, d in enumerate(ds))
                # One generator suffices to check invariance under the shifts.
                h1 = (h+L//p**g) % abs(L)
                assert ((m*h1-z*L1)*(1 if L > 0 else -1)
                        - alpha-mod//p**g) % mod == 0
            assert len(seen) == mod
            tests += mod
            for c, t, u, z in product(range(-2, 3), repeat=4):
                pair = c+L*u, t+L1*u+L*z
                assert coset(c, t, L, L1, m) == coset(*pair, L, L1, m)
                carry_needed += (pair[1]-t) % m != 0
    assert carry_needed
    print("Distinct dual points", tests, "wrong rectangular reductions", carry_needed)


def actual():
    p, r = 257, 12
    B = 9*p
    ds = list(range(B-1, 0, -1))
    v, w = coefficients(ds)
    D = val(v[-1], p)
    assert D == 8
    q = p**(D+r)
    blocks = [(a, min(a+2*p, len(ds))) for a in range(0, len(ds), 2*p)]
    block_data = []
    for a, b in blocks:
        c, t = coefficients(ds[a:b])
        block_data.append((a, b, c, t))
    costs = Counter()
    for trial in range(6):
        signed = [((11*i+trial+i*i*(trial+1)) % 7)-3 for i in range(B)]
        C = sum(a*b for a, b in zip(signed, v))
        T = sum(a*b for a, b in zip(signed, w))
        for extra in (0, 1, 4, 7, 8, 21):
            N = (trial+1)*p**(r+extra)
            y = 0
            for i in range(B-1, -1, -1):
                y = (signed[i]+(N-(B-1-i))*y) % q
            assert y == (C+N*T) % q
            ell = min(D+r, val(N, p))
            assert (y-C) % p**ell == 0
            h = D+r-ell
            target = ((y-C)//p**ell * pow(N//p**ell, -1, p**h)) % p**h if h else 0
            assert (target-T) % p**h == 0
            total = C0 = T0 = 0
            for a, b, c, t in block_data:
                V, V1 = v[a], w[a]
                e0 = val(V, p)
                g = val(c[-1], p)
                j = min(g, max(0, h-e0))
                total += j
                local_c = sum(signed[i]*c[i-a] for i in range(a, b))
                local_t = sum(signed[i]*t[i-a] for i in range(a, b))
                R, rem = divmod(C-C0, V)
                assert not rem
                T1 = 0
                if j:
                    rem = target-T0-V1*R
                    assert rem % p**e0 == 0
                    T1 = (rem//p**e0 * pow(V//p**e0, -1, p**j)) % p**j
                assert (coset(local_c, local_t, c[-1], t[-1], p**j) ==
                        coset(R, T1, c[-1], t[-1], p**j))
                C0 += V*local_c
                T0 += V1*local_c+V*local_t
                costs[j] += 1
            assert total == h
    print("Actual block tests by derivative precision", sorted(costs.items()))


def separation():
    count = 0
    for p, l in [(5, 1), (5, 2), (7, 2), (257, 1), (257, 2)]:
        H = p
        while H < p*l:
            H *= p
        prior = sum(val(d, p) for d in range(1, H))
        modulus = p**(l+prior)
        for unit in (1, 2):
            T = -unit*p**l
            # Exhaust small grids and sample on the exact large denominators.
            numerators = (range(modulus) if modulus < 20000 else
                          (1, 2, p**(l-1), modulus//2, modulus-1))
            for n in numerators:
                if n % p**l == 0:
                    continue
                x = n
                largest = min(n, modulus-n)
                for k in range(H-1, 0, -1):
                    x = (x*(T-k)) % modulus
                    largest = max(largest, min(x, modulus-x))
                assert x and T*x % modulus == 0
                assert largest*4*H*H >= modulus
                count += 1
    print("Backward phase separations", count)


def groups():
    # Three groups uniform on their lifts, a fourth group of arbitrary mass.
    # Check that conditioning on every high request preserves the probe law.
    p = 5
    draws = [((a+b+c+d) % p, d) for a, b, c in product(range(p), repeat=3)
             for d in (0, 0, 1, 3)]
    joint = Counter(draws)
    for x in range(p):
        for d, n in Counter((0, 0, 1, 3)).items():
            assert joint[x, d] == p*p*n
    print("Conditioned probe laws", p)


if __name__ == "__main__":
    groups()
    dual_grid()
    actual()
    separation()
