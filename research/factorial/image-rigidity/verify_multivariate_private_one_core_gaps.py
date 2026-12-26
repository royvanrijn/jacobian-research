"""Finite starting gaps for the two orientations of a shared 2,3 row."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from flint import acb_poly, arb, ctx

from verify_multivariate_private_one_root_flow import require, sections


def roots(m, sign, extra):
    ctx.prec = 3*m+128+extra
    coeff = [arb(1)]
    for j in range(m):
        v = (2*m+j+1)/arb(3*m+1) if sign > 0 else 2*m/arb(3*m-j)
        coeff.append(coeff[-1]*m*v/(j+1))
    rs = acb_poly(coeff).roots(1e-10)
    require(len(rs) == m)
    return [(abs(u).log(), u/abs(u)) for u in rs]


def pairs(lower, upper, n, k, b):
    shift = b/(n*(n+1))
    count = 0
    for x, u in lower:
        for y, v in upper:
            c = abs(u-v)
            require(c > k*((x-y)**2+c*c).sqrt()+shift)
            count += 1
    return count


def block(job):
    start, stop, sign, extra = job
    lower = roots(start, sign, extra)
    count = 0
    for n in range(start, stop):
        upper = roots(n+1, sign, extra)
        count += pairs(lower, upper, n, arb(".1"), arb(5))
        lower = upper
    return count


def verify(workers, extra):
    jobs = [(n, min(n+12, 256), s, extra)
            for n in range(14, 256, 12) for s in (-1, 1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(block, reversed(jobs)))
    require(count == 2*sum(n*(n+1) for n in range(14, 256)))
    print("Both core orientations passed", count)
    for n in range(14, 24):
        lo, hi = [[(abs(u).log(), a) for u, a in sections(m, extra)]
                  for m in (n, n+1)]
        require(pairs(lo, hi, n, arb(".56"), arb("2.75")) == n*(n+1))
    print("Supplementary exponential checks passed for 14 through 23")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    verify(args.workers, args.extra_bits)
