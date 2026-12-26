"""Finite starting gaps for anchored one-private-unit comparisons."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from flint import acb_poly, arb, ctx

from verify_multivariate_private_one_root_flow import require
from verify_multivariate_private_one_core_gaps import pairs


def roots(m, d, sign, extra):
    ctx.prec = 3*m + 128 + extra
    D = 2 if d == 11 else 1
    coeff = [arb(1)]
    for j in range(m):
        v = arb(1)
        for i in range(D):
            if sign > 0:
                v *= ((d-D)*m+i+1+D*j)/arb(d*m+i+1)
            else:
                v *= ((d-D)*m-i)/arb(d*m-i-D*j)
        coeff.append(coeff[-1]*m*v/(j+1))
    rs = acb_poly(coeff).roots(1e-10)
    require(len(rs) == m)
    return [(abs(u).log(), u/abs(u)) for u in rs]


def block(job):
    start, stop, d, sign, extra = job
    lower = roots(start, d, sign, extra)
    count = 0
    for n in range(start, stop):
        upper = roots(n+1, d, sign, extra)
        count += pairs(lower, upper, n, arb(".32"), arb("4.2"))
        lower = upper
    return count


def verify(workers, extra):
    jobs = [(n, min(n+12, 256), d, s, extra)
            for n in range(14, 256, 12) for s in (-1, 1) for d in (3, 4, 5, 11)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        count = sum(pool.map(block, reversed(jobs)))
    require(count == 8*sum(n*(n+1) for n in range(14, 256)))
    print("All eight anchored families passed", count)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--extra-bits", type=int, default=0)
    args = parser.parse_args()
    verify(args.workers, args.extra_bits)
