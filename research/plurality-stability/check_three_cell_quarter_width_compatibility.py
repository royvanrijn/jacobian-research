'''Directed common angular and radial comparison at width floor one quarter.'''

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import partial
from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_sharp_aligned_pair import assoc_to_radial, gram, moments
from check_three_cell_signed_width_floor import (
    enclose,
    energy,
    lower_rows,
    positive_pivots,
    sharp_midpoint_atoms,
    tail,
)


FLOOR = Q(1, 4)
AMPLITUDE = 1 - 3*FLOOR
GAMMA = Q(23, 2000)
BANDS = ((".892", ".900", 93, 12, 12, Q(32, 63)),
         (".9199", ".920", 94, 16, 32, Q(19, 40)))
CHORD_EDGES = (".900", ".9035", ".907", ".909", ".911", ".913",
               ".915", ".917", ".918", ".919", ".9199")
FINITE_CAP = Q(".9998")
RESERVE = Q(".00012")


def verify_angular():
    ctx.prec = 128
    pi = arb.pi()
    bound = enclose(Q(17, 200))
    assert (arb(2).sqrt()-1)**2/2 > bound
    assert (arb(3)/2)*(3*pi/8).cos() > enclose(Q(1, 2))
    assert bound/(6*(enclose(Q(3, 2))).sqrt()) > enclose(GAMMA)
    least = arb(1)
    for i in range(500):
        lo = Q(3, 8) + Q(i, 4000)
        hi = lo + Q(1, 4000)
        t = enclose((lo+hi)/2) + arb(0, enclose((hi-lo)/2).upper())
        a = pi*(pi*t).cot()
        d = pi*(pi*(enclose(Q(3, 4))-t)).cot()
        u = (pi*(2*t-enclose(Q(1, 2)))).sin()*(pi*(enclose(Q(3, 4))-t)).cos()/arb(2).sqrt()
        v = (pi*t).cos()/2
        path = min(term.lower() for term in (
            (2*a+d)**2/3, d*d,
            (a*a+(a+d)**2)/2, (a+d)**2/2,
            (2*a+d)**2/(2*(1+a/d+(a/d)**2)),
        ))
        ratio = (pi/8).cos()/pi**2*((u-v).nonnegative_part()*path + 3*v*((2*a+d)/3)**2)
        assert ratio > bound
        least = min(least, ratio.lower())
    assert least > enclose(Q(".0863"))
    print("Centered first-mode quadratic, lower ratio", least.str(12), flush=True)


def verify_second_mode():
    def lower_s(lo, hi):
        def s(x):
            return max((1-x)/(2*(1+x)), x/(1+x))
        return Q(1,4) if lo <= Q(1,3) <= hi else min(s(lo),s(hi))

    def cover(a,b,c,d,depth):
        if a>d:
            return 0
        s,t = lower_s(a,b),lower_s(c,d)
        if 1-a*c <= Q(19,10)*(s+t-s*t):
            return 1
        if a and d*(1-a*a)<=Q(19,10)*a:
            return 1
        assert depth>0
        if b-a>=d-c:
            h=(a+b)/2
            return cover(a,h,c,d,depth-1)+cover(h,b,c,d,depth-1)
        h=(c+d)/2
        return cover(a,b,c,h,depth-1)+cover(a,b,h,d,depth-1)

    assert enclose(Q(177,250))>1/arb(2).sqrt()
    assert 8/(3*arb(2).sqrt())<enclose(Q(19,10))
    print("Signed second-mode tradeoff covering cells",
          cover(Q(0),Q(177,250),Q(0),Q(177,250),24), flush=True)


def corrected_rows(base_rows, rate, refinement, alpha, mean_charge, decay):
    for a, b, weight, origin in base_rows(rate, refinement, alpha):
        # The correction is a multiple of sqrt(t) exp(-decay*t).
        if origin:
            extra = (mean_charge*(-decay*enclose(b)).exp()).lower()
        elif b is None:
            extra = 0
        else:
            va = enclose(a).sqrt()*(-decay*enclose(a)).exp()
            vb = enclose(b).sqrt()*(-decay*enclose(b)).exp()
            extra = (mean_charge*min(va.lower(), vb.lower())).lower()
        yield a, b, weight + extra, origin


def append_exponential(G, rows, rate, n, decay):
    '''Append the exact centered sqrt(t) exp(-decay*t) probe to the Gram.'''
    ordinary = [arb(0) for _ in range(2*n+1)]
    cross = [arb(0) for _ in range(2*n+1)]
    square = arb(0)
    for a, b, weight, origin in rows:
        left = enclose(a).sqrt()
        right = None if b is None else enclose(b).sqrt()
        shift = int(not origin)
        base = moments(arb(1), left, right, 2*n+1)
        mixed = moments(1+decay, left, right, 2*n+2)
        for k in range(len(ordinary)):
            ordinary[k] += base[k+shift]/weight
            cross[k] += mixed[k+shift+1]/weight
        square += moments(1+2*decay, left, right, 3)[shift+2]/weight

    r = enclose(rate)
    mean_adjustment = cross[0]/ordinary[0]
    centered = [a-mean_adjustment*b for a,b in zip(cross,ordinary,strict=True)]
    even = [sum(r**j*enclose(Q((-1)**k*comb(j,k),factorial(k)))*centered[2*k]
                for k in range(j+1)) for j in range(1,n+1)]
    odd = [sum(r**j*r.sqrt()*enclose(Q((-1)**k*comb(j+1,k+1),factorial(k)))*centered[2*k+1]
               for k in range(j+1)) for j in range(n)]
    column = even + odd
    matrix = [[G[i,j] for j in range(2*n)] + [column[i]] for i in range(2*n)]
    matrix.append(column + [square-cross[0]*mean_adjustment])
    return arb_mat(matrix)


def negative_curvature(upper, n, atoms):
    """Upper bound for minus the second rate derivative, in the upper-rate basis."""
    r = enclose(upper)
    pi = arb.pi()
    terms = [[], []]
    for m in range(1, 2*n+1):
        coefficient = sum(enclose(w)*(enclose(c).acos()*m).cos() for w, c in atoms)
        phase = pi*m*enclose(AMPLITUDE)
        coefficient += 2*(1-phase.cos())/phase**2
        if coefficient.lower() >= 0:
            continue
        half, parity = divmod(m, 2)
        for p in range((2*n-m)//2+1):
            order = m + 2*p
            if order < 2:
                continue
            weight = (enclose(Q(factorial(p)*order*(order-1), factorial(p+m)))
                      * (-coefficient.lower())).sqrt()
            row = [weight*r**(p+half-j)*value for j, value in
                   enumerate(assoc_to_radial(m, p))]
            if parity == 0:
                row = row[1:]
            terms[parity].append(row + [arb(0)]*(n-len(row)))
    blocks = []
    for rows in terms:
        if rows:
            vectors = arb_mat(rows)
            blocks.append(vectors.transpose()*vectors)
        else:
            blocks.append(arb_mat(n, n))
    return arb_mat([
        [blocks[i//n][i % n, j % n] if i//n == j//n else arb(0)
         for j in range(2*n)]
        for i in range(2*n)
    ])


def head_comparisons(lo, hi, n, atoms, use_chord):
    if not use_chord:
        yield hi, energy(lo, hi, n, atoms, radius=AMPLITUDE)
        return
    curvature = enclose((hi-lo)**2/(8*hi**2))*negative_curvature(hi, n, atoms)
    ratio = enclose(lo/hi)
    scale = [ratio**j for j in range(1, n+1)]
    scale += [ratio.sqrt()*ratio**j for j in range(n)]
    lower = energy(lo, lo, n, atoms, radius=AMPLITUDE)
    lower = arb_mat([[lower[i,j]*scale[i]*scale[j] for j in range(2*n)]
                     for i in range(2*n)])
    yield lo, lower + curvature
    yield hi, energy(hi, hi, n, atoms, radius=AMPLITUDE) + curvature


def verify_band(job):
    lo, hi, n, refinement, beta, atoms, use_chord = job
    ctx.prec = 2500
    rlo, rhi = enclose(lo), enclose(hi)
    decay = (rhi*rhi+enclose(beta)*rhi)/(1-rhi*rhi)
    tau = 4*enclose(GAMMA)*rlo/(1-rlo*rlo)**2
    mean_charge = tau*arb.pi().sqrt()/(2*(1+decay)**(arb(3)/2))
    base_rows = partial(lower_rows, atoms=atoms, radius=AMPLITUDE)
    rows = partial(corrected_rows, base_rows, mean_charge=mean_charge, decay=decay)
    g, factor = gram(lo,hi,n,refinement,'reciprocal',row_builder=rows)
    g = append_exponential(g,rows(lo,refinement,Q(0)),hi,n,decay)

    tail_loss = tail(hi,n,factor,radius=AMPLITUDE)
    assert enclose(FINITE_CAP + RESERVE)+tail_loss<1
    for endpoint, head in head_comparisons(lo, hi, n, atoms, use_chord):
        matrix = [[head[i,j] for j in range(2*n)] + [arb(0)] for i in range(2*n)]
        matrix.append([arb(0)]*(2*n) + [tau])
        operator = arb_mat(matrix)
        try:
            pivot = positive_pivots(enclose(FINITE_CAP)*g-g*operator*g)
        except AssertionError as error:
            raise AssertionError(
                f"Quarter-floor verification failed on [{lo}, {hi}] at {endpoint}: {error}"
            ) from None
        print("Quarter-floor directed slab", lo, hi, "endpoint", endpoint,
              "tail", tail_loss.upper().str(7), "pivot", pivot.lower().str(7), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify_angular()
    verify_second_mode()
    jobs = [(Q(lo),Q(hi),n,ref,beta,sharp_midpoint_atoms(FLOOR,steps),False)
            for lo,hi,n,ref,steps,beta in BANDS]
    atoms = sharp_midpoint_atoms(FLOOR, 32)
    jobs.extend((Q(lo), Q(hi), 94, 16, Q(19, 40), atoms, True)
                for lo, hi in zip(CHORD_EDGES[:-1], CHORD_EDGES[1:], strict=True))
    if args.workers == 1:
        for job in jobs:
            verify_band(job)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(verify_band,jobs))


if __name__ == "__main__":
    main()
