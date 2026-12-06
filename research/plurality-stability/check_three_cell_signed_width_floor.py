"""Directed signed width-floor comparison with a relative width-exception debit."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from flint import arb, arb_mat, ctx
from check_three_cell_sharp_angular_diagonal import FINE_CUTS,row_endpoint
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_aligned_pair import assoc_to_radial, gram
from check_three_cell_d900_two_end_trace_0920 import (
    PACKET,
    TT_ETA,
    TT_GATE,
    TT_HEAD,
    TT_LAMBDA,
    gate,
    lower_debit,
    metrics,
    step_profile,
    weights_from_ref,
)

M0=Q(4,25)
C0=Q(-9,50)

@cache
def coefficients(degree):
    pi=arb.pi()
    local=[(7*enclose(Q(-1,2))**n+2*enclose(C0)**n)/9 for n in range(1,degree+1)]
    cmean=[arb(1)/2]+[(1-(pi*enclose(M0*m)).cos())/(enclose(M0)*pi*m)**2 for m in range(1,degree+1)]
    out=[]
    for n in range(1,degree+1):
        an=sum(enclose(Q(comb(n,(n-m)//2),2**(n-(m!=0))))*cmean[m] for m in range(n%2,n+1,2))-local[n-1]/2
        assert an>0
        out.append(an*pi*pi)
    return tuple(out)

def lower_rows(rate, refinement, alpha=Q(0)):
    scale=rate*rate/(1-rate*rate)
    values=coefficients(270)
    origin=values[0]/arb.pi()**(arb(3)/2)*(-enclose(FINE_CUTS[0])).exp()
    assert origin>0
    yield Q(0),FINE_CUTS[0]/scale,origin.lower()*enclose(scale).sqrt(),True
    raw=(*FINE_CUTS,Q(45),Q(50),Q(55),Q(60),Q(65),Q(70))
    cuts=tuple(a+(b-a)*Q(j,refinement) for a,b in zip(raw,raw[1:]) for j in range(refinement))+(raw[-1],)
    for left,right in zip(cuts,(*cuts[1:],None)):
        bound=row_endpoint(enclose(left),values)
        assert bound>0
        yield left/scale,None if right is None else right/scale,bound,False

def energy(lo, hi, N):
    r=enclose(hi)
    ratio=enclose(lo/hi)
    pp=arb.pi()
    terms={0:{-1:[],1:[]},1:{-1:[],1:[]}}
    for m in range(1,2*N+1):
        odd=m%2
        cc=(7*(2*pp*m/3).cos()+2*(enclose(C0).acos()*m).cos())/9
        cc+=2*(1-(pp*m*enclose(M0)).cos())/(pp*m*enclose(M0))**2
        if cc<0:
            sign=-1
        else:
            sign=1
            cc=cc.upper()
        if not cc:
            continue
        for p in range((2*N-m)//2+1):
            ss=assoc_to_radial(m,p)
            h=m//2
            weight=(enclose(Q(factorial(p),factorial(p+m)))*abs(cc)).sqrt()
            if sign<0:
                weight*=ratio**(p+h)*ratio.sqrt()**odd
            coeff=[weight*r**(p+h-j)*val for j,val in enumerate(ss)]
            if not odd:
                coeff=coeff[1:]
            coeff+= [arb(0)]*(N-len(coeff))
            assert len(coeff)==N
            terms[odd][sign].append(coeff)
    heads=[]
    for odd in range(2):
        A=arb_mat([[int(not odd and i==j) for j in range(N)] for i in range(N)])
        for sign in (-1,1):
            if terms[odd][sign]:
                C=arb_mat(terms[odd][sign])
                A+=sign*C.transpose()*C
        heads.append(A)
    return arb_mat([[heads[0][i,j] if i<N and j<N else heads[1][i-N,j-N] if i>=N and j>=N else arb(0)
                    for j in range(2*N)] for i in range(2*N)])

def tail(rate, N, cap):
    r=enclose(rate)
    # c_m^+ <= 1+4/(m*pi*M0)^2, and each m-block has geometric spectral tail.
    # At m<=2N it starts at degree at least 2N+1; at m>2N it starts at m.
    return cap*(r**(2*N+2)+r**(2*N+1)*(2*N+2/(3*enclose(M0)**2))+r**(2*N+1)/(1-r)*(1+4/(arb.pi()*enclose(M0)*(2*N+1))**2))

def verify(args):
    a, b, n, ref, finite, reserve = args
    ctx.prec=2500
    G,cap=gram(a,b,n,ref,'reciprocal',row_builder=lower_rows)
    H=energy(a,b,n)
    tail_ub=tail(b,n,cap)
    print(f'{a} {b} N={n} fin={finite} tail={float(tail_ub.upper()):.10g}',flush=True)
    assert enclose(finite + reserve) + tail_ub < 1
    test=enclose(finite)*G-G*H*G
    pivot=positive_pivots(test)
    print(f'{a} {b} N={n} directed pivot {pivot.lower().str(7)}',flush=True)


def verify_example():
    ctx.prec = 256
    profile = []
    for panel in range(3):
        widths = tuple(Q(11, 25) if 2 - panel == i else Q(7, 25) for i in range(3))
        profile.append((Q(panel, 3), Q(panel + 1, 3), widths, widths))
    assert all(sum(widths[i] for _, _, widths, _ in profile) == 1 for i in range(3))
    assert max(max(widths) - Q(1, 3) for _, _, widths, _ in profile) > Q(".08")
    trace, head = metrics(profile)
    x, y = head[:2]
    assert enclose(Q(".04918")) < x < enclose(Q(".04919"))
    assert enclose(Q(".03393")) < y < enclose(Q(".03394"))
    assert x > enclose(Q(".0259"))
    assert gate(trace, head, TT_ETA, TT_LAMBDA, TT_GATE, TT_HEAD) > enclose(Q(".4772"))
    for record in PACKET["cases"]:
        ends, widths = step_profile(record["anchor"])
        reference = [(a, b, w, w) for a, b, w in zip(ends[:-1], ends[1:], widths, strict=True)]
        row, kernel = weights_from_ref(reference)
        debit = lower_debit(profile, reference, row, kernel)
        score = gate(trace, head, record["head_prices"], record["lambda"],
                     record["trace_threshold"], tuple(map(Q, record["head_center"])))
        assert score - debit > enclose(Q(".2515"))
    print("Attained balanced floor profile beyond TT1 and TE1, ordered first head",
          x.str(9), y.str(9), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    verify_example()
    assert (2 * arb.pi() * enclose(Q(7, 25))).cos() < enclose(C0)

    cuts = tuple(Q(i, 1000) for i in range(892, 920, 3))
    jobs = [(lo, hi, 78, 4, Q(".996"), Q(".003"))
            for lo, hi in zip(cuts[:-1], cuts[1:], strict=True)]
    jobs.append((cuts[-1], Q(".920"), 76, 4, Q(".99"), Q(".0087")))
    if args.workers == 1:
        for job in jobs:
            verify(job)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(verify, jobs))


if __name__ == "__main__":
    main()
