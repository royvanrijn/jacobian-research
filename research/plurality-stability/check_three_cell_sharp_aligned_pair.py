"""Directed rank-one spectral compression of the sharp arc pair bound."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
from math import comb, factorial
from functools import cache
from flint import arb, arb_mat, ctx
from check_three_cell_sharp_angular_diagonal import FINE_CUTS, row_endpoint
from check_three_cell_radial_angular_prices import enclose, moments, positive_pivots

WITNESSES=Path(__file__).with_name('three_cell_sharp_aligned_pair.json')
SCALE=2**24


@cache
def width_coef(diagonal_terms, alpha=Q(0)):
    cc=[]
    for n in range(1,diagonal_terms+1):
        vv=sum(Q(comb(n,(n-m)//2),2**(n-1)*m*m)*
               (Q(27,4)*(m%3!=0)+(2*alpha-4)*(m%2==1))
               for m in range(1+(n%2==0),n+1,2))
        assert vv>0
        cc.append(vv)
    return cc


def lower_rows(rate, refinement, alpha=Q(0)):
    scale=rate*rate/(1-rate*rate)
    assert refinement in (1,4)
    origin=Q(49,100) if refinement==1 else Q(123,250)
    prefactor=arb(11)/(4*arb.pi()**(arb(3)/2))
    assert prefactor*(-enclose(FINE_CUTS[0])).exp()>enclose(origin)
    yield Q(0),FINE_CUTS[0]/scale,enclose(origin)*enclose(scale).sqrt(),True
    if refinement==1:
        cuts=FINE_CUTS
        coefficients=tuple(map(enclose,width_coef(200, alpha)))
    else:
        raw=(*FINE_CUTS,Q(45),Q(50),Q(55),Q(60),Q(65),Q(70))
        cuts=tuple(a+(b-a)*Q(j,refinement)
                   for a,b in zip(raw,raw[1:]) for j in range(refinement))+(raw[-1],)
        coefficients=tuple(map(enclose,width_coef(270, alpha)))
    for left,right in zip(cuts,(*cuts[1:],None)):
        bound=row_endpoint(enclose(left),coefficients)
        assert bound>0
        yield left/scale,None if right is None else right/scale,bound,False


def gram(lo, hi, n, refinement, tail_kind, alpha=Q(0), *, row_builder=None):
    if row_builder is None:
        row_builder = lower_rows
    powers=[arb(0) for _ in range(4*n+1)]
    tail_ratio=arb(0)
    excess=arb(0)
    for a,b,c,origin in row_builder(lo, refinement, alpha):
        l=enclose(a).sqrt()
        h=None if b is None else enclose(b).sqrt()
        pp=moments(arb(1),l,h,4*n+1)
        shift=int(not origin)
        for k in range(len(powers)):
            powers[k]+=pp[k+shift]/c
        cap=h if not origin and b is not None and b<=1 else arb(1)
        tail_ratio=max(tail_ratio,(cap/c).upper())
        if tail_kind=="reciprocal":
            if origin:
                excess+=2*h/c
            elif b is None:
                assert 1/c <= 2
            else:
                excess+=(1/c-2).nonnegative_part()*enclose(b-a)
    r=enclose(hi)
    F=arb_mat([[r**j*arb((-1)**k*comb(j,k))/factorial(k) if k<=j else arb(0)
                for k in range(n+1)] for j in range(1,n+1)])
    O=arb_mat([[r**j*r.sqrt()*arb((-1)**k*comb(j+1,k+1))/factorial(k) if k<=j else arb(0)
                for k in range(n)] for j in range(n)])
    def M(i,j,s):
        return arb_mat([[powers[2*(k+h)+s] for h in range(j)] for k in range(i)])
    def a(i,s):
        return arb_mat([[powers[2*j+s]] for j in range(i)])
    cf=F*a(n+1,0)
    co=O*a(n,1)
    A=F*M(n+1,n+1,0)*F.transpose()-cf*cf.transpose()/powers[0]
    B=F*M(n+1,n,1)*O.transpose()-cf*co.transpose()/powers[0]
    C=O*M(n,n,2)*O.transpose()-co*co.transpose()/powers[0]
    G=arb_mat([[A[i,j] if i<n and j<n else B[i,j-n] if i<n else B[j,i-n] if j<n else C[i-n,j-n]
                for j in range(2*n)] for i in range(2*n)])
    gap=1-enclose(hi)**2
    tail_factor=2+excess/gap if tail_kind=="reciprocal" else tail_ratio*(1+1/gap)
    return G,tail_factor


@cache
def assoc_to_radial(m,p):
    h=m//2
    odd=m%2
    d=[]
    for k in range(p+h+1):
        val=0
        for a in range(max(0,k-h),p+1):
            o=a+h
            val+=((-1)**(a+k))*comb(p+m,p-a)*(factorial(o)//factorial(a))*comb(o+odd,k+odd)
        d.append(val)
    return d


def energy(lo, hi, N, M, alpha=Q(0)):
    r=enclose(hi)
    ratio=enclose(lo/hi)
    terms={0:[],1:[]}
    for m in range(1,M+1):
        odd=m%2
        w=(8+2*alpha)*odd-Q(27,4)*(m%3!=0)
        if not w:
            continue
        sign=int(w>0)-int(w<0)
        assert sign==(1 if odd else -1)
        for p in range(max(0,(2*N-m)//2+1)):
            ss=assoc_to_radial(m,p)
            h=m//2
            weight=(enclose(Q(factorial(p),factorial(p+m))*2*abs(w))).sqrt()/(arb.pi()*m)
            if not odd:
                # The negative angular energies must be bounded at
                # the lower rate, but their coordinates remain at hi.
                weight*=ratio**(p+h)
            coeff=[weight*r**(p+h-j)*val for j,val in enumerate(ss)]
            if not odd:
                coeff=coeff[1:]
            coeff+= [arb(0)]*(N-len(coeff))
            assert len(coeff)==N
            terms[odd].append(coeff)
    C0=arb_mat(terms[0])
    C1=arb_mat(terms[1])
    A=arb_mat([[int(i==j) for j in range(N)] for i in range(N)])-C0.transpose()*C0
    B=C1.transpose()*C1
    return arb_mat([[A[i,j] if i<N and j<N else B[i-N,j-N] if i>=N and j>=N else arb(0)
                    for j in range(2*N)] for i in range(2*N)])


def tail(rate, N, M, cap, alpha=Q(0)):
    r=enclose(rate)
    m=M+1 if M%2==0 else M+2
    angular_tail=r**(2*N+1)
    if m<2*N+1:
        angular_tail+=8*r**m/(m*m*arb.pi()**2*(1-r*r))
    return cap*(r**(2*N+2)+2*(1+enclose(alpha)/4)*angular_tail)


def verify(entry):
    low,high,finite,tail_cap,total=map(Q,(
        entry["lower"],entry["upper"],entry["k"],entry["tail"],entry["c"]))
    n,m=entry["N"],entry["M"]
    refinement=entry["refinement"]
    tail_kind=entry["tail_kind"]
    assert 0<low<=high<1 and 0<finite<total<1 and 0<tail_cap
    assert finite+tail_cap==total and 0<m<=2*n
    assert tail_kind in ("origin","reciprocal")
    assert len(entry["probes"])==len(entry["tau"])==1
    ctx.prec=entry["precision"]
    gram_matrix,cap=gram(low,high,n,refinement,tail_kind)
    finite_matrix=energy(low,high,n,m)
    assert tail(high,n,m,cap)<enclose(tail_cap)
    test=enclose(finite)*gram_matrix-gram_matrix*finite_matrix*gram_matrix
    for tau0,probe in zip(entry["tau"],entry["probes"],strict=True):
        tau=Q(tau0)
        assert len(probe)==2*n and all(type(k) is int for k in probe) and tau>0
        response=gram_matrix*arb_mat([[enclose(Q(k,SCALE))] for k in probe])
        test+=enclose(tau)*response*response.transpose()
    pivot=positive_pivots(test)
    print(f"[{low}, {high}] one probe, c < {total}, finite pivot {pivot.lower()}",
          flush=True)


def verify_purity_repair():
    from check_three_cell_d900_inner_0888 import probe, probe_vector

    rate, alpha = Q(".95"), Q(".30")
    degree, harmonics = 108, 96
    ctx.prec = 2600
    gram_matrix, factor = gram(rate, rate, degree, 4, "reciprocal", alpha)
    head = energy(rate, rate, degree, harmonics, alpha)
    error = tail(rate, degree, harmonics, factor, alpha)
    assert error < enclose(Q(".000201952"))
    physical_probe = probe_vector(probe(), 2*degree, rate, Q(".90"))
    response = gram_matrix * physical_probe
    test = enclose(Q(".998")) * gram_matrix - gram_matrix * head * gram_matrix
    test += 8 * response * response.transpose()
    pivot = positive_pivots(test)
    print("purity repair at .95, c < .999, tau = 8, tail",
          error.upper(), "pivot", pivot, flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=WITNESSES)
    parser.add_argument("--only",type=int)
    parser.add_argument("--purity-repair", action="store_true")
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    if args.purity_repair:
        verify_purity_repair()
        return
    bank=json.loads(args.input.read_text())
    assert bank["cover"] and bank["checks"]
    cover=[bank["checks"][i] for i in bank["cover"]]
    assert Q(cover[0]["lower"])==Q(bank["starts"])
    assert Q(cover[-1]["upper"])==Q(bank["ends"])
    assert all(Q(a["upper"])==Q(b["lower"]) for a,b in zip(cover,cover[1:]))
    checks=bank["checks"] if args.only is None else [bank["checks"][args.only]]
    assert args.workers>0
    if args.workers==1:
        for entry in checks:
            verify(entry)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(verify,checks))


if __name__=="__main__":
    main()
