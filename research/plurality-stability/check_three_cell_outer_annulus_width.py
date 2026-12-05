"""Directed width comparison near the outer Gaussian mass-third annulus."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import argparse

from flint import arb, arb_mat, ctx

from check_three_cell_aligned_pair_midpoint import cosine_weights
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_inner_disk_width import restricted_gram, s_simplex


def normalized_q(n):
    v = sum(q*Q(2,m*m) for m,q in cosine_weights(n) if m%2)
    assert v > 0
    return enclose(v)/arb.pi()**2


def sigma_rows(lo,hi,parts,head):
    r,u=enclose(lo),enclose(hi)
    k0,k1=r**2/(1-r**2),u**2/(1-u**2)
    t0 = arb(3).log()
    # The gamma CDF and the radial power give separate log-concavity
    # in k and t. Taking the smallest corner value bounds each term.
    gamma0,gamma1 = [gamma_survival(t0*(1+k),head) for k in (k0,k1)]
    cosines = [(n,normalized_q(n),1-gamma0[n-1],1-gamma1[n-1])
               for n in range(1,head+1,2)]

    def calc(left,right):
        state=[]
        for t in (left,right):
            for k in (k0,k1):
                z=k*t
                state.append((z,(-z).exp()*(arb.pi()*z).sqrt()))
        out=arb(0)
        for n,q,v0,v1 in cosines:
            factors=[(v*(v1 if j%2 else v0)).lower() for j,(z,v) in enumerate(state)]
            out += min(factors)*q
            state=[(z,v*2*z/(n+1)) for z,v in state]
        return (2*out).lower()
    if hi <= Q(9,10):
        boost=[Q(x,100) for x in (29,14,7,3)]
    elif hi <= Q(93,100):
        boost=[Q(x,100) for x in (47,28,21,15,8,4)]
    elif hi <= Q(95,100):
        boost=[Q(x,100) for x in (65,44,34,25,17,11,7,4)]
    elif hi <= Q(97,100):
        boost=[Q(x,100) for x in (79,54,46,36,28,20,14,10,5,3)]
    else:
        boost=[Q(x,100) for x in (84,58,47,38,30,23,17,11,8,5,3)]
    # For bin j, t=-log(1-j/96) is its exact physical origin.
    beta=[-enclose(Q(j,96)).log() for j in range(96,96-len(boost)-1,-1)]
    grid=[arb(0)]+[enclose(Q(j,parts)) for j in range(1,parts+parts//8)
                   if enclose(Q(j,parts))<t0]+[t0,*beta[1:]]
    grid=sorted(grid)
    cuts=[grid[0]]
    for t in grid[1:]:
        assert t>cuts[-1]
        cuts.append(t)
    def row(left,right):
        b=sum(boost[j] for j in range(len(boost))
              if beta[j]<(left+right)/2<beta[j+1])
        return calc(left,right)+enclose(b+Q(3,100))
    rows=[(a,b,row(a,b)) for a,b in zip(cuts,cuts[1:])]
    assert all(w>0 for _,_,w in rows)
    return rows, Q(sum(boost),192)+Q(1,100)


def verify_split(lo,hi,deg,parts,cap):
    rows,cost = sigma_rows(lo,hi,parts,135)
    g = restricted_gram(hi,deg,rows)
    tail = enclose(hi)**(2*(deg+1))/min(w for _,_,w in rows)
    top = enclose(cap)-tail
    bound = arb_mat([[top if j==k else arb(0) for k in range(deg)]
                    for j in range(deg)])-g
    slack = positive_pivots(bound)
    return slack.lower(),tail.upper(),cost


def aligned_baseline(rate,head):
    p=[(Q(1,2),Q(1,2),Q(0)),(Q(0),Q(0),Q(1))]
    r, pi = enclose(rate), arb.pi()
    scale=1-r**2
    arg=arb(3).log()/scale
    surv=[(-arg).exp(),*gamma_survival(arg,head)]
    z=arb_mat([[enclose(w-Q(1,3)) for w in row] for row in p])
    weights = [scale,scale*r*pi/2]
    for n in range(2,head+1):
        weights.append(weights[n-2]*rate.numerator**2/rate.denominator**2*n/(n-1))
    value=arb(0)
    for n in range(head+1):
        sa=surv[n]
        mean=sum(((1-sa)*z[0,i]+sa*z[1,i])**2 for i in range(3))
        q0=enclose(cosine_weights(n)[0][1]) if n%2==0 else arb(0)
        angular=arb(0)
        # All nonzero sine moments come from the two half labels on C.
        for m,a in cosine_weights(n):
            if m:
                angular+=enclose(a)/(m*pi)**2*(2*(1-sa)**2*(m%2)-arb(9)/4*(m%3!=0))
        value+=weights[n]*(q0*mean+angular)
    # Parseval in angle and Jensen under each radial tilt control the tail.
    return value+(1+r)*r**(head+1)


def rates(start, stop, count):
    return [start+(stop-start)*Q(j,count) for j in range(count+1)]


def verify_slab(args):
    lo,hi,deg,parts,head=args
    ctx.prec=max(640,8*deg)
    baseline=aligned_baseline(hi,head)+s_simplex(hi)-s_simplex(lo)
    margin, tail, cost=verify_split(lo,hi,deg,parts,Q(1))
    value=baseline+enclose(cost)
    assert value < -enclose(Q(9,1000)), (lo,hi,value)
    return (lo,hi,float(margin),float(tail),float(cost),float(value.upper()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    slabs = []
    for lo,hi,count,deg,parts,head in (
            (Q(88,100),Q(93,100),25,48,60,240),
            (Q(93,100),Q(95,100),10,70,80,240),
            (Q(95,100),Q(97,100),20,113,80,300),
            (Q(97,100),Q(98,100),20,180,120,400)):
        edges=rates(lo,hi,count)
        slabs.extend((a,b,deg,parts,head) for a,b in zip(edges,edges[1:]))
    assert args.workers>0
    assert slabs[0][0]==Q(22,25) and slabs[-1][1]==Q(49,50)
    assert all(a[1]==b[0] for a,b in zip(slabs,slabs[1:]))
    if args.workers>1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            result = list(pool.map(verify_slab,slabs))
    else:
        result = list(map(verify_slab,slabs))
    for a,b,m,t,c,v in result:
        print(f"[{a}, {b}]: restricted splitting cap 1, pivot {m:.6f}, "
              f"tail {t:.6f}, split cost {c:.8f}, gain upper {v:.9f}")
    print(f"{len(result)} adjoining slabs. Excluded aligned profiles with a width "
          "within .0045 in radial L1 distance of the outer mass-third annulus.")


if __name__=="__main__":
    main()
