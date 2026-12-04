"""Directed .95 obstruction to the fixed rank-two row with arbitrary phase pricing."""
from fractions import Fraction as Q
import hashlib
import json
from math import comb, factorial
from pathlib import Path

from flint import arb,arb_mat,ctx

from check_three_cell_sharp_angular_diagonal import sharp_rows,sharp_gram
from check_three_cell_radial_angular_prices import enclose,positive_pivots

FIXTURE = Path(__file__).with_name("three_cell_phase_price_obstruction.json")
THREE_MODES = Path(__file__).with_name("three_cell_phase_price_three_mode_obstruction.json")

def read_fixture(path):
    raw=path.read_bytes()
    rec=json.loads(raw)
    scale=rec['scale']
    assert type(scale) is int and scale>0
    e=tuple(Q(z,scale) for z in rec["edge_numerators"])
    assert e[0]==1 and e[-1]==0 and all(a>b for a,b in zip(e,e[1:]))
    delta=Q(rec['contraction'])
    shift=tuple(map(Q,rec['shift']))
    assert 0<delta<1 and sum(shift)==0
    iws=[]
    mean=[]
    for patterns in rec['panels']:
        assert sum(row[0] for row in patterns)==scale
        panel=[]
        for row in patterns:
            assert len(row)==4 and min(row)>=0 and sum(row[1:])==scale
            w=Q(row[0],scale)
            p=tuple(Q(t,scale)*(1-delta)+delta/3+a for t,a in zip(row[1:],shift,strict=True))
            assert sum(p)==1 and min(p)>=0
            panel.append((w,p))
        mean.append(tuple(sum(w*p[j] for w,p in panel) for j in range(3)))
        iws.append(panel)
    assert len(mean)==len(e)-1
    assert all(sum((u-v)*p[j] for u,v,p in zip(e[:-1],e[1:],mean,strict=True))==Q(1,3)
               for j in range(3))
    print('exact balanced input',hashlib.sha256(raw).hexdigest(),
          'panels',len(mean),'patterns',sum(map(len,iws)),flush=True)
    return rec,e,iws,mean

def gamma_survival(x,n):
    if x is None:
        return [arb(0)]*n
    if x.is_zero():
        return [arb(1)]*n
    root=x.sqrt()
    term1=2/arb.pi().sqrt()*root*(-x).exp()
    term2=x*(-x).exp()
    ans=[root.erfc()+term1,(-x).exp()+term2]
    terms=[term1,term2]
    for j in range(3,n+1):
        next_term=terms[j-3]*x/(arb(j)/2)
        terms.append(next_term)
        ans.append(ans[j-3]+next_term)
    return ans[:n]

def laguerre_antiderivative(t,e,n):
    if t is None:
        return [arb(0)]*n
    last=arb(1)
    now=1-t
    vals=[e*(last-now)]
    for j in range(1,n):
        new=((2*j+1-t)*now-j*last)/(j+1)
        vals.append(e*(now-new))
        last,now=now,new
    return vals

def certified_order(a,b):
    if a < b:
        return -1
    if a > b:
        return 1
    assert a.is_exact() and b.is_exact() and a == b
    return 0


def radial_data(pure,e,ends,mean,rate):
    rr=pure['radial']
    directed=tuple(map(Q,rr['radial_breaks']))
    vv=tuple(map(Q,rr['annular_reciprocals']))
    tau=tuple(map(Q,rr['tau']))
    tail=Q(rr['tail'])
    assert len(directed)==len(vv) and directed[0]==0 and all(x<y for x,y in zip(directed,directed[1:]))
    assert min(vv)>0 and max(1/v+tail for v in vv)<1
    J=rr['degree']
    physical=rr['directions']
    scale=rr['probe_scale']
    assert all(len(p)==J and all(type(x) is int for x in p) for p in physical)
    assert scale==2**24 and 0<rate<1 and len(physical)==len(tau)
    assert all(0<u<1 for u in tau)
    rows=sharp_rows(rate,True)
    schedule=[]
    for a,b,c,origin in rows:
        for l,h,v in zip(directed,(*directed[1:],None),vv,strict=True):
            left=max(a,l)
            rr=[f for f in (b,h) if f is not None]
            right=min(rr) if rr else None
            if right is None or left<right:
                schedule.append((left,right,c,origin,v))
    _,tail0=sharp_gram(rows,rate,J)
    assert tail0<enclose(tail)
    G,_=sharp_gram([(l,r,c/enclose(v),a) for l,r,c,a,v in schedule],rate,J)
    B=arb_mat([[int(i==j) for j in range(J)] for i in range(J)])
    for mu,p in zip(tau,physical,strict=True):
        v=arb_mat([[enclose(Q(z,scale))] for z in p])
        B-=enclose(mu)*v*v.transpose()
    first=positive_pivots(B)
    second=positive_pivots(B.inv()-G)
    print('certified annular Gram',first,second,'tail upper',tail0.upper(),flush=True)
    u2=[]
    for panel in pure['_patterns']:
        sq=sum(w*sum((x-Q(1,3))**2 for x in p) for w,p in panel)
        u2.append(enclose(sq))
    weights=[arb(0) for _ in mean]
    def F(t,origin):
        if t is None:
            return arb(0)
        if not origin:
            return (-t).exp()
        root=t.sqrt()
        return arb.pi().sqrt()/2*root.erfc()+root*(-t).exp()
    for l,h,c,origin,v in schedule:
        left=enclose(l)
        right=None if h is None else enclose(h)
        for k,(a,b) in enumerate(zip(ends[:-1],ends[1:])):
            assert a is not None
            lo=a if certified_order(a,left)>=0 else left
            hi=right if b is None else b if right is None else (
                b if certified_order(b,right)<=0 else right
            )
            if hi is None or certified_order(hi,lo)>0:
                weights[k]+=c*enclose(1/v+tail)*(F(lo,origin)-F(hi,origin))
    W=sum(x*y for x,y in zip(weights,u2,strict=True))
    upto=max(J,120)
    integrals=[laguerre_antiderivative(t,enclose(x),upto) for t,x in zip(ends,e,strict=True)]
    left=arb_mat([[(b[j]-a[j])*enclose(rate**(j+1)) for a,b in zip(integrals,integrals[1:])]
                       for j in range(upto)])
    means=arb_mat([[enclose(x-Q(1,3)) for x in v] for v in mean])
    modes=left*means
    Y=arb_mat([[enclose(Q(x,scale)) for x in p] for p in physical])
    beta=Y*arb_mat([[modes[i,j] for j in range(3)] for i in range(J)])
    eps=sum(enclose(tau[i])*sum(beta[i,j]**2 for j in range(3)) for i in range(len(tau)))
    exact_head=sum(modes[i,j]**2 for i in range(upto) for j in range(3))
    exact_hi=exact_head+enclose(Q(2,3)*rate**(2*upto+2))
    print('rank-two radial budget',W+eps,'actual radial head range',
          exact_head.lower(),exact_hi.upper(),flush=True)
    return W+eps,exact_hi

def angular(rate, order, ends, patterns):
    d=1-rate**2
    vals=[gamma_survival(t/enclose(d) if t is not None else None,order) for t in ends]
    mass=arb_mat([[lo[n]-hi[n] for lo,hi in zip(vals[:-1],vals[1:])]
                  for n in range(order)])
    prim=[]
    h2=[]
    pi=arb.pi()
    for panel in patterns:
        base=[(enclose(weight),[pi*enclose(x) for x in p]) for weight,p in panel]
        f1=[arb(0)]*(3*order)
        f2=[arb(0)]*order
        for weight,x in base:
            for j,u in enumerate(x):
                s=u.sin()
                two=2*u.cos()
                old=arb(0)
                for k in range(order):
                    # Trigonometric recurrence is numerically unstable in ball radii for
                    # some angles. Recompute in fixed small blocks.
                    if k%12==0:
                        s=(u*(k+1)).sin()
                        old=(u*k).sin()
                    f1[3*k+j]+=weight*s
                    f2[k]+=weight*s*s
                    old,s=s,two*s-old
        prim.append(f1)
        h2.append([x-sum(f1[3*k+j]**2 for j in range(3)) for k,x in enumerate(f2)])
    a=mass*arb_mat(prim)
    jensen=mass*arb_mat(h2)
    result=arb(0)
    variance=[arb(0) for _ in range(order)]
    coeff=[enclose(d*2*rate)*(pi/4),enclose(d*2*rate*rate)]
    for n in range(3,order+1):
        coeff.append(coeff[n-3]*enclose(rate**2*Q(n,n-1)))
    for n in range(1,order+1):
        for m in range(1+(n%2==0),n+1,2):
            q=enclose(Q(comb(n,(n-m)//2),2**(n-1)*m*m))/pi**2
            local_variance=jensen[n-1,m-1]
            at_simplex=enclose(Q(9,4) if m%3 else Q(0))
            result+=coeff[n-1]*q*(local_variance-at_simplex+
                                   sum(a[n-1,3*(m-1)+j]**2 for j in range(3)))
            variance[m-1]+=coeff[n-1]*q*local_variance
    tail=(enclose(6*d*rate**(order+1))*(enclose(Q(order+2)/ (1-rate))
          +enclose(rate/(1-rate)**2)) / pi**2).upper()
    return result, tail, variance, [row[0] for row in h2]

def grouped_first_mode_reserve(rate, ends, local_variances):
    """Deduct within-panel variance using shared offsets for gamma blocks."""
    scale = enclose(1 - rate**2)
    a = enclose(Q(3, 2))

    def mass(left, right, shape):
        upper = (left / scale).gamma_upper(shape, 1)
        if right is None:
            return upper
        return upper - (right / scale).gamma_upper(shape, 1)

    block_losses = []
    for first, last in ((0, 2), (3, 6), (7, 12), (13, 20)):
        # The higher-shape density is the smaller one below the crossing.
        crossing = scale * (((last + a).gamma() / (first + a).gamma()).log() /
                            (last - first)).exp()
        block_weight = sum(
            2 * scale * enclose(rate**(1 + 2*j)) * (j + a).gamma()**2 /
            (arb.pi()**2 * factorial(j) * factorial(j+1))
            for j in range(first, last + 1)
        )
        expected_variance = arb(0)
        for left, right, local_variance in zip(ends[:-1], ends[1:],
                                                 local_variances, strict=True):
            if certified_order(left, crossing) >= 0:
                panel_mass = mass(left, right, first + a)
            elif right is not None and certified_order(right, crossing) <= 0:
                panel_mass = mass(left, right, last + a)
            else:
                panel_mass = (mass(left, crossing, last + a) +
                              mass(crossing, right, first + a))
            # Both factors are nonnegative by definition, including pure
            # panels whose computed variance ball can straddle zero.
            expected_variance += (max(arb(0), panel_mass.lower()) *
                                  max(arb(0), local_variance.lower()))
        block_losses.append(block_weight * expected_variance)
    return block_losses


def verify_fixture(path, order):
    raw, panel_edges, widths, mean = read_fixture(path)
    raw["_patterns"] = widths
    rate = Q(raw["rate"])
    assert rate == Q(19, 20)
    endpoints = [-enclose(edge).log() if edge else None for edge in panel_edges]
    radial_upper, exact_radial = radial_data(raw, panel_edges, endpoints, mean, rate)
    truncated, tail, variances, first_mode = angular(rate, order, endpoints, widths)
    lo = (radial_upper + truncated - tail).lower()
    hi = (radial_upper + truncated + tail).upper()
    losses = [enclose(1 - rate**2) * term for term in variances]
    block_losses = grouped_first_mode_reserve(rate, endpoints, first_mode)
    assert all(term >= 0 for term in losses)
    print("order", order, "phase floor", lo, hi, "signed tail cap", tail, flush=True)
    print("using exact radial energy", (exact_radial + truncated + tail).upper(), flush=True)
    print("first three gap penalties", [str(term.lower()) for term in losses[:3]], flush=True)
    print("with first-mode gamma blocks",
          (hi - sum(block_losses)).upper(), flush=True)
    print("with every retained conditional variance", (hi - sum(variances)).upper(), flush=True)
    return lo, hi, losses, block_losses, exact_radial + truncated + tail


def main():
    ctx.prec = 384
    lo, hi, losses, blocks, radial = verify_fixture(FIXTURE, 300)
    assert lo > enclose(Q(37, 10000)) and hi < enclose(Q(39, 10000))
    assert radial < enclose(-Q(2728, 100000))
    assert hi - losses[0] < enclose(-Q(39, 100000))
    assert hi - sum(losses[:2]) < enclose(-Q(23, 10000))
    assert hi - sum(blocks) < enclose(-Q(1663, 100000))
    lo, hi, losses, blocks, _ = verify_fixture(THREE_MODES, 410)
    assert lo - sum(losses[:3]) > enclose(Q(13, 100000))
    assert hi - sum(blocks) < enclose(-Q(856, 100000))


if __name__ == "__main__":
    main()
