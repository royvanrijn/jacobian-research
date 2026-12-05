"""Directed comparison with one balanced width pinned to the inner disk."""
from math import comb, factorial
from fractions import Fraction as Q
import argparse
import json

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_aligned_pair_midpoint import (
    HEAD, cosine_weights, gamma_masses, harmonic_table,
)
from check_three_cell_phase_price_obstruction import gamma_survival
from check_three_cell_radial_angular_prices import enclose, moments, positive_pivots
from check_three_cell_sharp_aligned_pair import WITNESSES, SCALE


def normalized_q(n):
    v = sum(q*Q(2,m*m) for m,q in cosine_weights(n) if m%2)
    assert v > 0
    return enclose(v)/arb.pi()**2


def sigma_rows(lo, hi, grid, head):
    r, u = enclose(lo),enclose(hi)
    d = 1-u**2
    k0 = r**2/(1-r**2)
    k1 = u**2/d
    t0 = enclose(Q(3,2)).log()
    # Each k^(n/2) exp(-k*t) GammaSurv_n(t0*(1+k)) is log-concave in k.
    sv0,sv1 = [gamma_survival(t0*(1+k),head) for k in (k0,k1)]
    cos_coef = [(n,normalized_q(n),sv0[n-1],sv1[n-1]) for n in range(1,head+1,2)]

    def calc(t):
        kl,kh = k0*t,k1*t
        left = (-kl).exp()*(arb.pi()*kl).sqrt()
        right = (-kh).exp()*(arb.pi()*kh).sqrt()
        out = arb(0)
        for n,q,v0,v1 in cos_coef:
            out += min((left*v0).lower(),(right*v1).lower())*q
            left *= 2*kl/(n+1)
            right *= 2*kh/(n+1)
        return (2*out).lower()

    edges = [t0,*map(enclose,grid)]
    assert all(0<a<b for a,b in zip(edges,edges[1:]))
    weights = [calc(edges[0])]
    for t in edges[1:]:
        weights.append(max(weights[-1],calc(t)))
    assert all(w>0 for w in weights)
    # Row monotonicity makes left-endpoint lower bounds valid up to infinity.
    return list(zip(edges,edges[1:]+[None],weights))


def restricted_gram(rate, deg, rows):
    r = enclose(rate)
    quads = [arb(0) for _ in range(2*deg+1)]
    for left,right,row in rows:
        L=left.sqrt()
        R=None if right is None else right.sqrt()
        pp = moments(arb(1), L, R, 4*deg+1)
        for j in range(2*deg+1):
            quads[j] += pp[2*j+1]/row
    B = arb_mat([[r**j*((-1)**k*comb(j,k))/factorial(k) if k<=j else arb(0)
                  for k in range(deg+1)] for j in range(1,deg+1)])
    Qm = arb_mat([[quads[j+k] for k in range(deg+1)] for j in range(deg+1)])
    v = B*arb_mat([[x] for x in quads[:deg+1]])
    return B*Qm*B.transpose()-v*v.transpose()/quads[0]


def verify_split(lo,hi,deg,parts,cap):
    grid=[Q(2,5)+Q(j,parts) for j in range(1,8*parts)]
    rows = sigma_rows(lo,hi,grid,135)
    g = restricted_gram(hi,deg,rows)
    tail = enclose(hi)**(2*(deg+1))/min(row for _,_,row in rows)
    top = enclose(cap)-tail
    bound = arb_mat([[top if j==k else arb(0) for k in range(deg)]
                    for j in range(deg)])-g
    slack = positive_pivots(bound)
    return slack.lower(),tail.upper()


def aligned_baseline(rate):
    p=[(Q(0),Q(0),Q(1)),(Q(1,2),Q(1,2),Q(0))]
    edges=[Q(1),Q(2,3),Q(0)]
    r, pi = enclose(rate), arb.pi()
    scale = 1-r**2
    masses = gamma_masses(edges,scale)
    z = masses*arb_mat([[enclose(w-Q(1,3)) for w in row] for row in p])
    sine = masses*harmonic_table(p,True)
    weights = [scale,scale*r*pi/2]
    for n in range(2,HEAD+1):
        weights.append(weights[n-2]*rate.numerator**2/rate.denominator**2*n/(n-1))
    value = arb(0)
    for n in range(HEAD+1):
        q = cosine_weights(n)
        q0 = enclose(q[0][1]) if n%2==0 else arb(0)
        actual = sum(enclose(a)/(m*pi)**2*
                     (sum(sine[n,3*(m-1)+j]**2 for j in range(3))-arb(9)/4*(m%3!=0))
                     for m,a in q if m)
        value += weights[n]*(q0*sum(z[n,j]**2 for j in range(3))+actual)
    # The per-degree aligned gain has modulus ≤4.
    tail = 4*scale*r**(HEAD+1)*((HEAD+2)/(1-r)+r/(1-r)**2)
    return value+tail


def s_simplex(v):
    r = enclose(v)
    return arb(1)/3+3*((-r).acos()**2-(r/2).acos()**2)/(4*arb.pi()**2)


def rates(start, stop, count):
    return [start+(stop-start)*Q(j,count) for j in range(count+1)]


def verify_slab(args):
    lo,hi,deg,parts,cap=args
    ctx.prec=640
    assert 0<lo<=hi<1 and cap<1
    margin, tail = verify_split(lo,hi,deg,parts,cap)
    baseline = aligned_baseline(hi) + s_simplex(hi) - s_simplex(lo)
    assert baseline < -enclose(Q(24,1000)), (lo,hi,baseline)
    return (lo,hi,float(margin),float(tail),float(baseline.upper()))


def probe_polynomial(entry):
    n = entry["N"]
    r = enclose(Q(entry["upper"]))
    v = [enclose(Q(a,SCALE)) for a in entry["probes"][0]]
    out = [arb(0) for _ in range(2*n+1)]
    norm_e, norm_o = arb(0),arb(0)
    for j in range(1,n+1):
        a = v[j-1]*r**j
        norm_e += a*a
        for k in range(j+1):
            out[2*k] += a*(-1)**k*comb(j,k)/factorial(k)
    for j in range(n):
        a = v[j+n]*r**j*r.sqrt()
        norm_o += (j+1)*a*a
        for k in range(j+1):
            out[2*k+1] += a*(-1)**k*comb(j+1,k+1)/factorial(k)
    return arb_poly(out),(2*(norm_e+norm_o)).sqrt()


def integral(p,a,b):
    weights= moments(arb(1),a,b,p.degree()+1)
    return sum(c*w for c,w in zip(p.coeffs(),weights[1:],strict=True))


def positive_part(p,left,right,depth=0):
    m = (left+right)/2
    half = ((right-left)/2).upper()
    box = p(arb_poly([m,1]))(arb(0,half))
    if box <= 0:
        return arb(0)
    if box >= 0:
        return integral(p,left,right)
    mass = (-left**2).exp()-(-right**2).exp()
    worst = box.upper()*mass
    if worst < enclose(Q(1,10**11)):
        return arb(0,worst.upper())
    assert depth < 55
    return positive_part(p,left,m,depth+1)+positive_part(p,m,right,depth+1)


def threshold(entry,distance):
    phi, norm = probe_polynomial(entry)
    delta = enclose(distance)
    t0 = enclose(Q(3,2)).log().sqrt()
    end = arb(50).sqrt()
    a = (-((arb(2)/3)+delta/2).log()).sqrt()
    b = (-((arb(2)/3)-delta/2).log()).sqrt()
    l = phi(b)
    x = phi(a)-l
    assert x>0
    left = positive_part(phi-l-x,arb(0),t0)
    right = positive_part(phi-l,t0,end)
    tail = norm*(-end**2/2).exp()+l.abs_upper()*(-end**2).exp()
    cap = l/3+x*(arb(1)/3-delta/2)+left+right+tail-integral(phi,arb(0),None)/3
    disk_beta=integral(phi,arb(0),t0)-integral(phi,arb(0),None)/3
    return cap,disk_beta


def verify_point_probe_price():
    ctx.prec = 640
    rate, distance = Q(9,10), Q(227,10000)
    verify_split(rate,rate,32,5,Q(99,100))
    assert aligned_baseline(rate) < -enclose(2*distance)
    bank = json.loads(WITNESSES.read_text())
    rc = next(i for i in bank["checks"] if Q(i["lower"]) == Q(i["upper"]) == rate)
    cap, disk_beta = threshold(rc,distance)
    assert cap < enclose(Q(236917,10**6))
    assert disk_beta > enclose(Q(23725,10**5))
    print("r=.90 every surviving label beta below .236917; disk beta above .23725",
          float(cap.upper()),float(disk_beta.lower()))


def main():
    from concurrent.futures import ProcessPoolExecutor
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    slabs = []
    for lo,hi,count,deg,parts in (
            (Q(88,100),Q(92,100),20,42,15),
            (Q(92,100),Q(94,100),20,55,18),
            (Q(94,100),Q(95,100),20,68,25)):
        edges=rates(lo,hi,count)
        slabs.extend((a,b,deg,parts,Q(99,100)) for a,b in zip(edges,edges[1:]))
    assert args.workers>0
    assert slabs[0][0]==Q(22,25) and slabs[-1][1]==Q(19,20)
    assert all(a[1]==b[0] for a,b in zip(slabs,slabs[1:]))
    if args.workers>1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            result = list(pool.map(verify_slab,slabs))
    else:
        result = list(map(verify_slab,slabs))
    for a,b,m,t,v in result:
        print(f"[{a}, {b}]: restricted splitting cap .99, pivot {m:.6f}, "
              f"tail {t:.6f}, baseline upper {v:.9f}")
    print(f"{len(result)} adjoining slabs. Excluded aligned profiles with a width "
          "within .012 in ordinary radial L1 distance of the inner mass-third disk.")
    verify_point_probe_price()


if __name__=="__main__":
    main()
