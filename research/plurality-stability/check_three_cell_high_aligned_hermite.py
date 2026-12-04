"""Directed Hermite comparison near equal radial widths on [.88,.95]."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_exact_aligned_hessian import moments
from check_three_cell_radial_angular_prices import enclose, positive_pivots


WIDTH_CAP = Q(1, 2000)
NEGATIVE_COSINE = Q(".999995")
POSITIVE_COSINE = Q(".49725")
BANDS = (
    (".880", ".925", ".0015", 104, 36, ".994"),
    (".925", ".940", ".00075", 124, 44, ".997"),
    (".940", ".950", ".00025", 144, 48, ".999"),
)
REFLECTED_DEGREE = 18
PRECISION = 680


def reciprocal_row(rate, c, b, mesh):
    scale = rate / (1 - (rate*c)**2).sqrt()
    rows = []
    for j in range(3*mesh+1):
        left = arb(j)/mesh
        u = scale*left
        lower = (c*(-c*u).erfc() +
                 b*(-(c*c-b*b)*u*u).exp()*(b*u).erfc()).lower()
        assert lower > 0
        rows.append((left, 1/lower))
    return rows


def hermite_polynomials(scale, weights):
    x = arb_poly([0, (2*scale).sqrt()])
    polys = [arb_poly([(scale/arb.pi()).sqrt().sqrt()])]
    if len(weights) > 1:
        polys.append(x*polys[0])
    for j in range(1, len(weights)-1):
        polys.append((x*polys[-1]-arb(j).sqrt()*polys[-2])*(1/arb(j+1).sqrt()))
    return [p*a for p,a in zip(polys,weights,strict=True)]


def gram(left, right, exponent, rows):
    nl = max(p.degree() for p in left)+1
    nr = max(p.degree() for p in right)+1
    sequence = [a/2 for a in moments(rows,exponent,nl+nr-2)]
    hankel = arb_mat([[sequence[i+j] for j in range(nr)] for i in range(nl)])
    L = arb_mat([[p[j] for j in range(nl)] for p in left])
    R = arb_mat([[p[j] for j in range(nr)] for p in right])
    return L*hankel*R.transpose()


def identity(size, scale):
    return arb_mat([[scale if i == j else 0 for j in range(size)] for i in range(size)])


def transport_error(lo, hi, c, b):
    """Bound the reflected-kernel error and displacement of the balance plane."""
    dl, dh = 1-(lo*c)**2, 1-(hi*c)**2
    decay = (1+(lo*c)**2)/(2*dl)
    intercept = max(abs(lo*c*c/dl-1/lo).upper(), abs(hi*c*c/dh-1/hi).upper())
    coefficient = (2*hi*c*c+b*(1+(hi*c)**2))/dh**2
    scale = 2/(lo*(arb.pi()*dh).sqrt()*(c+b))
    moment = (intercept**2/(2*decay) + 2*intercept*coefficient/(2*decay)**2
              + 2*coefficient**2/(2*decay)**3)
    reflected_error = (hi-lo)*scale*(arb.pi()*moment/4).sqrt()

    left_balance = 2*(1-lo*lo)/dl-1
    right_balance = 2*(1-hi*hi)/dh-1
    assert right_balance > 0
    fourth_moment = (arb(5)/2).gamma()/(2*right_balance**(arb(5)/2))
    distance = (left_balance-right_balance)*(fourth_moment/(4*(c+b))).sqrt()
    mass_norm = (arb.pi().sqrt()/(2*(2*c+b)*left_balance.sqrt())).sqrt()
    balance_error = 8*distance/(lo*(c+b)*mass_norm)
    return reflected_error+balance_error, left_balance/2


def verify_slab(job):
    left,right,degree,mesh,cap = job
    ctx.prec = PRECISION
    lo,hi,c,b = map(enclose,(left,right,NEGATIVE_COSINE,POSITIVE_COSINE))
    angle = arb.pi()*2*enclose(WIDTH_CAP)
    assert c < angle.cos() and -b > (2*arb.pi()/3-angle).cos()
    d = 1-(lo*c)**2
    reflected_scale = (1-(lo*b)**2)/d
    reflected_decay = reflected_scale/2+(c*c-b*b)*lo*lo/(2*d)
    error,balance_decay = transport_error(lo,hi,c,b)
    reflected = REFLECTED_DEGREE
    positive = hermite_polynomials(arb(1),[(2/lo*(hi*c)**j).sqrt() for j in range(degree+1)])
    cross = hermite_polynomials(reflected_scale,[(2/lo*(lo*b)**j).sqrt() for j in range(reflected+1)])
    rows = reciprocal_row(lo,c,b,mesh)

    A = gram(positive,positive,arb(1),rows)
    B = gram(positive,cross,arb(1)/2+reflected_decay,rows)
    C = gram(cross,cross,2*reflected_decay,rows)
    balance = [arb_poly([1])]
    a = gram(positive,balance,arb(1)/2+balance_decay,rows)
    b0 = gram(cross,balance,reflected_decay+balance_decay,rows)
    norm = gram(balance,balance,2*balance_decay,rows)[0,0]
    assert norm > 0
    A -= a*a.transpose()/norm
    B -= a*b0.transpose()/norm
    C -= b0*b0.transpose()/norm

    size = len(positive)
    even = list(range(0,reflected+1,2))
    odd = list(range(1,reflected+1,2))
    n = size+len(even)
    G = arb_mat([[A[i,j] if i < size and j < size else
                  B[i,even[j-size]] if i < size else
                  B[j,even[i-size]] if j < size else C[even[i-size],even[j-size]]
                  for j in range(n)] for i in range(n)])
    V = arb_mat([[B[i,k] if i < size else C[even[i-size],k] for k in odd]
                 for i in range(n)])
    H = arb_mat([[C[i,j] for j in odd] for i in odd])
    tail = 2/(lo*(c+b))*((hi*c)**(degree+1)+(lo*b)**(reflected+1))
    bound = enclose(cap)-(error+tail).upper()
    assert bound > 0
    negative = identity(len(odd),bound)+H
    positive_pivots(negative)
    pivot = positive_pivots(identity(n,bound)-G+V*negative.inv()*V.transpose())
    return float(pivot),float(error.upper()),float(tail.upper())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    jobs = []
    previous = Q(22,25)
    for left,right,width,degree,mesh,cap in BANDS:
        left,right,width,cap = map(Q,(left,right,width,cap))
        assert left == previous and 0 < cap <= Q(".999")
        count = (right-left)/width
        assert count.denominator == 1
        jobs.extend((left+j*width,left+(j+1)*width,degree,mesh,cap)
                    for j in range(count.numerator))
        previous = right
    assert previous == Q(19,20)
    if args.workers == 1:
        results = list(map(verify_slab,jobs))
    else:
        with ProcessPoolExecutor(args.workers) as pool:
            results = list(pool.map(verify_slab,jobs))
    print("verified slabs",len(results),"width cap",WIDTH_CAP,
          "operator bound .999 and minimum Schur pivot",min(row[0] for row in results),
          flush=True)


if __name__ == "__main__":
    main()
