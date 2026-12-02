"""Directed upper bound for balanced 4-by-4 quantile-panel competitors."""

import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from check_three_cell_signed_contact_band import simplex_values
from three_cell_signed_contact_directed_kernel import directed_rectangular_grid


BINS = 4
CELLS = BINS**2
FULL = (1 << CELLS)-1
SCALE = 1 << 40
PRECISION = 112
BANDS = [
    (Fraction(749,1000),Fraction(751,1000)),
    (Fraction(849,1000),Fraction(851,1000)),
    (Fraction(899,1000),Fraction(901,1000)),
]


def fixed_masks(n,k):
    return [sum(1 << i for i in subset) for subset in combinations(range(n),k)]


@lru_cache(maxsize=2)
def pure_parts(n, symmetric):
    """Three pure color masks, with the first two colors having five panels."""
    a,b,c = [],[],[]
    full = (1 << n)-1
    for first in fixed_masks(n,5):
        rem = full ^ first
        positions = [1 << i for i in range(n) if rem & (1 << i)]
        for sub in combinations(positions,5):
            second = sum(sub)
            third = rem ^ second
            if not symmetric or first < second < third:
                a.append(first)
                b.append(second)
                c.append(third)
    return tuple(np.array(x,dtype=np.int64) for x in (a,b,c))


def sums(upper):
    """All source rows against a subset, and all ordered pairs in the subset."""
    row = np.zeros((CELLS,FULL+1),dtype=np.int64)
    quadratic = np.zeros(FULL+1,dtype=np.int64)
    for index in range(CELLS):
        bit = 1 << index
        row[:,bit:2*bit] = row[:,:bit]+upper[:,index,None]
        quadratic[bit:2*bit] = quadratic[:bit]+2*row[index,:bit]+upper[index,index]
    return row,quadratic


@lru_cache(maxsize=CELLS*(CELLS+1)//2)
def translation(missing):
    """Embed the pure-part masks into the positions of the available panels."""
    remaining = [1 << i for i in range(CELLS) if i not in missing]
    # The kth original panel is packed into the kth remaining position.
    mapping = np.zeros(1,dtype=np.int64)
    for bit in remaining:
        mapping = np.concatenate((mapping,mapping+bit))
    return mapping


def maximize(upper):
    """Exact maximization of the rounded quadratic over all vertices."""
    if upper.shape != (CELLS,CELLS) or not np.array_equal(upper,upper.T):
        raise ValueError("Invalid symmetric panel kernel")
    if 9*sum(abs(int(x)) for x in upper.ravel())>=1 << 60:
        raise ValueError("Panel kernel outside the certified integer arithmetic range")
    row,quadratic = sums(upper)
    pure15 = pure_parts(15,True)
    pure14 = pure_parts(14,False)
    best = [(-1,None),(-1,None)]
    for i in range(CELLS):
        m = translation((i,))
        a,b,c = (m[x] for x in pure15)
        cross = 6*row[i,FULL ^ (1 << i)]+3*upper[i,i]
        values = 9*(quadratic[a]+quadratic[b]+quadratic[c])+cross
        j = int(np.argmax(values))
        val = int(values[j])
        if val > best[0][0]:
            best[0] = val,(i,int(a[j]),int(b[j]),int(c[j]))
    for i,j in combinations(range(CELLS),2):
        m = translation((i,j))
        a,b,c = (m[x] for x in pure14)
        values = 9*(quadratic[a]+quadratic[b]+quadratic[c])
        values += 6*(row[i,a]+row[j,b])+12*(row[i,c]+row[j,c])
        values += 5*(upper[i,i]+upper[j,j])+8*upper[i,j]
        k = int(np.argmax(values))
        val = int(values[k])
        if val > best[1][0]:
            best[1] = val,(i,j,int(a[k]),int(b[k]),int(c[k]))
    return best


def bounded_kernel(kernel):
    upper = np.array([int((x.upper()*SCALE).ceil().unique_fmpz()) for x in kernel.ravel()],
                     dtype=np.int64).reshape((CELLS,CELLS))
    classes = maximize(upper)
    cap = arb(max(value for value,_ in classes))/(9*SCALE)
    return cap.upper(),classes


@lru_cache(maxsize=256)
def right_data(rate):
    kernel = directed_rectangular_grid(BINS,rate,precision=PRECISION).kernel_joint
    return bounded_kernel(kernel)


@lru_cache(maxsize=256)
def left_data(rate):
    return simplex_values(rate)[0].lower()


def band_bound(left,right):
    cap,classes = right_data(right)
    floor = left_data(left)
    if not cap < floor:
        return None
    return {"band":[str(left),str(right)],
            "vertex_upper_numerators":[value for value,_ in classes],
            "maximizing_panel_masks":[list(argmax) for _,argmax in classes],
            "denominator":9*SCALE,
            "panel_stability_upper":str(cap.upper()),
            "simplex_stability_lower":str(floor),
            "strict_margin_lower":str((floor-cap).lower())}


def finite_cover(left,right,depth):
    result = band_bound(left,right)
    if result is not None:
        return [result]
    if depth == 0:
        raise ValueError(f"No directed comparison on [{left},{right}]")
    middle = (left+right)/2
    return [*finite_cover(left,middle,depth-1),*finite_cover(middle,right,depth-1)]


def prove():
    with ctx.workprec(PRECISION):
        lower,upper = Fraction(29,500),Fraction(997,1000)
        grid = directed_rectangular_grid(BINS,precision=PRECISION)
        linear = grid.features[:,1:3]/CELLS
        head,head_classes = bounded_kernel(linear@linear.T)
        simplex_head = 9/(8*arb.pi())
        norm_cap = arb(23)/24
        # The degree-one slope and the nonnegative higher weights bound the
        # panel energy starting at the common degree-zero mass 1/3.
        slope_tail = norm_cap-arb(1)/3-head
        if not slope_tail>0 or not head+arb(lower.numerator)/lower.denominator*slope_tail<simplex_head:
            raise ValueError("The first-degree comparison does not reach the cover")
        if not norm_cap < left_data(upper):
            raise ValueError("The total norm comparison does not reach the cover")
        highlights = [band_bound(left,right) for left,right in BANDS]
        if None in highlights:
            raise ValueError("A requested band does not certify redundancy")
        cases = finite_cover(lower,upper,12)
        return dict(assurance="directed Arb coefficients and integer enumeration",
                    zero_neighbor=str(lower), first_degree_upper=str(head),
                    first_degree_vertex_upper_numerators=[u for u,_ in head_classes],
                    one_neighbor=str(upper), one_neighbor_simplex_lower=str(left_data(upper)),
                    norm_upper="23/24", highlights=highlights,cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--output",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    record = prove()
    output = json.dumps(record,indent=2)+"\n"
    if args.output is not None:
        args.output.write_text(output)
    if args.verify is not None:
        if record!=json.loads(args.verify.read_text()):
            raise ValueError("The directed cover does not reproduce the receipt")
    print(f"Verified strict panel gap for all 0<rho<1, with {len(record['cases'])} compact intervals")


if __name__=="__main__":
    main()
