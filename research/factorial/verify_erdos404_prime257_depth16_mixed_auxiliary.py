#!/usr/bin/env python3
"""Preserve the mixed auxiliary guard using the disjoint terminal menu."""

import argparse
from pathlib import Path
from struct import pack, unpack

p = 257
width = 6*p
modulus = p**21
anchors = {4,9,43,115,143,165,199,211,234}
projection = p**4
word_mask = (1<<32)-1
mask_file = Path(__file__).with_name('erdos404_prime257_depth16_mixed_auxiliary_masks.txt')


def coefficients():
    out = [(1,0)]
    for j in range(1,width):
        value,slope = out[-1]
        out.append((value*(j-width)%modulus,
                    (slope*(j-width)+value)%modulus))
    return out


def sites_in(bits, start, size):
    assert 0 <= bits < 1<<size
    return [start+j for j in range(size) if (bits>>j)&1]


def literal_weights(u):
    out = [1]
    for j in range(1,width):
        out.append(out[-1]*(p**16*u+j-width)%modulus)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('terminal_pre_cancel',type=Path,
                        help='audited terminal mask catalogue for offsets 169–256')
    parser.add_argument('output',type=Path,help='fixed-parameter CUDA shift input')
    parser.add_argument('--parameter',type=int,default=1)
    parser.add_argument('--affine-output',type=Path)
    args = parser.parse_args()
    if args.terminal_pre_cancel.stat().st_size != 16*p**3:
        raise ValueError('invalid terminal mask catalogue length')
    terms = coefficients()
    t_constant,t_slope = terms[5*p]
    assert t_constant%p**5 == t_slope%p**4 == 0
    t_inverse = pow(t_constant//p**5,-1,p**3)
    core_constant,core_slope = terms[3*p]
    assert core_constant%p**3 == core_slope%p**2 == 0
    core_inverse = pow(core_constant//p**3,-1,p**8)
    units = sorted({0,1,2,p,p**2-1,p**5-1,args.parameter})
    boundary_weights = [literal_weights(u) for u in units]
    points = set()
    with args.terminal_pre_cancel.open('rb') as terminal:
        for line in mask_file.read_text().splitlines():
            a_mask = int(line,16)
            a_sites = sites_in(a_mask,0,p)
            assert not anchors.intersection(a_sites)
            a_constant = sum(terms[j][0] for j in a_sites)%modulus
            a_slope = sum(terms[j][1] for j in a_sites)%modulus
            assert a_constant%p**10 == a_slope%p**3 == 0
            label = -a_constant//p**10*t_inverse%p**3
            terminal.seek(label*16)
            left,right = unpack('<QQ',terminal.read(16))
            b_sites = sites_in(left,5*p+169,44)+sites_in(right,5*p+213,44)
            sites = a_sites + b_sites
            assert len(sites) == len(set(sites)) and all(j<width for j in sites)
            tail_constant = sum(terms[j][0] for j in b_sites)%modulus
            tail_slope = sum(terms[j][1] for j in b_sites)%modulus
            assert tail_constant%p**13 == -a_constant%p**13 and tail_slope%p**5 == 0
            constant = (a_constant+tail_constant)%modulus
            slope = (a_slope+tail_slope)%modulus
            assert constant%p**13 == slope%p**3 == 0
            A = constant//p**13*core_inverse%p**8
            B = slope//p**3*core_inverse%p**2
            assert (A,B) not in points
            for u,weights in zip(units,boundary_weights,strict=True):
                assert weights[3*p]//p**3*core_inverse%p**8 == 1
                actual = sum(weights[j] for j in sites)%modulus
                assert actual%p**13 == 0
                assert actual//p**13*core_inverse%p**8 == (A + p**6*u*B)%p**8
            points.add((A,B))
    assert len(points) == len({a%projection for a,_ in points}) == 387
    ordered = sorted(points)
    with args.output.open('wb') as out:
        for A,B in ordered:
            value = (A+p**6*args.parameter*B)%p**8
            high,low = divmod(value,projection)
            out.write(pack('<III',low&word_mask,high&word_mask,(low>>32)|((high>>32)<<1)))
    if args.affine_output:
        with args.affine_output.open('wb') as out:
            for A,B in ordered:
                out.write(pack('<QI', A&((1<<64)-1), (A>>64)|(B<<1)))
    print(f'Evaluated {len(points)} independently checked shifts at u={args.parameter}')


if __name__ == '__main__':
    main()
