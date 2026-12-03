"""Replay complete lower-band trees using shared-head joint interface flux."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from unittest.mock import patch

from flint import arb
import numpy as np

import check_three_cell_signed_contact_centroid_lp as lp
import check_three_cell_signed_contact_directional_head as direction
import check_three_cell_signed_contact_lower_gap_frontier as lower
import check_three_cell_signed_contact_lower_gap_refinement as refinement
import check_three_cell_signed_contact_schur_flux as schur
from check_three_cell_signed_contact_band import simplex_values
from check_three_cell_signed_contact_coupled import (
    Affine, UNIT, arbq, constant, dual_affine,
)


BAND = Fraction(1731, 2500), Fraction(7, 10)
RECEIPT = Path(__file__).with_name(
    "three_cell_signed_contact_joint_flux_verification.json.xz"
)
INPUTS = (lower.RECEIPT, refinement.RECEIPT, schur.RECEIPT)


@lru_cache(maxsize=1)
def edge_constants():
    left, right = BAND
    _, slope, _ = simplex_values(right)
    budget = (arbq(right)*slope).upper()
    density = (-((arb(1)/3).erfinv()**2)).exp()/(2*arb.pi()).sqrt()
    perimeter = 3/(2*(2*arb.pi()).sqrt())
    gradient = (arbq(right)*(2/arb.pi()).sqrt()/(1-arbq(right)**2).sqrt()).upper()
    reciprocal = (1/(2*arbq(left))).upper()
    length = (reciprocal*budget).sqrt().upper()
    return budget, density.lower(), perimeter.lower(), gradient, reciprocal, length


@lru_cache(maxsize=1)
def secant_constants():
    left, right = BAND
    budget, density, _, gradient, _, _ = edge_constants()
    edge = (density**2/budget).lower()
    isotropic = max((3*edge/2).lower(), (density/gradient).lower())
    factor1 = arbq(min(left*(1-left), right*(1-right)))
    factor2 = arbq(min(left**2*(1-left), right**2*(1-right)))
    relative = ((1/isotropic-arbq(left))/factor1).upper()
    ambient = ((1/isotropic-arbq(left))/factor2).upper()
    rank = ((1/(2*edge)-arbq(left))/factor2).upper()
    coefficient = (isotropic*(1-arbq(right))).lower()
    intercept = (1/arbq(left)).upper()
    stability = (simplex_values(left)[0]-arb(1)/3).lower()
    return relative, ambient, rank, coefficient, intercept, stability


def old_flux_constants():
    return secant_constants()[1:3]


def positive_matrix(problem, matrix):
    a, b, d = matrix[0,0], matrix[0,1], matrix[1,1]
    problem.soc(a+d, a-d, b*2)


def matrix_product(left, right):
    return np.array([
        [sum((value*coefficient for value, coefficient in zip(row, column, strict=True)), constant(0))
         for column in right.T]
        for row in left
    ], dtype=object)


def gram(lift, matrix):
    return np.array([
        [sum((lift.product(x,y) for x,y in zip(left,right,strict=True)),constant(0))
         for right in matrix.T]
        for left in matrix.T
    ], dtype=object)


def add_edge_rows(problem, uppers):
    budget, density, perimeter, gradient, weight_bound, length_bound = edge_constants()
    lengths, reciprocal, derivative = (problem.new(3) for _ in range(3))
    problem.positive(*lengths, *reciprocal, *derivative)
    problem.positive(*(constant(length_bound)-x for x in lengths),
                     *(constant(weight_bound)-x for x in reciprocal),
                     *(constant(budget)-x for x in derivative))
    problem.positive(sum(lengths)-constant(perimeter), constant(budget)-sum(derivative))
    for length, weight, energy in zip(lengths,reciprocal,derivative,strict=True):
        problem.positive(sum(lengths)-length-constant(density),
                         length*gradient-energy, weight*gradient-length)
        problem.energy((length,), weight, energy)
    w0,w1,w2 = reciprocal
    off = (w1-w0)*(arb(3).sqrt()/2)
    flux = np.array([
        [(w0+w1)*Fraction(3,2), off],
        [off, (w0+w1)*Fraction(1,2)+w2*2],
    ],dtype=object)
    for matrix in uppers:
        positive_matrix(problem,np.array(
            [[matrix[i,j]-flux[i,j] for j in range(2)] for i in range(2)],dtype=object))
    bounds = [length_bound]*3+[weight_bound]*3+[budget]*3
    return sum(derivative), [(arb(0),upper) for upper in bounds]


def add_tail_rows(problem,lift,head,bounds):
    left,right = BAND
    budget,*_ = edge_constants()
    qmax,_,_,coefficient,intercept,stability = secant_constants()
    center = tuple((lo+hi)/2 for lo,hi in bounds[:3])
    a0,b0,d0 = center
    determinant = a0*d0-b0*b0
    if not (a0>0 and determinant>0):
        raise ValueError("A joint tail proof requires an invertible centroid midpoint")
    inverse = np.array([[d0,-b0],[-b0,a0]],dtype=object)/determinant
    inv_scaled = np.array([
        [arbq(value)*(arb(2)/3).sqrt() for value in row] for row in inverse
    ],dtype=object)
    ctr = np.array([[a0,b0],[b0,d0]],dtype=object)
    a,b,d = (x-constant(c) for x,c in zip(head[:3],center,strict=True))
    deviation = matrix_product(np.array([[a,b],[b,d]],dtype=object),inverse)
    discrepancy = gram(lift,deviation)
    sqrt_two = arb(2).sqrt()
    coefficients = head[3:6], head[6:9], -head[3:6]-head[6:9]
    second = np.vstack([
        np.array([[a*sqrt_two,b],[b,d*sqrt_two]],dtype=object)
        for a,b,d in coefficients
    ])
    quadratic = gram(lift,matrix_product(second,inv_scaled))

    h0,h1,h2 = problem.new(3)
    tail = np.array([[h0,h1],[h1,h2]],dtype=object)
    positive_matrix(problem,tail)
    matrix = (ctr@ctr)*Fraction(3,2)
    trace = h0*matrix[0,0]+h1*(matrix[0,1]*2)+h2*matrix[1,1]
    weight1,weight2 = head[12],sum(head[9:12])
    problem.positive(
        trace-(constant(stability)-weight1*right-weight2*(right*right))*Fraction(3,right),
        constant(budget/arbq(left))-trace-weight1-weight2*(2*left),
    )
    shifted = np.array([
        [deviation[i,j]+constant(int(i==j)) for j in range(2)] for i in range(2)
    ],dtype=object)
    envelope = gram(lift,shifted)
    positive_matrix(problem,np.array([
        [envelope[i,j]*qmax-tail[i,j] for j in range(2)] for i in range(2)
    ],dtype=object))
    tail_bound = ((budget/arbq(left)).upper()*sum(
        value*value for value in inv_scaled.ravel())).upper()
    positive_matrix(problem,np.array([
        [constant(tail_bound*int(i==j))-tail[i,j] for j in range(2)] for i in range(2)
    ],dtype=object))

    uppers = []
    for epsilon in (Fraction(1,16),Fraction(1,8),Fraction(1,4)):
        uppers.append(np.array([[
            constant(intercept*int(i==j))-
            ((quadratic[i,j]*left+tail[i,j])*(1/(1+epsilon))
             -discrepancy[i,j]*(qmax/arbq(epsilon)))*coefficient
            for j in range(2)] for i in range(2)],dtype=object))
    total,edge_bounds = add_edge_rows(problem,uppers)
    problem.positive(
        total-weight1*left-weight2*(2*left*left),
        total-constant(3*stability)+weight1*(2*right)+weight2*(right*right),
        trace-total*(1/right)+weight1+weight2*(2*right),
    )
    return [(-tail_bound,tail_bound)]*3+edge_bounds


def assemble(box,mode):
    with patch.object(schur,"flux_constants",old_flux_constants):
        problem,lift,bounds = schur.model(box)
    caps = list(bounds)+[(Fraction(-1),Fraction(1))]*(problem.variables-len(bounds))
    if mode=="tail":
        head = np.array([Affine({i:arb(1)}) for i in range(len(bounds))],dtype=object)
        caps.extend(add_tail_rows(problem,lift,head,bounds))
    return problem,lift,caps


def verify_cone(box,mode,witness):
    problem,lift,bounds = assemble(box,mode)
    direction.add_directions(lift,witness["directions"])
    cap,defects = dual_affine(problem,witness["ray"])
    for defect,(lo,hi) in zip(defects,bounds,strict=True):
        cap += max((defect*arbq(lo)).upper(),(defect*arbq(hi)).upper())
    cap = (cap/UNIT).upper()
    if not cap<0:
        raise ValueError("The exact conic ray does not separate")
    return cap


def proof_inputs():
    return {path.name:lp.exact.digest(path) for path in INPUTS}


def original_boxes():
    source = lp.load(lower.RECEIPT)
    _,boxes = lower.setup(source)
    overlay = lp.load(refinement.RECEIPT)["bands"][0]
    if tuple(map(Fraction,overlay["interval"]))!=BAND:
        raise ValueError("The retained prefix does not match the joint proof band")
    omitted = source["overlays"].keys() | overlay["trees"].keys()
    omitted |= lp.load(schur.RECEIPT)["witnesses"].keys()
    refinement.set_band(BAND,overlay["supports"])
    return {path:box for path,box in boxes.items() if path not in omitted}


def replay(box,proof,counts,margins):
    (action,value), = proof.items()
    if action in ("cheap","joint"):
        lp.replay(box,proof,counts)
        return
    reason,contracted = lp.cheap(box)
    if reason is not None:
        raise ValueError("Expected an open box before a directed cone or split")
    if action in ("old","tail"):
        margins.append(verify_cone(box,action,value))
        counts[action]+=1
    elif action=="split":
        axis,*children = value
        if type(axis) is not int or not 0<=axis<len(box):
            raise ValueError("Invalid partition axis")
        for child,witness in zip(lp.children(contracted,axis),children,strict=True):
            replay(child,witness,counts,margins)
    else:
        raise ValueError("Unexpected joint proof terminal")


def validate(record):
    if (tuple(map(Fraction,record["interval"]))!=BAND or record["inputs"]!=proof_inputs()):
        raise ValueError("Unexpected band or input digest")
    boxes = original_boxes()
    trees = record["trees"]
    if not trees or not trees.keys()<=boxes.keys():
        raise ValueError("Each tree must cover a distinct open representative")
    counts,margins = Counter(),[]
    for path,tree in trees.items():
        replay(boxes[path],tree,counts,margins)
    return {
        "interval":record["interval"],
        "previously_open":len(boxes),
        "closed_representatives":len(trees),
        "terminals":dict(counts),
        "largest_dual_upper":str(max(margins)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", nargs="?", const=RECEIPT, type=Path, required=True)
    args = parser.parse_args()
    print(validate(lp.load(args.verify)))


if __name__=="__main__":
    main()
