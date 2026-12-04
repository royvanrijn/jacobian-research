"""Verify the common angular and radial comparison with one neutral width."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

from flint import arb, fmpq as Q

from check_three_cell_equal_pair_phase_width_cube import PI, verify_phase_mixtures

WIDTH = Q(17,100)
GAMMA = Q(4,125)
LO, HI = Q(8985,10000), Q(9028,10000)


def verify_first_mode(width, gamma):
    panels = 96
    bounds = []
    step = 2*width/panels
    constant = (PI/3).sin()
    for j in range(panels):
        value = arb(-width+(j+Q(1,2))*step,step/2)
        bounds.append(((PI*(arb(1)/3+value)).sin(),
                       (PI*(arb(1)/3-value)).sin(),constant))
    denom_max = arb(0)
    for i, a in enumerate(bounds):
        for b in bounds[:i+1]:
            denominators = []
            for side_a,side_b in ((a,b),(b,a)):
                ratio = [y/x for x,y in zip(side_a,side_b,strict=True)]
                charges = [((ratio[j]-ratio[(j+1)%3])*(ratio[j]-ratio[(j+2)%3])
                            /ratio[j]).upper() for j in range(3)]
                extra = max(arb(0), *charges)
                denominators.append((sum(ratio)+extra).upper())
            denom_max = max(denom_max,min(denominators))
    chord = (PI*width).sin()/(2*arb(width))
    mode_lower = (2*constant**2*chord**2/(PI**2*denom_max)).lower()
    assert mode_lower > 2*gamma
    print("Pairwise first angular deficit coefficient", mode_lower,flush=True)


def mixtures(width, pieces):
    a0 = 2*PI/3
    spread = 2*PI*width
    assert spread < PI/2
    error = spread**2/(8*pieces**2)
    positive = [[max(arb(-99)/100,((a0+sign*spread*j/pieces).cos()+error).upper())
                 for j in range(pieces+1)] for sign in (-1,1)]
    negative = [(spread*j/pieces).cos() for j in range(pieces+1)]
    weights = [Q(0) for _ in range(pieces+1)]
    n = []
    for j in range(pieces):
        t = Q(j,pieces)
        h = Q(1,pieces)
        left = h*(1-t-h/3)
        right = h*(1-t-2*h/3)
        weights[j] += left
        weights[j+1] += right
        n.append((left+right,(left*negative[j]+right*negative[j+1])/(left+right)))
    p = [(w/2,c) for side in positive for w,c in zip(weights,side,strict=True)]
    return n,p


def check_slab(job):
    lo, hi, panels, pieces = job
    print("Rate slab",lo,hi,flush=True)
    inputs = mixtures(WIDTH,pieces)
    verify_phase_mixtures(arb(Q(lo)),arb(Q(hi)),panels,44,*inputs,GAMMA,measure_cap=3)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--low")
    parser.add_argument("--high")
    parser.add_argument("--pieces",type=int,default=12)
    parser.add_argument("--panels",type=int,default=2000)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    verify_first_mode(WIDTH,GAMMA)
    if args.low is not None and args.high is not None:
        check_slab((args.low,args.high,args.panels,args.pieces))
        return
    assert args.low is None and args.high is None and args.workers>0
    slabs = 22
    jobs = [(str(LO+j*(HI-LO)/slabs),str(LO+(j+1)*(HI-LO)/slabs),
             args.panels,args.pieces) for j in range(slabs)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(check_slab,jobs))
    print("Complete one-neutral width band", LO,HI,flush=True)


if __name__=="__main__":
    main()
