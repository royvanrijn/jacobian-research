'''Directed .920 radial curvature for a perimeter-variance price.'''
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, arb_mat, ctx
from check_three_cell_d900_joint_moment_0920 import R, N, directions
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_sharp_angular_diagonal import sharp_gram, sharp_rows


def uniform_perimeter_ceiling():
    '''An all-maximizer ceiling from its agreement value and Parseval.'''
    ctx.prec = 160
    r0=enclose(Q(".80"))
    limit=arb(2)/(3*arb(1).exp()*r0*(-r0.log()))
    pi = arb.pi()
    inv_e = (-arb(1)).exp()
    for j in range(120):
        left = enclose(Q(800+j,1000))
        right = enclose(Q(801+j,1000))
        # a=(S(T)-1/3)/(2/3), as a lower bound at every rate in the slab.
        a = (arb(9)/(8*pi*pi)) * ((-left).acos()**2-(left/2).acos()**2)
        assert a>inv_e
        directional = (-arb(2)*a*a.log()/(3*right*(-right.log()))).upper()
        limit = max(limit.upper(),directional)
    assert limit.sqrt()<enclose(Q("1.44"))
    return limit.sqrt()


def replay(lam, padding):
    assert lam >= 0
    ctx.prec = 850
    directory = Path(__file__).resolve().parent
    law = json.loads((directory / "three_cell_d900_width_graph_obstruction_0920.json").read_text())
    e = tuple(map(Q, law["edges"]))
    assert all(x>y for x,y in zip(e,e[1:]))
    radii = [(-2*enclose(a).log()).sqrt() for a in e[:-1]]
    ur = [r*r/2 for r in radii]
    weights = []
    for j in range(len(radii)-1):
        a,b = radii[j:j+2]
        if a >= enclose(Q(1,5)) and b <= arb(3):
            lower = min((a*enclose(e[j])).lower(),(b*enclose(e[j+1])).lower())
            denominator = 2**40
            coeff = Q(int((2*lower*denominator).floor().unique_fmpz()),denominator)
            assert coeff>0 and enclose(coeff)<=2*lower
            weights.append((j,coeff))
    assert len(weights)==53
    record = json.loads((directory / "three_cell_d900_single_price_obstruction_0920.json").read_text())
    row = next(item for item in record["alternative_rows"] if Q(item["c"])==Q(".92"))
    raw = [list(map(Q,a)) for a in row["theta"]]
    repair = ((Q(".02004")+padding,Q("-.02422")),
              (Q("-.02422"),Q(".06967")+padding))
    theta = tuple(tuple(a+b for a,b in zip(u,v))for u,v in zip(raw,repair))
    T = arb_mat([[enclose(q)for q in row]for row in theta])
    positive_pivots(T)
    lower_rows = []
    rel = arb(1)
    for left,right,d,near in sharp_rows(R,True):
        start = enclose(left)
        end = enclose(right) if right is not None else None
        candidates = [
            enclose(lam*w/(e[j]-e[j+1]))
            for j,w in weights if
            not (ur[j+1]<=start or (end is not None and end<=ur[j]))
        ]
        subtract = max((x.upper() for x in candidates),default=arb(0))
        assert not near or subtract==0
        value = (enclose(Q(".92"))*d-subtract).lower()
        assert value>0,(left,right,value)
        rel = min(rel,(value/d).lower())
        lower_rows.append((left,right,value,near))
    G,tail=sharp_gram(lower_rows,R,N)
    B=arb_mat([[enclose(col[j]/R**(j+1))for col in directions()]for j in range(N)])
    unit=arb_mat([[int(i==j)for j in range(N)]for i in range(N)])
    cap=Q(int((tail*10**10).ceil().upper().unique_fmpz())+1,10**10)
    assert 0 < cap < 1
    pivot=positive_pivots(enclose(1-cap)*G.inv()-unit+B*T*B.transpose())
    print("r",R,"lambda",lam,"retained geometric panels",len(weights),"minimum effective row ratio",float(rel))
    print("theta",theta, "radial tail <=",cap,"inverse-Gram minimum pivot",float(pivot))
    return weights,theta,cap


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lam",type=Q,default=Q(".0015"))
    parser.add_argument("--padding",type=Q,default=Q(".02"))
    args=parser.parse_args()
    print("uniform actual-maximizer perimeter ceiling through .920:", uniform_perimeter_ceiling())
    replay(args.lam,args.padding)
