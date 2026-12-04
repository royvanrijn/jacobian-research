"""Replay the affine continuous centroid cut bank for the two-annulus grid."""

from argparse import ArgumentParser
import json
from pathlib import Path

from flint import arb, ctx

from check_three_cell_continuous_conditional_gauge import (
    WITNESS, affine_row, load_witness, panel_moments,
)

ctx.prec=128
DEN=10**12
ANGLE_COUNT=61
SECTORS=12

def orbit_key(k):
    C,i=divmod(k,3)
    r,j=divmod(C,SECTORS)
    n=SECTORS//3
    return min([3*(r*SECTORS+(j+h*n)%SECTORS)+(i+h)%3 for h in range(3)]
              +[3*(r*SECTORS+(n-1-j+h*n)%SECTORS)+(-i+h)%3 for h in range(3)])

def direction(ell):
    x=arb.pi()*ell/ANGLE_COUNT
    return x.cos(),x.sin()

def make_coefficients(angle_index, parameters):
    v = direction(angle_index)
    moments = list(panel_moments(v, arb(12)))
    params = [(arb(x)/10000, arb(y)/10000) for x, y in parameters]
    leading, array = affine_row(v, moments, params)
    m = arb(3).sqrt()/(2*(2*arb.pi()).sqrt())
    leading += m*(12+arb(1)/12)*(-arb(72)).exp()
    return leading, array


def verify(witness,bank):
    assert bank["panels"]==24 and bank["denominator"]==DEN
    assert bank["angle_count"]==ANGLE_COUNT and bank["physical_radius"]==12
    assert len(bank["rows"])==6
    keys=set()
    for row in bank["rows"]:
        k=row["target_index"]
        assert 0<=k<3*bank["panels"]
        assert 0<=row["angle_index"]<ANGLE_COUNT
        lead, coeff = make_coefficients(row["angle_index"],row["tangents"])
        exact=[lead,*[c for p in coeff for c in p]]
        proposed=row["coefficients"]
        assert len(proposed)==len(exact)==73
        assert all(x < arb(y)/DEN for x,y in zip(exact,proposed,strict=True))
        assert orbit_key(k) not in keys
        keys.add(orbit_key(k))
        inputs=[witness["q"][k],*witness["U"][k,:].tolist()]
        assert min(inputs)>-1e-11
        value=sum(arb(c)/DEN*arb(float(m)) for c,m in zip(proposed,inputs,strict=True))
        assert value < -arb(5)/1000
        print("target",k,"direction",row["angle_index"],"safe-cut value",value)

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--witness", type=Path, default=WITNESS)
    parser.add_argument("--bank", type=Path, default=Path(__file__).with_name(
        "three_cell_continuous_conditional_bank.json"))
    args = parser.parse_args()
    verify(load_witness(args.witness), json.loads(args.bank.read_text()))


if __name__ == "__main__":
    main()
