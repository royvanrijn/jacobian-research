"""Directed replay of the central head of the .920 comparison."""

import argparse
from fractions import Fraction as Q
import json
import lzma
from pathlib import Path

from check_three_cell_d900_angular_variance_0920 import replay_price
from check_three_cell_d900_central_shared_caps_0920 import E, gram_lower, mat, verify
from check_three_cell_d900_joint_moment_0920 import directions
from check_three_cell_d900_positive_ray_high_0920 import inverse
from check_three_cell_d900_two_phase_west_head_0920 import JointSupport, parse
from check_three_cell_radial_angular_prices import enclose


ROOT = Path(__file__).resolve().parent


def frozen(name):
    with lzma.open(ROOT/("three_cell_d900_"+name+"_0920.json.xz"),"rt") as source:
        return json.load(source)


def head_scope(location):
    def row(j,s,k):
        return tuple(s*a for a in E[j]), Q(k)
    # This order is part of the saved dual witnesses.
    common=(row(0,1,".201"),row(0,-1,"-.172"),row(1,1,".196"),row(1,-1,"-.166"),
            row(2,-1,"0"),row(3,1,".255"))
    if location in ("center","east"):
        xlo,xhi={"center":("-.105",".14"),"east":("-.14",".28")}[location]
        return common+(row(2,-1,xlo),row(2,1,xhi),
                       row(3,-1,"-.08"),row(3,1,".23"),row(6,-1,".53"))
    diagonal=tuple(a-Q(".65")*b for a,b in zip(E[2],E[3],strict=True))
    other=(diagonal,Q(".196"))
    west=row(2,-1,"-.019")
    if location=="low-residual":
        angle=tuple(-a-Q(".64")*b for a,b in zip(E[2],E[3],strict=True))
        return common+(west,row(3,1,".08"),(angle,Q("-.078")),other)
    if location=="top-residual":
        angle=tuple(-a+Q("1.2")*b for a,b in zip(E[2],E[3],strict=True))
        return common+(west,row(3,-1,"-.23"),row(3,1,".254"),
                       (angle,-Q(".065")+Q("1.2")*Q(".23")),other)
    if location=="west-residual":
        return common+(west,row(2,1,".105"),row(3,-1,"-.08"),row(3,1,".23"),other)
    assert location=="east-residual"
    return common+(row(2,-1,"-.28"),row(3,-1,"-.08"),row(3,1,".23"),other)


def added_prices():
    origin=frozen("central_recentered_price")
    bridges=frozen("central_price_bridges")["new_prices"]
    sides=frozen("central_phase_price")
    return (tuple((k,origin[k]["price"])for k in ("original","refined"))
            +tuple((k,bridges[k]["price"])for k in ("middle-spine","mid-east","low-east"))
            +tuple((k,sides[k]["price"])for k in ("cap","broad"))
            +(("midwest",frozen("central_middle_west")["price"]),))


def audit_supports(receipt):
    from flint import ctx

    T=tuple(map(parse,receipt["T"]))
    mass=tuple(map(parse,receipt["M"]))
    ctx.prec=300
    support=JointSupport(receipt["width"],receipt["radial"],186,mass)
    for plane in receipt["planes"]:
        direction=parse(plane["original"])
        assert direction==mat(parse(plane["z"]),T)
        assert len(plane["xi"])==3
        assert support.upper(direction,parse(plane["xi"]))<enclose(Q(plane["hi"]))
    print("replayed inherited Gaussian support planes",len(receipt["planes"]),flush=True)


def verify_shared_head_fraction(receipt,price):
    rate=Q(price["rate"])
    coefficients=directions()
    gram=tuple(tuple(sum(a*b/rate**(2*n)
                         for n,(a,b) in enumerate(zip(u,v,strict=True),1))
                     for v in coefficients)for u in coefficients)
    theta=tuple(map(parse,price["theta"]))
    remainder=tuple(tuple(Q(2,3)*a-b for a,b in zip(u,v,strict=True))
                    for u,v in zip(inverse(gram),theta,strict=True))
    a,b=remainder[0]
    c,d=remainder[1]
    assert b==c and a>0 and a*d>b*c
    alpha=Q(price["alpha"])
    for lo,hi in receipt["M"]:
        assert alpha*Q(hi)<Q(2,3)*Q(lo)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    cases=("center","east","low-residual","top-residual","west-residual","east-residual")
    parser.add_argument("--case",choices=cases)
    parser.add_argument("--audit-bank",action="store_true")
    parser.add_argument("--audit-intercepts",action="store_true")
    args=parser.parse_args()
    inherited=frozen("central_shared_caps")
    exact_bank,gram=inherited["bank"],inherited["gram"]
    packet=frozen("central_head_cover")
    trees,half_blends=packet["cases"],packet["west_half_blends"]
    assert set(trees)==set(cases)
    extra=added_prices()
    west=json.loads((ROOT/"three_cell_d900_two_phase_west_price_0920.json").read_text())
    verify_shared_head_fraction(exact_bank,west)
    if args.audit_bank or args.audit_intercepts:
        first={name:json.loads((ROOT/f"three_cell_d900_two_phase_{name}_price_0920.json").read_text())
               for name in ("west","top","apex")}
    if args.audit_bank:
        audit_supports(exact_bank)
        for a,b,c in gram:
            assert gram_lower(first[a],first[b])>=Q(c)
        bank_prices=dict(tuple(first.items())+extra)
        for a,b,c in half_blends:
            assert gram_lower(bank_prices[a],bank_prices[b])>=Q(c)
    if args.audit_intercepts:
        for name,price in tuple(first.items())+extra:
            replay_price(price)
            print("replayed intercept",name,flush=True)
    for name in (cases if args.case is None else (args.case,)):
        verify(name,trees[name],exact_bank,gram,physical_scope=head_scope(name),additional=extra,
               half_grams=half_blends if name=="west-residual" else ())


if __name__=="__main__":
    main()
