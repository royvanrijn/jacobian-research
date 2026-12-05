"""Replay the same-profile .892-.920 join using frozen directed endpoint bounds."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import lzma
from pathlib import Path

R0, R1 = Q(".892"), Q(".920")
LEFT_MARGIN, RIGHT_MARGIN = Q(".00278"), Q(".00022")
FIRST = tuple((Q(x), Q(y)-Q(x), -Q(y)) for x,y in (
    (".27280625", ".205665625"),
    (".28241875", ".2123"),
    (".2761234375", ".2123"),
))
LEFT_RAW = 13
LEFT_SHA = "982f819e65c220e8bd27a52711ee92bae4679b7400d13baf2bcf62224f58e6c2"
LEFT_INTERCEPT = Q(
    "1523336729237956065510145760372190139469897431244949773647666068979334541871163812253211400561487597720159/"
    "18347988927920572092886567162416695526372519913346248989900710715095383008707878464560148424881005492436992"
)
SCALE = 2**24


def left_endpoint(path, replay):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == LEFT_SHA
    with lzma.open(path, "rt") as source:
        packet = json.load(source)
    raw = packet["raw"][LEFT_RAW]
    assert Q(raw["tau"]) == Q("33/50")
    assert raw["price"]["eta"] == [-6398827, 2002324, 4396503]
    if replay:
        from check_three_cell_d900_exterior_0890 import evaluate
        assert evaluate((R0, raw)) <= LEFT_INTERCEPT
    eta = tuple(Q(p,SCALE) for p in raw["price"]["eta"])
    tau = Q(raw["tau"])
    at = [LEFT_INTERCEPT + tau*sum(x*x for x in b)
          + sum(a*x for a,x in zip(eta,b,strict=True)) for b in FIRST]
    assert max(at) < -LEFT_MARGIN
    print("canonical .892 packet", LEFT_RAW, "worst vertex", float(max(at)), flush=True)


def right_endpoint(path):
    data = json.loads(path.read_text())
    assert Q(data["rate"]) == R1
    assert tuple(tuple(map(Q,u)) for u in data["first"]) == FIRST
    cx, cy, h = Q(".136922"), Q(".303606"), Q(".006")
    S = tuple((x,y-x,-y) for x in (cx-h,cx+h) for y in (cy-h,cy+h))
    assert tuple(tuple(map(Q,u)) for u in data["second"]) == S
    eta = [[Q(x,SCALE) for x in w] for w in data["price"]["eta"]]
    theta = tuple(tuple(map(Q,q)) for q in data["theta"])
    assert theta[0][1] == theta[1][0]
    assert theta[0][0] > 0 and theta[0][0]*theta[1][1] > theta[0][1]**2
    def vertex(B):
        linear = sum(x*y for a,b in zip(eta,B,strict=True) for x,y in zip(a,b,strict=True))
        moment = sum(theta[i][j]*sum(a*b for a,b in zip(B[i],B[j],strict=True))
                     for i in range(2) for j in range(2))
        return linear + moment
    upper = Q(data["directed_intercept"]) + max(vertex((a,b)) for a in FIRST for b in S)
    assert upper == Q(data["directed_upper"]) and upper < -RIGHT_MARGIN
    print("directed .920 region upper", float(upper), flush=True)


def chord():
    pi_lo, pi_hi = Q("3.14"), Q("22/7")
    d_lo, e_lo = Q(".39"), Q(".88")
    assert 1-R1**2 > d_lo**2 and 1-R1**2/4 > e_lo**2
    assert (R1/2)*(pi_hi/2) < e_lo
    assert 2*(1-R1) == Q(".4")**2
    curvature = 3/(2*pi_lo**2) * (1/d_lo**2 + R1*(pi_hi-Q(".4"))/d_lo**3)
    assert curvature == Q("2832500000/379076971") < Q("7.5")
    E = Q("7.5")*(R1-R0)**2/2
    middle = LEFT_MARGIN + E - RIGHT_MARGIN
    entire_band = LEFT_MARGIN - middle**2/(4*E)
    assert 0 < middle/(2*E) < 1
    assert entire_band == Q("6107/29400000") > Q(".0002")
    print("strict same-profile joint region", (R0,R1), "curvature <=", float(curvature),
          "uniform gain upper", float(-entire_band), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left",type=Path,default=Path(
        "research/plurality-stability/three_cell_d900_exterior_0892.json.xz"))
    parser.add_argument("--right",type=Path,default=Path(__file__).with_name(
        "three_cell_d900_joint_moment_0920.json"))
    parser.add_argument("--full-left",action="store_true")
    args = parser.parse_args()
    left_endpoint(args.left,args.full_left)
    right_endpoint(args.right)
    chord()


if __name__ == "__main__":
    main()
