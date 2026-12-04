"""Directed two-probe angular comparison on a four-coordinate box at 9/10."""

import json
import lzma
from fractions import Fraction as Q
from pathlib import Path

from flint import arb_mat, ctx

from check_three_cell_radial_angular_price_band import energy
from check_three_cell_radial_angular_price_secants import certify_price, SCALE
from check_three_cell_radial_angular_prices import enclose, positive_pivots
from check_three_cell_radial_angular_probe_transition import probe_vector
from check_three_cell_sharp_angular_diagonal import WITNESSES, sharp_gram, sharp_rows


RECEIPT = Path(__file__).with_name("three_cell_radial_angular_d900_two_probe.json.xz")


def main():
    with lzma.open(RECEIPT, "rt") as source:
        data = json.load(source)
    rate = Q(data["rate"])
    assert rate == Q(9,10)
    ctx.prec = 384
    inputs = json.loads(WITNESSES.read_text())
    first, = [row["direction"] for row in inputs["point_rank_one"] if Q(row["rate"]) == rate]
    directions = tuple(map(tuple,(first,inputs["point_rank_two"]["second_direction"])))
    assert all(len(d) == 48 for d in directions)
    tau = tuple(map(Q,data["tau"]))
    assert len(tau) == 2 and min(tau) > 0
    schedule = tuple(tuple(map(Q,row)) for row in data["rows"])
    assert schedule[0][0] == 0
    assert all(a < b for (a,_),(b,_) in zip(schedule,schedule[1:]))
    sharp = sharp_rows(rate,fine=True)
    _, tail = sharp_gram(sharp,rate,48)
    cap = Q(data["tail"])
    assert tail < enclose(cap)
    assert all(cap < c < 1 for _,c in schedule)
    weighted = []
    for lo,hi,value,near in sharp:
        for i,(start,c) in enumerate(schedule):
            next_start = schedule[i+1][0] if i+1 < len(schedule) else None
            left = max(lo,start)
            stops = [stop for stop in (hi,next_start) if stop is not None]
            right = min(stops) if stops else None
            if right is None or left < right:
                weighted.append((left,right,value*enclose(c-cap),near))
    gram, _ = sharp_gram(weighted,rate,48)
    precision = arb_mat([[int(i == j) for j in range(48)] for i in range(48)])
    for t,direction in zip(tau,directions,strict=True):
        probe = probe_vector(direction,48,rate,rate)
        precision -= enclose(t)*probe*probe.transpose()
    positive_pivots(precision)
    pivot = positive_pivots(precision.inv()-gram)
    edges = tuple(map(Q,data["edges"]))
    price = data["price"]
    _, upper = certify_price((rate,rate,edges,0,price,schedule,Q(1),True,True,
                              (rate,directions),tuple(data["resolution"])))

    halfwidth, reserve = Q(data["halfwidth"]), Q(data["reserve"])
    assert halfwidth == Q(".01011") and reserve == Q(".000003")
    center = tuple(tuple(map(Q,row)) for row in data["center"])
    assert center == ((Q("29598001/125000000"), Q("165768159/1000000000")),
                      (Q("101775203/1000000000"), Q("94776117/1000000000")))
    for (x,y),(a,b,c),t in zip(center,price["eta"],tau,strict=True):
        upper += max(t*energy((u,v))+Q(a-b,SCALE)*u+Q(b-c,SCALE)*v
                     for u in (x-halfwidth,x+halfwidth) for v in (y-halfwidth,y+halfwidth))
    assert upper < -reserve, upper
    print("rank-two .900 box", center, "halfwidth", halfwidth,
          "margin", float(-upper), "radial pivot", float(pivot), flush=True)


if __name__ == "__main__":
    main()
