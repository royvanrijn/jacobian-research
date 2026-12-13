"""Replay the two centered LP covers and midpoint bounds in MM1-MM4.

Run in the repository .venv without -O. With --generate use the PRJ
proposal routine and replace the receipt only after both covers verify.
"""
import argparse
from fractions import Fraction as f
import json
from pathlib import Path

from flint import arb
import check_three_cell_priced_junction_rank as prj

RECEIPT = Path(__file__).with_name("three_cell_mixing_multiplicity.json")


def scalar():
    one, p = arb(1), prj.phi0
    M = arb(".0602")
    # Use the same price bounds as PRJ, dropping its target padding.
    cuts = [8990, 9005, 9020, 9040, 9060, 9080, 9110, 9140, 9190,
            9240, 9290, 9350, 9420, 9500, 9600, 9720, 9860, 10000]
    for a, b in zip(cuts, cuts[1:]):
        _, floor, span = prj.parameters(f(a, 10000), f(b, 10000))
        assert floor-f(1, 2500) < f(5, 100)
        assert span-f(1, 1250) < f(86, 1000)
    assert (one/3)**(8*one/5) > prj.cdf(-one)
    assert prj.cdf(-3*one) > one/3000
    # Tail on the complement of B_4, and the bathtub bound for one center.
    tail = (-16*one).exp()
    assert 1-(-M).exp()+tail < arb(".0588")
    assert 2*arb("1.2")*(-40*one/3).exp() < arb(".0003")
    assert M+tail < arb(".0605")
    # Bad direction and one large transverse moment.
    m = p-(3*one/2)**(3*one/2)*(p-arb(".33"))
    diff = 2*m-2*(p*(-one/2).exp()-prj.cdf(-one))
    assert m > arb(".272") and diff > arb(".377")
    assert 1+one/10+one/3-diff < arb("1.06")
    assert 4*p/arb.pi()+2*one/3000 < arb(".51")
    assert 2*p*(-one/2).exp()+arb(6).sqrt()/2 < arb("1.72")
    radius = arb(".30")
    weight = (-(radius**2)).exp()
    bill = M*weight+tail
    for j in range(1000):
        a, b = radius*j/1000, radius*(j+1)/1000
        bill += ((-a**2).exp()-weight)*(b**2-a**2)/2*(
            arb("1.06")+arb(".51")*b+arb("1.72")*b**2)
    assert bill < arb(".0575")
    print("MM1 upper charge", bill.upper())


def covers(generate=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    scalar()
    data = [{}, {}] if generate else json.loads(RECEIPT.read_text())
    assert len(data) == 2
    params, rows = prj.parameters, prj.base_rows

    def restricted(*args):
        yield from rows(*args)
        yield {prj.y[0]: prj.one}, arb(".33")

    # Reuse the PRJ checker with J=3, exact masses in the price box,
    # no predictor shift and the two indicated lower bounds on sum q_i.
    try:
        for i, threshold in enumerate((8824, 8850)):
            prj.parameters = lambda a, b: (f(threshold, 10000),
                                            f(5, 100), f(86, 1000))
            prj.base_rows = rows if i else restricted
            prj.check(f(1), f(1), data[i], generate)
    finally:
        prj.parameters, prj.base_rows = params, rows
    if generate:
        RECEIPT.write_text(json.dumps(data, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    covers(parser.parse_args().generate)
