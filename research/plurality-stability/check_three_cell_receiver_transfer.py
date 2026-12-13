"""Directed replay of the receiver transfer. Run in the repository .venv.

--generate uses the PRJ proposal routine and replaces the integer
certificate only if the resulting covers pass the same checks.
"""
import argparse
from fractions import Fraction as f
import json
from pathlib import Path

from flint import arb
import check_three_cell_priced_junction_rank as prj

RECEIPT = Path(__file__).with_name("three_cell_receiver_transfer.json")
CUTS = (9020, 9120, 9250, 9350, 9450, 9690, 9860, 10000)
R = arb(14)/100
CAP = arb(36)/25
ONE = arb(1)


def covers(generate=False):
    if not __debug__:
        raise RuntimeError("Run without -O")
    data = [{} for _ in CUTS[1:]] if generate else json.loads(RECEIPT.read_text())
    assert len(data) == len(CUTS)-1
    assert 2*(2*ONE/3+ONE/20) < CAP
    assert arb(".0601")*(R**2/(2-6*ONE/5*((1000*ONE/902)**2-1))).exp() < arb(".0608")
    assert arb(".0608")/arb(".0605")*arb(".06339") < arb(".0654")
    assert 2*arb(".0003") < ONE/1500
    assert (arb(8)/5).log()**2/8 < arb(".028")
    assert arb(".324")*arb(".028").exp() < ONE/3
    # Outer recurrence and a uniform check on the three-sector fan.
    rate = arb(".902")
    h = (1-rate**2).sqrt()
    assert (-arb("1.6")**2/2).exp() < arb(".283") < ONE/3-ONE/20
    assert rate*R/h > arb(".292")
    assert rate*R/(h*(8*ONE/5).sqrt()) > arb(".20")
    assert prj.phi0*(-arb(".15")**2/2).exp()/2 > arb(".19")
    for t, goal in [(arb(".292"), arb(".283")), (arb(".20"), arb(".324"))]:
        gain = arb(3).sqrt()*prj.phi0*(-3*t**2/8).exp()*(t/2+arb(".19")*t**2/2)
        assert ONE/3-gain/2 < goal
    distance = rate*(arb(3).sqrt()-1)*arb("1.6")/(1-rate)
    assert (-distance**2/2).exp() < arb(".283")
    assert (ONE/3)**(8*ONE/5) > prj.cdf(-ONE)
    assert prj.cdf(-3*ONE) > ONE/3000
    # Inverse bound for the origin test in the exclusion corollary.
    assert 3000*arb("6e-17") < arb("2e-13")
    params, costs, radius = prj.parameters, prj.costs, prj.RADIUS
    total = 0
    try:
        # The PRJ bounds at radius zero return the uninflated W_T/lambda^2.
        prj.RADIUS = arb(0)
        for a,b,entry in zip(CUTS, CUTS[1:], data):
            left, right = f(a,10000), f(b,10000)
            raw, floor, span = params(left, right)
            floor -= f(1,2500)-f(1,10**8)
            span -= f(1,1250)-f(1,10**8)
            assert floor < f(1,20) and span < f(86,1000)
            l = prj.number(left)
            d = 1-(1/l**2-1)/2
            C = (1-prj.number(raw))/2*(R**2/(2*d)).exp()
            Q = C*(-2*C*d/CAP).exp()+d*C**2/CAP
            V = prj.phi0*R*(2*(1-l)/(1+l)).sqrt()
            assert Q+arb(".18")*V < arb(".062")
            print("slab",a,b,"Q and shifted Q <=",Q.upper(),(Q+arb(".18")*V).upper())
            target = 1-2*prj.upward(Q)

            def shifted(box, threshold):
                for j,(row,rhs) in enumerate(costs(box, threshold)):
                    if j:
                        i = (j-1)//len(prj.PRICES)
                        assert i in (0,1,2)
                        rhs += abs(row[prj.u[i]]+arb(39)/50)*V
                    yield row,rhs

            prj.parameters = lambda x,y: (target, floor, span)
            prj.costs = shifted
            total += prj.check(left, right, entry, generate)
    finally:
        prj.parameters, prj.costs, prj.RADIUS = params, costs, radius
    print("Receiver transfer leaves", total)
    if generate:
        RECEIPT.write_text(json.dumps(data, separators=(",",":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    covers(parser.parse_args().generate)
