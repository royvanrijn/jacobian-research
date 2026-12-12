"""An arbitrary predictor and uniqueness at the widened width. Run without -O."""

from math import comb, factorial

from flint import arb, arb_mat, ctx

from check_three_cell_radial_support_pressure import RATIO_ROWS
from check_three_cell_weighted_dv6_local_basin import enclose


ctx.prec = 176
RATE = arb(11) / 20
FLOOR = arb(17) / 100
SCALE = (1 - RATE**2) / RATE**2
WIDTH = 120
POLAR = 12
RADIAL = 12


def gram():
    # Integrate t^j exp(-t) from a to infinity by recurrence.
    def tail(a):
        e = (-a).exp()
        out = [e]
        for j in range(1, 2 * RADIAL + 1):
            out.append(j * out[-1] + a**j * e)
        return out

    inv = [v / FLOOR for v in tail(arb(0))]
    prev = FLOOR
    for start, _, cap in RATIO_ROWS:
        cost = enclose(cap)
        assert cost > prev
        switch = SCALE * 16 * enclose(start) / 9
        for j, v in enumerate(tail(switch)):
            inv[j] += v * (1 / cost - 1 / prev)
        prev = cost
    coeff = arb_mat([
        [RATE**i * (-1)**j * comb(i, j) / factorial(j)
         for j in range(RADIAL+1)] for i in range(1, RADIAL+1)
    ])
    G = coeff * arb_mat([[inv[i+j] for j in range(RADIAL+1)]
                         for i in range(RADIAL+1)]) * coeff.transpose()
    for _ in range(5):
        G = G * G
    total = G.trace()**(arb(1)/32) + RATE**(2*RADIAL+2) / FLOOR
    print("uncentered radial compression", total)
    assert total < arb(997)/1000


def diagonal():
    data = []
    for m in range(1, POLAR+1):
        angle = m * arb.pi()
        ref = (arb(0) if m % 3 == 0 else arb(3)/4) / angle**2
        data.extend(ref - ((angle * i / WIDTH).sin() / angle)**2
                    for i in range(WIDTH+1))
    sine = arb_mat(POLAR, WIDTH+1, data)
    triples = [(i, j, WIDTH-i-j) for i in range(WIDTH//3+1)
               for j in range(i, (WIDTH-i)//2+1)]
    costs = [FLOOR * (arb(i)/WIDTH-arb(1)/3)**2 for i in range(WIDTH+1)]

    def panel(x):
        # x <= .34, so every retained polar weight is increasing.
        columns = [arb(0) for _ in range(POLAR)]
        for n in range(1, POLAR+1):
            coeff = ((-x).exp() * (2*x.sqrt())**n *
                     (1+arb(n)/2).gamma()/factorial(n))
            for m in range(1+(n%2 == 0), n+1, 2):
                columns[m-1] += coeff * comb(n, (n-m)//2) / 2**(n-1)
        nodes = arb_mat(1, POLAR, columns) * sine
        per = [(costs[i]-nodes[0, i]).upper() for i in range(WIDTH+1)]
        return max((per[i]+per[j]+per[k]).upper() for i, j, k in triples
                   ) + 3*sum(columns)/(4*WIDTH**2)

    total = arb(0)
    edge = 16 * enclose(RATIO_ROWS[0][0]) / 9
    assert edge < arb(1)/2
    count = 320
    for i in range(count):
        x = edge * (arb(i)/count)**2
        y = edge * (arb(i+1)/count)**2
        total += ((-SCALE*x).exp()-(-SCALE*y).exp())*panel(x)
    print("integrated diagonal allowance", total)
    assert total < arb(7758)/1000000


def simplex(r):
    return arb(1)/3+3*((arb.pi()-r.acos())**2-(r/2).acos()**2)/(4*arb.pi()**2)


def compare():
    v = arb(1)/3
    obs = arb(3)/8/RATE
    assert 0 < obs < arb(7)/10
    charge = arb(3)/5 * (1 + simplex(-arb(1)/4) - 2*v -
                           2*((simplex(obs)-v) *
                              (simplex(RATE)-v+arb(8)/1000)).sqrt())
    print("charge per balanced center", charge)
    assert charge > arb(327)/10000
    d = arb(155)/100
    def density(t):
        return (-4*t*t/3).exp()
    factor = max((density(d*i/2000)+density(d*(1999-i)/2000)).upper()
                 for i in range(1000))
    print("maximum two-center upper bound", factor*arb(605)/10000)
    assert factor*arb(605)/10000 < arb(6339)/100000
    assert factor*arb(605)/10000 < 2*arb(327)/10000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    gram()
    diagonal()
    compare()
