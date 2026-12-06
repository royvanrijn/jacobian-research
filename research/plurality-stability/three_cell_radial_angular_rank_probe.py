"""Finite-row version of the verified extra angular radial probe."""
import json
from dataclasses import dataclass, field
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path

from flint import arb, arb_poly, ctx

from check_three_cell_angular_radial_rank_one import verify
from check_three_cell_radial_angular_prices import enclose
from check_three_cell_radial_angular_price_band import END


@dataclass
class RankProbe:
    alpha: Q
    center_coefficient: arb
    masses: tuple
    tail: arb
    polynomial: arb_poly
    frames: dict = field(default_factory=dict,init=False,repr=False)

    def evaluate(self, u, second=False):
        center=Q(round(4*float(u.mid())),4)
        if center not in self.frames:
            value = self.polynomial(arb_poly([enclose(center),arb(1)]))
            self.frames[center] = (value,value.derivative().derivative())
        return self.frames[center][second](u-enclose(center))

@cache
def verified_rank_entry(rate, harmonic):
    path = Path(__file__).with_name("three_cell_angular_radial_rank_one.json")
    data = json.loads(path.read_text())
    matches=[e for e in data if Q(e["rate"])==rate and e["harmonic"]==harmonic]
    assert len(matches)==1
    entry=matches[0]
    with ctx.workprec(900):
        verify(entry)
        jmax=entry["degree"]
        k=arb(harmonic)/2
        r=enclose(rate)
        qpoly=[arb(0) for _ in range(jmax+1)]
        for j,a in enumerate(entry["direction"]):
            s=enclose(Q(a,2**24))*r**(k+j)*(arb(factorial(j))/factorial(j+harmonic)).sqrt()
            for i in range(j+1):
                qpoly[i]+=s*((-1)**i)*comb(j+harmonic,j-i)/factorial(i)
        mean=sum(c*(k+i+1).gamma() for i,c in enumerate(qpoly))
    return entry,tuple(qpoly),mean


def make_rank_probe(rate, diagonal_order, harmonic, scaled_mass, edges):
    """Match the finite row used for the normalized weighted sine mean."""
    entry,p,mean=verified_rank_entry(rate,harmonic)
    with ctx.workprec(900):
        beta=Q(entry["increment"])/Q(entry["finite"])
        s=Q(1,1000)
        scale=2/(harmonic*arb.pi())**2
        M=scaled_mass/scale
        assert M>0
        # The difference of the two centering functionals in row L² has
        # norm² <= (M_full-M)/(M_full*M), by 0 <= w_N/w <= 1.
        loss=enclose(beta*(1+1/s)*rate**(diagonal_order+1))*(mean/M)**2
        coeff=enclose(1-Q(entry["continuum"]))-loss
        alpha=Q(int((coeff.lower()*10**6).floor().unique_fmpz()),10**6)
        assert 1-rate**2 < alpha < 1 and enclose(alpha)<coeff
        factor=(scale*enclose(beta*(1+s))).sqrt()
        weights=[enclose(w) for w in edges[:-1]]
        knots=[-w.log() for w in weights]
        h=arb(harmonic)/2
        centering=mean*factor/scaled_mass
        pp=[factor*a for a in p]
        emissions=[
            sum(a*t.gamma_upper(h+i+1) for i,a in enumerate(pp))
            for t in knots
        ]+[arb(0)]
        masses=tuple(a-b for a,b in zip(emissions,emissions[1:]))
        T=enclose(END)
        powers=[T.gamma_upper(harmonic+i+1) for i in range(2*len(p)-1)]
        tail=(sum(a*b*powers[i+j] for i,a in enumerate(pp)
                  for j,b in enumerate(pp))*(-T).exp()).sqrt().upper()
        q=[arb(0)]*(harmonic+2*len(pp))
        q[harmonic::2]=pp
    return RankProbe(alpha,centering,masses,tail,arb_poly(q))
