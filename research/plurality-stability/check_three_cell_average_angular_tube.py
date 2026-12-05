"""Compose the 60-degree angular certificate with a global radial upper bound."""
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx
import check_three_cell_moderate_radial_moment_tube as mt
from check_three_cell_average_angular_gram import certify

FIXTURE=Path(__file__).with_name("three_cell_average_angular_tube.json")
WITNESSES=Path(__file__).with_name("three_cell_average_angular_gram.json")


def main():
    ctx.prec=900
    r=mt.enclose(mt.RATE)
    mt.INPUT=FIXTURE
    mt.VOLUME_PRICE=Q(-40163,10**6)
    mt.PROBE_PRICE=Q(11728,10**5)
    edges,widths,breaks,weight=mt.fixture()
    row=next(row for row in json.loads(WITNESSES.read_text()) if row["name"]=="60")
    # The angular tube's symmetric rational reference is the same fitted
    # profile, but its third coordinate was rounded by a distinct rule.
    gscale=row["geometry_scale"]
    offset=max(sum(abs(p-o) for p,o in zip(widths[lo+j],(Q(a,gscale),Q(b,gscale),Q(gscale-a-b,gscale))))
               for (lo,hi),group in zip(row["edges"],row["profiles"],strict=True)
               for j,(a,b) in enumerate(group))
    assert offset+Q(49,50000)<=Q(1,1000)
    assert (mt.enclose(Q(19,100000)).sqrt()+arb(3).sqrt()*mt.enclose(offset))**2 < mt.enclose(Q(1,5000))
    gain,_,tail=mt.difference_comparison(r,edges,widths)
    phi=mt.projection_polynomial()
    moment=sum(mt.enclose(w[2]-Q(1,3))*mt.integrate_poly(phi,l,h,arb(1))
               for w,l,h in zip(widths,breaks[:-1],breaks[1:],strict=True))
    B=mt.verify_width_row(r,widths,breaks,weight)
    pressure=mt.check_pressure(r,edges,widths,breaks,weight,phi,B)
    angular,_,omega=certify(row,r,mean_error=Q(1,1000),variance_budget=Q(1,5000))
    reserve=angular*mt.enclose(omega**2)
    print("reference gain upper",float((gain+tail).upper()))
    print("reference beta3 enclosure",float(moment.lower()),float(moment.upper()))
    print("angular reserve",float(reserve.lower()))
    variance=mt.enclose(Q(8,5000))
    radial=(gain+tail+mt.enclose(mt.PROBE_PRICE)*(mt.enclose(Q(-653,10000))-moment)
            +variance+variance.sqrt()*pressure)
    halfwidth=Q(1,10**6)
    transport=mt.enclose(Q(2,3)*halfwidth/(1-mt.RATE-halfwidth))
    actual=radial-reserve+transport
    print("aligned upper",float(radial.upper()),"actual band upper",float(actual.upper()))
    assert radial>0 and radial<mt.enclose(Q(151,10**6))
    assert reserve>mt.enclose(Q(192,10**6))
    assert actual < -mt.enclose(Q(28,10**6))


if __name__=="__main__":
    main()
