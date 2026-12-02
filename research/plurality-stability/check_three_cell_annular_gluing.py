"""Directed scalar margins for the annular gluing and central fitting estimates."""

import json

from flint import arb, ctx


def normal_pdf(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def annular_tail(radius):
    square = radius**2
    return arb.pi()*square*((-square/8).exp()/4+4*(-square/2).exp())


def mismatch_bound(linear, interaction, kappa, radius):
    return 1460*radius**2*(10*linear/(9*kappa.sqrt())+(40*interaction/9).sqrt())


def verify():
    ctx.prec = 128
    radius = arb(25)
    normal0 = normal_pdf(arb(0))
    strip_coefficient = (6/arb.pi())*(2+1/radius**2)+144*radius*normal_pdf(radius/5)
    assert arb(3).sqrt()*(arb(1)/2-normal_pdf(arb(2))/2)/4 > arb(1)/5
    assert 108*normal0 < 44
    assert strip_coefficient < 4

    length = arb(60000)
    noise = arb("1e-10")
    height, slope = arb("1e-9"), arb("1e-12")
    kappa = 1/(8*arb(10)**6*(2*radius)**3)
    assert 16/length**3 < kappa/10
    assert 3*length*noise < arb("0.01")
    linear = (14*(2*radius)**2*noise**2+11*slope/length+18*height/length**2
              +3*noise**2*(height+length*slope**2)
              +18*(-length**2/162).exp()+9*(-length**2/4).exp()*height)
    interaction = 4*arb("2e-9")**2+annular_tail(radius)
    repair_graph = mismatch_bound(linear, interaction, kappa, 5)
    assert repair_graph < arb("0.00034")

    assert (arb(1)/30).exp() < arb("1.05")
    assert 5*arb(8).exp() < 15000
    assert 4*arb("1.05")*2*arb(8).exp()/(2*arb.pi()) < 4100
    score_noise, price = arb("1e-18"), arb("1e-17")
    assert 20000*score_noise < kappa/10
    assert arb(8).exp()*score_noise*arb.pi()*(2*radius)**2 < arb(1)/4
    score_repair = mismatch_bound(14*(2*radius)**2*score_noise**2+5*price,
                                  interaction, kappa, 5)
    assert score_repair < arb("0.00032")
    jet_radius, jet_noise, jet_price = arb(40), arb("1e-37"), arb("1e-34")
    jet_kappa = 1/(8*arb(10)**6*(2*jet_radius)**3)
    assert 20000*jet_noise < jet_kappa/10
    jet_linear = 4*jet_radius*jet_noise+14*(2*jet_radius)**2*jet_noise**2+5*jet_price
    jet_mismatch = mismatch_bound(jet_linear, 4*arb("1e-27")**2+annular_tail(jet_radius),
                                  jet_kappa, 11)
    assert jet_mismatch < arb("1e-21")
    apex = 5*(2*jet_price+jet_mismatch/arb.pi()+2*(-arb(121)/2).exp()
              +jet_noise/8+3*jet_noise**2/4)
    assert apex < arb("2e-21")
    return {"strip_coefficient_at_R_25": str(strip_coefficient),
            "jet_mismatch_upper_bound": str(jet_mismatch),
            "jet_apex_upper_bound": str(apex),
            "graph_repair_mismatch_upper_bound": str(repair_graph),
            "score_repair_mismatch_upper_bound": str(score_repair)}


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True))
