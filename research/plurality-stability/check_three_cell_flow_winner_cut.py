"""Directed scalar checks for the continuous Gaussian-volume-preserving flow cut."""
from flint import arb


def check():
    a, b = arb(9) / 10, arb(91) / 100
    lo, hi = arb(3) / 5, arb(4) / 5
    dmin, dmax = 1 - b*b, 1 - a*a

    assert a*a*lo/dmax - 1/lo > arb(8)/9
    assert b*b/(2*dmin) < arb(5)/2
    assert b*b*hi*hi/(2*dmin) < arb(8)/5
    assert b*hi/(2*dmin) < arb(9)/4
    directed_multiplier = (
        (2/dmax) * (a*arb(3).sqrt()*lo/(2*dmax)) * (arb(8)/9)
        * (arb(16)/175) * (-arb(8)/5).exp()
    )
    assert directed_multiplier > arb(2)/5

    assert 60*16/(25*arb(5).sqrt()) < 18
    assert 120*16/(25*arb(5).sqrt()) < 35
    assert (arb(18)**2 + arb(35)**2).sqrt() < 40
    assert 2*arb.pi()*((hi*hi+(arb(1)/20)**2)/2).exp() < 9
    assert (hi*hi/2).exp()/dmin < arb(401)/50
    assert (b/dmin.sqrt())*(2/arb.pi()).sqrt() < arb(44)/25
    assert 360*arb(44)/25 < 634
    assert 8*arb(401)/50 + 634 < 700

    phi0 = 1/(2*arb.pi()).sqrt()
    left = arb(2)/5 * (-arb(9)).exp() / (arb(2000)**2 * 4*phi0)
    assert left > 700/arb(10)**14
    cutoff_tail = arb(20)/3 * (-arb(1600)/19).exp()
    assert arb(95)/(100*(1-(arb(95)/100)**2).sqrt()) < arb(10)/3
    assert cutoff_tail < 1/arb(10)**35
    print("Joint stationarity cutoff-tail coefficient <=", cutoff_tail)
    print("Signed transfer multiplier >", directed_multiplier)
    print("Fixed mass-box leakage margin >", left - 700/arb(10)**14)


if __name__ == "__main__":
    check()
