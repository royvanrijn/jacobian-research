"""Directed scalar margins for the two-scale localization proof JL1–JL3."""
from flint import arb, ctx


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 180
    a = arb
    pi = a.pi()
    phi = 1/(2*pi).sqrt()
    e = a("1e-65")
    R, U = a("1e25"), a("8e23")
    spacing, b = 10**21*e, a("1.5e-26")
    # Two test disks. All ratios use the upper bound for delta.
    for scale, delta, lam, m in (
        (2*b, a("5e-22"), a("3e-17"), a(".2")),
        (2*R*e, a("5e-26"), a("3e-21"), a(".02")),
    ):
        K, w = 305, 20*delta
        assert scale*K*102 < a("1e-12")
        assert (101*pi+67*101)*K*K*scale < lam
        assert 4*pi*K*K/delta*a(-200).exp() < lam
        assert 16000*delta < m and m*scale < a("1e-7")
        assert a("1.16")*(a("200.5")*10*delta+10*w)*a("1.0001") < a(".045")*lam
        assert (4*pi/3*(300+2*w)+4*lam)/260+a(".045") < a("4.9")
        assert 2+4*a(".424").sin() < a("3.65") and 4*a(".424").cos() < a("3.65")
        assert (a("3.65")*40+100*lam)/(38-2*w)+a(".045") < a("3.92")
        assert 6*(1+w)*w/a(".01") < lam
        assert 2*a("1.254")*21*lam+2*lam < 70*lam
        assert 4*a("1.254")*22+2 < 200
        assert 4*30800*K*200*lam < (m/20)**2
        assert 14000000*610*200*lam < (m/20)**2
    assert a(".0205").sin() > a(".01") and a(".015").sin()*2 > a(".0201")
    proj = a(3).sqrt()/2+a(".005")
    assert proj+(proj**2+a(".0001")).sqrt() < a("1.77")
    assert 2*a("1.125").sin() > a("1.8") and 2*a("1.125").cos() > a(".8")
    assert 4*(a(".4")+6*a("1e-21")) < a(3).sqrt()
    # Coarse and refined packing.
    assert 91*a(-5000).exp()*10**170 < 1
    assert 4*49*8401*27*3000**2 < 5*10**14
    assert 18 < (a(1)/1280-a(1)/3000)*b/(2*e)
    assert 4*10**37*b+10**15 < a("1.01e15")
    feedback = 400*spacing*a("1.01e15")/b
    assert feedback < a(".27")
    assert 700*e/spacing+400*a(".16") < 90*(1-feedback)
    assert 90*spacing*a("1.01e15")/b < a(".061")
    loss = 840000*spacing
    assert 4*loss.sqrt() < a("1e-8")
    assert a(".0009")*a("1e-10")*a("1e-14")/20 > loss
    assert a("-.00005").exp()/(2*pi) > a(".15")
    assert 1340 < 2000*(1-feedback) and 8400*3000 < 10**8
    # Short binary estimate.
    assert a("1.6")*R+3*U+a(".047")*R < a("1.9")*R
    assert a(".34")*R-3*U > a(".04")*R
    assert a("1.2")**2+a(".04")**2 < a("1.201")**2
    assert a("1.201")+a(".36") < a("1.6") and a(".8")-a(".36") > a(".35")
    g0, g, B = a("9e-10"), a(".3"), a("1.2e-19")
    assert 4*a("1.01")*a(".0002").exp() < a("4.05")
    assert a("4.05")*(a("9.1")*64*a(-2).exp()+52*4*a(-1).exp()+68) < 950
    assert ((950*680/U+120*100*e)/2+a("1.5e47")*(e*U)**3/g0**2/U)/4 < B
    assert B*4*pi*(2*a("3.25")**2).exp() < a(".00005")**2
    assert a("2.25")*a(2).sqrt() < a("3.25")
    assert a("4.5")**2*a(".0001") < a(".0005")*(a("4.5")-a(".00005"))
    assert 2*(a("2.249")/a(2).sqrt()).erfc()+a(".17")*a(".0005") < a(".051")
    assert (a(".2")/a(2).sqrt()).erfc()/2 < a(".49")-a(".051")
    assert 2*a(".999")*phi*a("-.02").exp()-2*a(".051").sqrt() > g
    for radius, den in [("5.02", 2000000), ("1.01", 12), ("2", 50)]:
        assert a(".99")*(-a(radius)**2/2).exp()*den > 2*pi
    assert B*2000000*65536 < g**2*a(".04")**4
    assert B*12*512 < g*a(".99")*a(".000015")**3
    cube = a("2.4e-16")
    assert 50*12*pi*B < cube
    for length, bound in [(41000, a(".008")), (14, a(".000076"))]:
        assert a(".00003")+(((length+1)**2*cube)**(a(1)/3)+cube**(a(1)/3))/a(".99") < bound
    assert a("1.9")*(a(".99")*2*phi*(1-a(-2).exp())-a(".01")) > a("1.27")
    assert a(".02")+(a(".97")**2+(a(".009")+a("2.1")/40100)**2).sqrt() < 1
    # Transport, nested tangent estimates and compatibility.
    H = 128
    assert a("1.01")*2*a(".000077")*(4+5*a("1.254")) < a(".00160")
    assert 10*H*a(".05").exp()*200*a("-64.8").exp() < a("1e-7")
    err = 10**6*(2*(e*R+100*(e*R)**2)+100*e*R+R*a(-256).exp())
    assert err < a("2e-32") and a(".0043")*2*phi > a(".00323")
    assert a(".08")/a(".36")+a(".0043") < a(".23")
    for frac, slope, coeff, limit in (
        (".02", ".009", "5e-26", "1e-14"),
        (".005", "2e-14", "5e-37", "1e-25"),
        (".002", "2e-25", "2e-47", None),
    ):
        A = a(coeff)
        assert a(slope)/(1+a(frac)*R-3*H)+3*a("1e-60")/a(".39") < A
        if limit:
            assert 2*(100*230*A*H**3+a("1e-40"))+err+a("1e-38") < 2*phi*a(limit)
        else:
            assert 46*A*(3*H+(3*H)**2//4) < a("1e-40")
    assert 10**4*e*R+10**8*R*a(-5000).exp() < a("2e-36")
    assert 2*e*R+20*a("1e-40")+150*e+a("1e-100") < a("1e-37")
    assert 200*a("1e-28") < a("3e-26")
    I, Q = a("1e-50"), 2*R
    assert a("2e-26")**2+pi*(a("1.001")*R)**2*a(-5000).exp() < I
    assert (a(".03")*e+e**2*Q)*Q**2 < a("1e-13")
    assert 20000*(420*3000*e*Q**2+(32*I*Q).sqrt()) < a(1)/2000
    assert a(1)/2000/(2*pi)+a("-12.5").exp()+200*e < a("1e-4")
    assert a("-12.5").exp() < a(1)/3000-a("1e-4") and 10/a(3).sqrt()+a(".05") < 10
    # Depth, position and prices in the new frame.
    loss = a("1e-57")
    assert a(".009")*a("8e-33")*a("1e-14")/20 > loss
    assert a(".9")*a(".1")*a("1e-39")/2000 > loss
    assert (4*loss.sqrt()).sqrt()+e < a("1.5e-12")
    print("JL1–JL3 scalar checks passed")


if __name__ == "__main__":
    verify()
