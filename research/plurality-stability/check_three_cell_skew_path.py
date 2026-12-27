"""Directed scalar checks for SCP1-SCP5, using python-flint with assertions."""
from flint import arb as R, ctx
from check_three_cell_relative_width_flow import rates

ctx.prec = 128
pi = R.pi()
h = R(".368")
d = h*h
k = R(".014")
eps = R(".001")
eta = R(".00005")
tau = k*eps/3
ch = 3/(8*pi.sqrt())
scale = R("1e14")
X = R(9)


def angular():
    assert (scale/d**2).log() > R(".43")*X**2
    assert (scale/d**2).log()*d < R(".43")*25
    assert h*k < R(".00625")
    assert R(4)/3*R("-.5135").exp()-R(-4).exp()/3 > R(".78")
    assert (-79*4*(h*k)**2).exp() > R(".78")
    assert R(4)/3*R("-.5135").exp() < R(".8")
    assert (-pi**2*R(".3")**2/12).exp() > R(".92")
    assert R(".78")/4-R(".10")*R(".41") > R(".15")
    debit = R(16)/(27*79*R(1).exp())
    assert debit < R(".0028")
    assert (pi/8).sqrt() < R(".627")
    left = R(".58")-debit/R(".3")**2
    assert left*R(".3")/(4*R(".627")) > R(".01")
    assert (left/(4*R(".41"))-R(".1"))*R(".3") > R(".01")
    assert (R(".58")-debit)/(4*R(".41")) > R(".34")


def path():
    assert 2*R(".93")*R(".65")*X**2 > 47
    assert R(".41")/R("1.09")+X*(-(R(".28")*X)**2).exp() < R(".4")
    assert R(2)*(-(1-eps).log()).sqrt() < R(".0633")
    assert R(".8")*R(".0633") < R(".0507")
    assert R(".8")*eps/(X*R(".05")) < R(".0018")
    for max_h, weight in [(R(".05"), R(".0507")), (h, R(".0018"))]:
        lower = 2*(1-eps)/(pi/2+max_h)-4*eta
        upper = (R("4.1")*weight/R(".15")).sqrt()+410*tau*h
        assert lower > upper


def floors():
    A = R(".115")
    b = R(".037")
    top = A+b*h
    assert top < R(".129") < R(1)/3-(R(2)/3).sqrt()*R(".25")
    assert R(1)/3-k*h > R(".32")
    assert 1-(pi*R(".32")).cos() > R(".45")
    assert pi**2*(R(".5")-(2*pi*top)**2/24) > R("4.6")
    assert 8*R(".93")*R("4.6")*A**2 > R(".45")
    assert 8*R(".93")*R("4.6")*b**2 > R(".046")
    assert R(".046")*R(".93")-R(".023")**2*d > R(".032")
    assert (1-R(".55")**2)*R(".93")**2-R(".032")*d > R(".43")
    assert 8*ch*(1/X+2*pi.sqrt())*(R(".817")/tau)**2/scale < R(".002")


def errors():
    assert 158*k*k < R(".032")
    assert R(".51")*R(".93")**2-R(".032")*d > R(".43")
    assert 4*ch*(1/X+2*pi.sqrt())*(R(".25")/tau)**2/scale < R(".0001")
    assert R(".73")**2-R(".032")*d-R(".43") > R(".098")
    assert 100*ch*X*(-R(".098")*X**2).exp()*(R(".817")/tau)**2/scale < R(".0001")
    assert 2*R(".2")*X < X**2 and R(".04")+1/X**2 < 1
    assert R(".2") < R(".65")
    assert 1-R("1.54")*R(".593")-R(".045")-R(".0042")/R(".23") > R(".02")
    coeff = (1+1/R(".54")+R(".01")+R(".0042"))*R(4)/3
    assert coeff < R("3.84")
    assert coeff*R("1.03") < R("4.1")
    assert 1+1/R(".03") < 35
    assert coeff*35*eta*h**3 < R(".001")
    # BPC4 has a shorter exact central interval and no exceptional set.
    tiny = R("1e-10")
    ell = ((R("1e9")/tiny**2).log()/R(".43")).sqrt()
    assert ell > X
    assert (4*ch*(1/X+2*pi.sqrt())*(R(".25")/tau)**2
            * (-(R(".51")*(1-tiny)-R(".032")*tiny)*ell**2).exp()/tiny**2 < R(".0001"))
    assert R(".00003")*999 < R(".04")


if __name__ == "__main__":
    angular()
    path()
    floors()
    errors()
    rates(k, R(".593"))
    print("PASS SCP angular reserve, independent path, central exceptions and absorption")
