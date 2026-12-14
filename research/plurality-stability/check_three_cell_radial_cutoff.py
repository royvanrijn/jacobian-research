"""Directed scalar checks for RC1–RC4. Run with assertions and python-flint."""
from flint import arb as R, ctx

pi = R.pi()
s = pi.sqrt()


def boundary(h, q, ht):
    d = h*h
    r = (1-d).sqrt()
    beta = 2/(2-d)
    hx = ht-d*q
    a = q+hx/(1+r)
    b = (q+hx*d/((1+r)**2*(2-d)))/beta.sqrt()
    tilt = (-beta*hx**2/4).exp()
    v = (r*a.erfc()/2 + d/(2*s*hx)*(-a*a).exp()
         + 3*d/(4*s*hx)*beta*tilt*(-b*b).exp())
    j = 1-beta.sqrt()*tilt*(1-R(".48")*b.erfc())
    return R(".747")*(R(".36")*(1+r*r+r**4)*d +
                      R(".64")*R(".975")*j)-R("1.05")*v-R(".65")*d


def grid(i, j, n=1):
    # h and q in cells of widths 1/(1000 n), 1/(20 n).
    h = R(2*i+1, 1)/(2000*n)
    q = R(2*j+1, 1)/(40*n)
    ht = R(".99") if i < 198*n else 5*h
    if boundary(h, q, ht) > 0:
        return 1
    assert n < 128, (i, j, n)
    return sum(grid(2*i+k, 2*j+l, 2*n) for k in range(2) for l in range(2))



def constants():
    h = R(".368")
    d = h*h
    beta = 2/(2-d)
    t = R(".99")
    assert (1-R(".93")**2) < d
    assert (1-R(".98")**2).sqrt() > R(".1989")
    assert R(".00325")*R(".1989")**5 > R("1e-6")
    assert R(".0013")*R(".1989")**2 > R(".00005")
    assert 10*R(-25).exp() > R("1.38e-10")
    assert R(".00005")**2 * R("1.38e-10") * R(".99e-6") > R("3e-25")
    # Good pairs, normalized by 3h/(8 sqrt(pi)).
    assert R(".0013")*5*h < R(".0024")
    assert 109*R(".0013")*3/8 < R(".054")
    assert R(21)/8*64*R(".0024")**2*R("2.64") < R(".003")
    # Bad rows.
    assert 3*(-R(".5")).exp()/(2*pi*s*2**R(".5")) > R(".114")
    k = 2*R(".93")*5*4/d
    assert k > 274
    assert (1-3*pi/(4*R("1.18")*k.sqrt()))*(1-(R(".65")/h).erfc()/2) > R(".86")
    b = 2/(2-R(".198")**2)
    assert b*(-b*t*t/4).exp() < R(".8")
    assert 3*R(".00325")*R("1.5")/s < R(".009")
    assert (1+h)**2 < 2 and (1+h/2)**2 < R("1.5")
    assert R(".00325")*d*(1+h)/s < R(".009")
    assert 4*R(".00325")*((pi/R("1.86")).sqrt()+h/R("1.86")) < R(".0199")
    assert 4*(-14/d).exp()/d**3 < R(".0001")
    assert R(".02")/R(".07") < R(".286")
    assert R(".114")-R(".07")-R(".286")*d > R(".005")
    assert R(".06")-R(".286")*d > R(".005")
    assert 3*h/(8*s)*R(".572") < R(".045")
    # Off the boundary grid.
    assert 3/(4*R(".32")**R("1.5"))*(-8/d).exp() < R("1e-6")*d
    assert R(".5")+h/(2*s) < R(".61")
    assert 3*h*beta/(4*s) < R(".17")
    assert (-25/(16*beta*d)).exp() < R(".001")*d
    assert 1+R(".54")*d > beta.sqrt()
    assert exp_weight(1) < R(".15")
    assert R(".747")*(R(".36")*(1+R(".93")**2+R(".93")**4)
                      - R(".64")*R(".081"))-R("1.05")*R(".001") > R(".65")
    assert exp_weight(R("3.75")) > R(".975")
    assert beta.sqrt()*(-(t*R(".75"))**2/4).exp() < R(".91")
    assert R(".747")*R(".64")*R(".975")*R(".09") > R("1.05")*(-9/beta).exp()
    assert (1+beta.sqrt()*25) < 27
    # Polynomial leakage from Hermite degrees 0, 2 and 4.
    assert 2/s*(1+50**2/2+2500**2/24) < 300000
    assert R(".61")+R(".17")*beta.sqrt()*(beta*(5*h)**2).exp() < 8
    leakage = 300000*R(-25).exp()*(5/t)**2
    assert 21*(R("1e-6")+8*s*h*leakage) + 27*leakage/8 < R(".02")
    assert R(".65")-1/R("1.93")-R(".054")-R(".009")-R(".045") > R(".02")
    assert 2*R(".00325")*h**5+R(-25).exp() < R(".00005")
    assert R(".005")-8*s*h/3*R(".00005")/(2*s) > R(".004")


def exp_weight(x):
    return 1/(1+20*(-R(x)**2/2).exp())

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 100
    constants()
    print(sum(grid(i, j) for i in range(368) for j in range(60)), "boundary cells")
