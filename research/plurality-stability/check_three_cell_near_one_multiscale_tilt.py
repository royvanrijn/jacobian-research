"""Directed scalar guards for MT1–MT3. Run under Python 3 with assertions."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def power(n):
    return F(10) ** n


def tail(x, k):
    """Upper bound on exp(-x) for positive rational x."""
    return factorial(k) / x**k


pi = F(22, 7)  # upper bound
e_min, e_max = power(-165), power(-85)
assert F(1, 3) - F(".003") - 2*F(".003")**2 - F(".126") > F(".2")
assert 72**2 * pi/2 < 91**2
assert 91 * tail(F(5000), 500) < e_min**2
assert tail(F(25, 2), 12) < F(1, 3000)
assert 101*2*power(-7) < F(".005")
assert (F("1.37") - F(".005"))/3 >= F(".455")
assert F(".455")/(4*F(".42")) > F(".27")
q = F(1, 20)
for _ in range(4):
    q = (q/F(".27"))**2
assert q < F(1, 400)
assert F(8, 3)*F("1.3") + 101*pi*power(-7) < 4
assert F(4, 3)*4/F(".99") < 6

# Fit, gluing and two-center exclusion.
K = 2053
a0, b = 3*power(30), power(-30)
eps = F(".002")
lam = eps**2/(2*power(13))
ell = 2*b
assert a0*e_max < b
assert ell*K*102 < power(-12)
chi, extra = 2*ell*K*101, 8*pi*K*K*ell*101
repair = 101*pi*K*K*ell
assert ((1+chi)*F(".8")*4*pi*K/3 + 2*extra + repair) < (1-chi)*4*K
assert 8*K*chi + 2*extra < 67*101*K*K*ell
assert repair + 67*101*K*K*ell < lam
t, u = lam/power(10), eps/700000
w, delta = 4*lam*u/25, 1/(2*a0)
assert delta <= t/100
assert 4*pi*K*K/delta * tail(min(w, t)**2/(2*delta**2), 100) < lam
assert (6015000*t + 180*w)/lam < F(".001")
assert 6*(1+w)*w/u < lam and u < power(-8)
assert 20*2049*u < eps/16
assert 14000000*4100*200*lam < eps**2
assert 4*30800*K*200*lam < (eps/8)**2
assert F(".4")**2/20 == 4*eps
assert (4*(F(".4")+6/a0))**2 < 3

# Dyadic packing and common rounding.
ratio = e_max/b
assert 18*ratio < (F(1, 1280)-F(1, 3000))/2
assert (F(1, 4)+12*ratio)**2 < F(3, 4)
assert 4*49*8401*27*3000**2 < power(15)
assert power(-11)**2/40*power(-10) >= F("2.5e-34")
assert 8400/F("2.5e-34") < 4*power(37)
assert 4*power(37)+2*power(15)/b < power(46)
feedback = 400*a0*e_max*power(46)
assert feedback <= F("1.2e-6")
assert 700/a0+400*F(".16") < 65*(1-feedback)
assert F(65, 66)+F(2, 200) < 1
assert 8401*66*a0 < 2*power(36)
print("MT1 passed")

# Depth and exterior density. Upper Taylor bound for exp(x).
def density_lower(radius):
    x = radius**2 / 2
    n = 640
    assert x < n+2
    terms = [F(1)]
    for i in range(1, n+2):
        terms.append(terms[-1]*x/i)
    upper = sum(terms[:-1])+terms[-1]/(1-x/(n+2))
    return 1/(2*pi*upper)


e = power(-140)
h = power(-36)
budget = 2*power(36)*e
assert density_lower(F("6.3")) > power(-10)
assert F(".9e-9")*power(-20)/20*power(-10) > 2*power(36)*e_max
scale = 3*power(51)
assert (scale*e_max)**3 < power(-14)**7
assert (scale*e)**3 < h**7
assert scale**3 > 160000**7*e_max**4
assert scale/128000 > 2*power(46)
assert density_lower(F(5)) > 5*power(-7)
assert power(46)*65*a0*e_max < 2*power(-7)
print("MT2 passed")
assert 16*budget < power(-100)
assert density_lower(F("12.001")) > power(-33)
assert power(-33)*power(-32)/400/4000 > budget
assert density_lower(F("20.101")) > F("2.4e-89")
assert F("2.4e-89")/4000**3/16384 > budget

# Long collars, graph radii, fitted cut and seam.
ell, s = 2*power(-38), 2*power(-26)
q = 8*s/5
assert ell**3 >= e and s >= 7*power(11)*ell and 256*ell > h
U, H, b0 = power(93), 1024, power(26)
L0, T0 = b0/4, 100*(b0+1)
assert power(34)*T0**2 < U and e*U <= power(-47)
assert 20*e*U < power(-12) and e*power(25)*9*(T0+1)**2 < 1
assert power(6)*(8*e+e**2*(L0+1)+(L0+1)*tail(L0**2/2, 5)) < power(-130)
assert 2*power(-6)/(1+L0-3*H)+3*power(-130)/F(".39") < 9*power(-32)
assert 230*9*power(-32)*H**3 < F("2.23e-20")
eT = 100*(power(-28)+e)
assert 2*eT < 4*power(-26) and 2*eT/e_min < 400*power(137)
assert 6*pi*power(-5)*eT+F("1.5e23")*pi**2*eT**3 < power(-10)
assert 8*e*U+800*(s/16000+e) < F(".11")*s/2
assert h < power(-4)*min(s/16000, power(-28))
assert (F("7.9")*s)**3 > power(36)*e
assert 3*h/s < F("1.1e-9") and h/s <= 5*power(-11)
assert 2*(h/s)**2 < 3*power(-19)
assert F(".0005")+F("20.1")*h/s+3*h < F(".00051") < F(1, 16*60)
assert (8*power(11))**3*e < q**3 and q < 5*power(-26)
assert F("1.66e10")*q**7/e_min < F(".012")
assert 3*h*(6+2*43) < power(-28)
eb = power(-32)
assert 8*e*U+800*(eb+e) < s/100
assert eb/(32*e) > power(106) and min(s/100, power(-30))/(4*e) > power(97)
assert F("1.3e31")*power(128)*e**2 < power(-120)
print("MT3 passed")
