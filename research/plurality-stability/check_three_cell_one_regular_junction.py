"""Rational bounds for the one-junction comparison. Python 3."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def p(n):
    return F(10)**n


def exp_upper(x):
    # Taylor sum with a geometric remainder
    term = total = F(1)
    for i in range(1, 201):
        term *= x / F(i)
        total += term
    assert 0 <= x < 201
    return total + term*x/(201-x)


def tail(x, k=100):
    return F(factorial(k))/x**k


pi = F(22, 7)
e, U, R = p(-85), p(33), F("1.2e35")
g0, g = F("9e-10"), F(".001")
upper = F("1.1e7")/U
assert 4*p(7)+F("1.5e47")*(e*U)**3/g0**2 < 4*U*upper
assert F(".49")-F(".14") > 2*F(".17")
assert 56**2 > 2*(32*F("1.2"))**2
assert 4*pi*exp_upper(F("40.5"))*upper < F(".0008")**2
assert 1/(2*pi*exp_upper(F("4.001"))) > F(".0028")
assert 12/sum((F("4.49")**2/2)**j/factorial(j) for j in range(31)) < F(".001")
proj = F(".0028")*(F("1.2")-F(".0024"))-F(".17")*F(".0008")-F(".001")
assert F(".99")*proj > g+p(-10)
assert 65536*4*pi*exp_upper(F(18))*upper < g**2*F(".04")**4
assert g*F("4e-6")**3*F(".99")/(256*8*24) > upper
assert 256*12*pi*upper < 2*p(11)/U
for length, value in [(41000, F(".0003")), (140, F(".000016"))]:
    assert ((value-8*p(-6))/F("1.02"))**3 > (5*length)**2*2*p(11)/U
T = p(35)
chi = 4*e*T
assert 2*pi < F("2.508")**2
assert ((1+chi)*(F("2.508")+2*pi*T*tail(F(500000), 200))
        + (101+32)*pi*e*T) < F("2.52")*(1-chi)
assert F("1.9")*(F(".99")*2*(F(".3989")-F(".054"))-F(".01")) > F("1.27")
assert F("1.6")*(F(".99")*2*(F(".3989")-F(".054"))-F(".01")) > F(".9")
print("Local directions and crossing estimates passed")

eps = F("2e-5")
lam = eps**2/(2*p(13))
t, u = lam/p(10), eps/700000
w, delta = 4*lam*u/25, 1/(2*R)
assert (101*pi+67*101)*2053**2*2*R*e < lam
assert delta < t/100
assert 4*pi*2053**2/delta*tail(min(w,t)**2/(2*delta**2)) < lam
assert (6015000*t+180*w)/lam < F(".001")
assert 6*(1+w)*w/u < lam and 20*2049*u < eps/16
assert 14000000*4100*200*lam < eps**2
assert 4*30800*2053*200*lam < (eps/8)**2
assert F(".04")**2/20 == 4*eps and 4*F(".04")**2 < 3*F(".047")**2
assert F(".34")*R > 4*U
assert F("1.01")*F("4e-5")*(4+5*F("1.254")) < F(".00043")
assert p(6)*(2*(e*R+100*(e*R)**2)+100*e*R+R*tail(F(256), 200)) < p(-39)
assert F(".08")/F(".36")+F(".003") < F(".23")
assert F(".04") + F(".81")*F(".3") < F(".3")
H = 128
for L, slope, bound in [(R/50,F(".006"),3*p(-36)), (R/200,p(-22),2*p(-55))]:
    assert slope/(1+L-3*H)+3*p(-80)/F(".39") < bound
assert 100*230*3*p(-36)*H**3+1000*H*tail(F(H**2,16), 200)+p(-60) < 2*p(-25)
assert 46*2*p(-55)*(3*H+F((3*H)**2,4)) < p(-42)
assert p(4)*e*R + p(8)*R*tail(F(5000),200) < p(-42)
assert F(".23")*F("1.001")+F(".04")+p(-34) < F(".28")
print("Mesoscopic fit, force and torque scales passed")

Q = 2*R
assert (F(".03")*e+e**2*Q)*Q**2 < p(-13)
assert F(".03")*e*Q+e**2*Q**2 < F(1,4)
assert (6*p(-29))**2+pi*Q**2*tail(F(5000),200) < p(-56)
assert 4*(101+4*F(".03")) < 420
assert 20000*(420*3000*e*Q**2 + 6*p(-28)*5*p(17)) < F(1,2000)
assert Q < (5*p(17))**2
assert (F(3,4)/F("1.773") - F("1.415")*F(".06")) > F(1,3)
assert F("1.773")**2 > pi
assert F(1,2000)/F("6.28") + 4*p(-6) + 200*e < p(-4)
print("RJ1 passed")

e, a, lam = p(-115), 2*p(-27), 5*p(-20)
assert (3*p(51)*e)**3 < a**7
assert 16*2*p(36)*e < (2*p(-39))**2 and (lam-e)**2 > 2*p(-39)
assert 1/(2*pi*exp_upper(F("13.001")**2/2)) > p(-39)
assert F(".009")*p(-39)*p(-14)/20 > 2*p(-79)
assert 8*p(7)*lam**2+1100*4*p(5)*lam+819200*tail(F(800)) < 3*p(-11)
assert (4+6000/F(".025"))*a**2 < p(-47)
assert lam+102*a < p(-15)
assert 3*p(-5) < F(1,10001)
print("RJ2 passed")
