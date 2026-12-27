"""Directed constant checks in THREE_CELL_POLYNOMIAL_NEIGHBORHOOD.md."""
from math import factorial
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 160
pi = A.pi()
phi = 1/(2*pi).sqrt()
root2 = A(2).sqrt()
r = A(".9335")
h, b = A(".36"), A(".187")
assert 1-r*r < h*h and h/(1+r) < b

def Phi(x):
    return (1+(A(x)/root2).erf())/2

# PN1, t=h_actual/2. Bound after multiplying by h_actual^4.
assert 4/(r*A("1.75")) < 3
assert 3+(4*h**3/r+6)/(1-h*h/8) < 20
assert 20*(2+2*(1+h*h)) < 120

# PN2. The parameter below equals sqrt(a) times the box scale.
s = A("1e-5")
assert 17*A("1e-24")/(8*pi*s**2*(-8*pi*pi*s**2).exp()) < s**2/16
assert (-2*pi*pi*A(".01")**2).exp()-((2*pi*(A(1)/6-A(".01"))).cos()-1).exp() > A(".25")
assert 2*pi/A(1).exp().sqrt() < 4
assert A(".005")-4*45*s > 2*pi*A("1e-24")
assert (-A(2)).exp()/(2*pi) > A("1e-24")

# PN3. On the rectangle, a lies between .46*x*(1+x) and 3*x*(1+x).
assert (Phi("1.5")-Phi(".5"))*(2*Phi(1)-1) > A(".1")
assert r/2 > A(".46") and A(".46")/7 > A(".05")
assert (pi/3).sin()/pi > A(".27")
assert 1+36+20/(A(".005")*A("1e-24"))+30*10*20 < A("1e29")
assert 36/(A("1.5")*A(".27")**2) < 10000
assert 3*(1+2+40000) < 200000
assert (200000+2*pi**2+2)/A(".54") < 10**6
assert 1+A(2**15*factorial(15))**A(".1") < 60
assert 2*2*60*A("1e35")**A(".9") < A("1e40")
print("PN1–PN3 radial, angular and orientation estimates passed")

# PN4. Small, large and far comparable concentrations.
for c,d in zip((".4",".54",".68"),(1,A(5)/6,A(1)/2)):
    assert 2*(1-(pi*d).cos())/(pi*d)**2-A(c) > A(".004")
assert A(".001")*A(-12).exp() > A("1e-9")
for a, t in [(20,A(1)),(1100,A(".1"))]:
    assert (t*A(".29")-A(a).sqrt()*(-A(".32")*a).exp())/4 > A("1e-9")
assert A(".3")*2/15 > A(".0399")
assert 4*A(128).exp()*A("1e-60") < A(".001")
assert A(".04")*r > A(".037")
assert 120*(2*A("1e9")+16/A(".038"))*2 < A("1e12")

# PN5. Translate the score, keeping the sign of the balance term.
assert ((1+h*h)/A(".15")).sqrt() < 4
assert 1+1/(2*r*r) < 2
assert 4/A(".15") < 36
assert 3*phi/(2*root2) > A(".42")
assert (6+A(".01")*30)/A(".42") < 30
assert 4+30*(1+3*phi) < 100
assert 1+60+30*(4+30)+3*phi*30**2 < 6000
assert (A(99)*A(".01")**2/2).exp()*11*2 < 30
assert 60+30*2/r.sqrt() < 200
assert Phi(1)-A(".5") > A(".34")
assert 2*root2 < 12*A(".34")
assert (4*phi/(4*root2)*(pi/2)**A(".25"))**2*h**2*b/A(".08") < A(".033")
assert phi*b*A(".1") < A(".008")
assert 3*phi**2*(-A(".005")).exp()*Phi("-.1") > A(".21")
assert A(".21")-A(".033")-root2*b*A("1e-60")-8*phi*A("1e-30") > A(".1")
assert (200+48*b)*6000 < 10**7
print("PN4–PN5 retained differences, clipping and signed translation passed")

# PN6. The estimates below round down powers of h using 0 < h < 1.
assert 10**12*(1+40+4*10**16) < 10**29
assert A("1e40")*A("2e29")**A(".9") < A("1e67")
assert 67*10 < 75*9 and 16*10 < 18*9
assert 130*(196*9-10*100) > 100*900
assert 22*(196*9-10*100) > 18*900
assert A("1e-75")-A("1e-100") > A("1e-80")
print("PN6 local deficit passed")
assert 40*10-190*9 <= -131*10 and 34*9-8*10 >= 22*10
