"""Directed constants in THREE_CELL_ANGULAR_REVERSALS.md with python-flint."""
from flint import arb as A, ctx
ctx.prec = 160
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
pi = A.pi()
p = 2*pi
phi = 1/p.sqrt()
m = (pi/2).sqrt()
r = A(".9335")
h, b = A(".36"), A(".187")
delta = A(".004")
s = A("1e-5")
u = A("8e-9")
v = A("9e-7")
a0 = A("2e-8")
assert 1-r**2 < h**2 and h/(1+r) < b
assert a0*h < u and u**A(".75") < v
assert A(3).sqrt()*A("5e-9")/pi+A(2).sqrt()*s*s/2 < A("6e-9")

# OR1 and OR2
assert 1/A(3)-2*delta/p > A(".2")
assert pi/2+2*delta < p/3 and (2*delta).cos() > A(".99")
assert A("1.98")*r/p**2*(2*m-3*(m-1/m)) > A(".05")
assert 2*3/3 < 3
assert 18*m/p**2 < A("1.2") and m/2 < A(".63")
a = A("1.2")*delta/A(".05")
assert A(".03")*(1-a) > A(".027")
assert A(".03")*3*a < A(".01")
assert A(".97")*A(".037")-A(".03")*A(".63") > A(".016")
print("OR1–OR2 centered reversal reserve passed")

# OR3
assert A(1).cos() > A(".54") and A(".25").exp() < A("1.3")
assert (-A(".5")).exp()-A(-1).exp() > A(".2")
assert A(".2")/p**2 > A(".004")
lo = 1-(-A(".125")).exp()
mid = (-A(".125")).exp()-(-A(".5")).exp()
assert (4+8*lo/mid)/r < 9
assert 5+(4*h*h/r+10)*8/7 < 20 and 2+2*(1+h*h) < 5
# n^2 <= 8+.000128 max(1,a), sqrt(a) <= 2(1+x).
assert A(".4")/(p**2*(8/r+A(".000128")*(1/r+2))) > A(".001")
assert (A(".5")/A(2).sqrt()).erf() < A(".4")
rectangle = ((A("1.5")/A(2).sqrt()).erf()-(A(".5")/A(2).sqrt()).erf())/2
assert rectangle*(1/A(2).sqrt()).erf() > A(".1")
print("OR3 changes and fragmentation passed")

# OR4
assert 6*delta/p < A(".004")
assert 3*delta**2*m < A(".008")**2
assert A(".375")*(-h*h/2).exp() > A(".27")
assert 4/A(".27") < 15 and 8/A(".27") < 30
c = 4*phi/p
assert (c*A(".016"))**2*h**2*b/(4*A(".001")*A(".05")) < A(".003")
assert c*(200000*a0/(1+r)+40*b*u/A(".05")+10000*(h*u+v)/(1+r))+A(".001") < A(".005")
k = 4*phi*delta
assert k*2 < A(".02")
assert 2*b**2*u + k*(2*A(".004").sqrt()+1)+A(".0031") < A(".02")
print("OR4 moving angle passed")

# OR5
assert A("1e4")*(-1/(4*u.sqrt())).exp() < u**5
assert u < A(".0001")
assert (u**2+2*h*v)/(1+r) < v
assert (u**2+2*b*v).exp()*b < A(".19")
assert 24*m/p**2 < 1
assert (4/p)*(A(".001")+A(".19")*m) < A(".2")
assert (4/p)*A(".19")+A(".38")+2*(A(".001")*m+A(".38")) < 4
assert 2*A(".19")*m < 2
assert (2/p*A(".2")*A(".008"))**2*h**2/(4*A(".001")*A(".05")) < A(".003")
assert 12*v/p/A(".05") < A(".001")
assert 3*v+v/A(".05")+A(".002") < A(".005")
assert (2*u*u).exp()*4/3 < 2
assert (2*u*u).exp()*(m*(A(4)/3)**A("1.5")+u*2/3) < 3
assert (phi/A(2).sqrt()*m.sqrt())**2*h**2*b/(4*A(".014")) < A(".046")
assert A(".0031")+4*b*A(".004")*2+3*phi*A(".004")+A(".046") < A(".11")
print("OR5 long angles and localized correction passed")

# OR6
assert A(2).sqrt()*(s**3/3+6/p*A("5e-5")*m) < A(".00009")
assert A(".00009")+A(2).sqrt()*(4*s+a0) < A(".00016")
assert (A("6e-9")+A(".00016")*a0)/A(".42") < a0
assert (a0/(2*s)).asin()+A("5e-5") < A(".002")
ratio = (2*s*s+2*u*h*s+u*u/2).exp()
assert ratio*A(2).sqrt() < 2
assert 2*(A(".34")*A(".002").sin()-A(".00016")*A(2).sqrt())*r/ratio > A(".0008")
assert 2*ratio < 5 and 4*phi*2/A(2).sqrt() < 3
assert 81*2*s*h*h*b/(4*A(".0005")) < A(".04")
assert A(".0008")-A(".0005")-A("4.2")*s > 0
print("OR6 displaced center, disk and balance passed")
