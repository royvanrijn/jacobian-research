"""Directed scalar checks for FAJ2–FAJ4. Run with python-flint and assertions."""
from flint import arb as A, ctx

ctx.prec = 136
pi = A.pi()
h = A(".01")
r = A(".9999")
p = A(".003")
b = A(".46")
k = A(".17")
v = A(".145")
s = A("1.0001")
rad = A(".30")
assert __debug__ and r*r < 1-h*h
assert p < v**3 and k*v*v < rad
assert (2/(1+r)).sqrt() < s
assert 3/(pi*(1+r)**2) < A(".24")
assert 2/(1+r)**2 < A(".501")

# Conditional transfers to and from the free region, measured in h^7 or p.
assert (r*b-rad)**2/2 > 10*h*h*(-h.log())
assert A(2).sqrt()*((h+3)*A(".002")*p+3*h**7) < A(".001")
assert 2*h**3 < A(".00001")
# For separated pieces the conditional drift from |X| <= .30 is <= .30 h^2.
assert (A(22).sqrt()-A(20).sqrt())*(-h.log()).sqrt() > rad*h
assert 4*h**3 < A(".00001")

# Normalize disk losses by h p^2. The ray test uses h/p^(2/3) <= .1.
d = s/10
m = [(2/pi).sqrt(), 4/pi, 3*(2/pi).sqrt(), 16/pi]
ray = A(".24")*s*sum(c*d**j*((k+v)*m[j]+d*m[j+1])
                     for j, c in enumerate([k*k, k, A(1)/4]))
assert ray < A(".0061")
# Area test, convex in H for .1 <= H <= 1, then decreasing.
for H in [A(".1"), A(1)]:
    cost = A(".501")*k*k*(k*k/H+k*s*(pi/2).sqrt()+s*s*H/2)
    assert cost < A(".011")
mass = k*k*v/A(2).sqrt()
assert mass < A(".003")
reserve = A(".75")*A(".783")-A(".277")-A(".0105")-A(".0003")-A(".275")
assert reserve-A(".75")*A(".001")-A(".004")-A(".00001") > A(".0196")
assert A(".0196")-A(".011")-A(".75")*mass > A(".006")
print("PASS FAJ2–FAJ4  ray", ray, "mass", mass)
