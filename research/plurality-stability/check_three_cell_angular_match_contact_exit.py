"""Arb checks for the uniform angular-matched slope constants."""
from flint import arb, ctx

ctx.prec = 100
l,u=arb(9)/10,arb(91)/100
d=1-u*u
assert 4/(3*u*(1-u))<17
assert 4/(1-3*(1-l)/(4*(1+l)))<5
assert (1+u*u)/(l*l*d)<arb(132)/10
assert (1-l)/(l*l*(1+l)*(-u.log()))<arb(7)/10
assert 2*(1+u*u)/(l*l*l.sqrt()*d)<28
g=arb(1)/1000
assert 31*g*g*(5/(g*g)).log()+28*g*g/(arb(2)/5)<arb(55)/10**5
assert arb(41)/10-4+2*(1-l)**2/l*4-2*(arb(21)/10-2) < -arb(1)/100
print("Angular-matched slope constants verified")
