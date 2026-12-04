from flint import arb, ctx, fmpq as Q

ctx.prec = 100
rlo, rhi = Q(9, 10), Q(91, 100)
dlo, dhi = 1 - rhi*rhi, 1 - rlo*rlo
klo, omega, b = rlo/dhi, Q(479, 1000), Q(1, 5)
vhi = klo*dlo/2
cfirst = 9/(4*Q(22, 7)**2)

assert (1-vhi*vhi/4)/2 > omega
assert klo*b*b <= vhi
assert cfirst*omega*klo*dlo*dlo/2 > Q(2, 263)
assert 2*(dlo-b*b/(2*dlo))*omega*klo*b*b > Q(1, 100)
assert ((-arb(rhi*rhi*(1+b*b)/(2*dlo))).exp()/dhi-arb(Q(2, 5))).lower() > 0
assert omega*klo*b > Q(9, 20)
assert ((-arb(b*b/2)).exp()-(-arb(1)/2).exp()-arb(Q(37, 100))).lower() > 0
assert Q(9, 50)*Q(37, 100) > Q(9, 200)
assert Q(1, 100)-Q(9, 25)*b*b*b/3 > Q(9, 200)*b
assert 2*b*b == Q(2, 25)
assert (cfirst*Q(9, 200)*Q(2, 3))**2 > 2*Q(1, 210)**2
print("PV1–PV4 directed bounds pass")
