from flint import arb, ctx

ctx.prec = 100
pi = arb.pi()
slabs = 1024
max_diag = 0.0
for j in range(slabs):
    l = arb(9)/10 + arb(j)/(100*slabs)
    u = l + arb(1)/(100*slabs)
    r = l.union(u)
    h2 = 1-r*r
    h = h2.sqrt()
    g = (1-r*r/4).sqrt()
    a = (-r).acos()
    b = (r/2).acos()
    C = 3*(a*a-b*b)/(4*pi*pi)
    S1 = 3/(2*pi*pi)*(a/h+b/(2*g))
    S2 = 3/(2*pi*pi)*(1/h2+a*r/(h2*h)-1/(4*g*g)+b*r/(8*g*g*g))
    mu = r*S1/C
    assert 2 < mu < 3
    cap = h2/(8*r*r)*(r*r*S2-4*r*S1+6*C)
    assert cap < arb(51)/500, (j, cap)
    max_diag = max(max_diag, float(cap.upper()))
print("Directed tangent cap <= 0.102; max enclosure diagnostic:", max_diag)
