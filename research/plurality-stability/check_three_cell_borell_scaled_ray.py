"""Verify the explicit scaled-ray reversal interval for joint Borell values."""

from flint import arb, ctx

ctx.prec=96
N=8192
width=arb(8)/N
sqrt2=arb(2).sqrt()
sqrt3=arb(3).sqrt()
norm=1/(2*arb.pi()).sqrt()
def phi(x):
    return norm * (-x * x / 2).exp()


def Phi(x):
    return (-x / sqrt2).erfc() / 2


def integrals(z,p=True,b=True,d=True):
    pp=arb(0)
    bb=arb(0)
    dd=arb(0)
    for k in range(N):
        x=width*arb(arb(k)+arb('1/2'),arb('1/2'))
        p0=phi(x)
        s=z+x/sqrt3
        if p: pp+=p0*Phi(s)
        if b or d:
            base=p0*phi(s)
            if b: bb+=x*base
            if d: dd+=base
    return width*pp,width*bb,width*dd

p78,_,dp78=integrals(arb(39)/50,b=False)
p90,db90,dp90=integrals(arb(9)/10)
_,db100,_=integrals(arb(1),p=False,d=False)
tail=norm*Phi(arb(-8))
assert p78>Phi(-arb(19)/125)
assert p90>Phi(-arb(1)/8)
assert dp78+tail<arb(12)/125
assert dp90+tail<arb(21)/250
assert db90>arb(47)/1000
assert db100>arb(203)/5000
assert norm<arb(2)/5
assert (arb(47)/1000-(arb(19)/125)*(arb(12)/125))/(arb(2)/5)>arb(3)/40
assert (arb(203)/5000-(arb(1)/8)*(arb(21)/250))/(arb(2)/5)>arb(3)/40
assert (arb(39)/50)*(arb(19)/20)*(arb(3)/40)>arb(1)/20
print("Directed b, p tests and derivative margin passed")
for v in [p78,p90,dp78+tail,dp90+tail,db90,db100]:
    print(v)
