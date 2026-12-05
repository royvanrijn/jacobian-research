"""Directed constants for the weighted first-harmonic core chart."""

from flint import arb, ctx

ctx.prec=100
lo,hi=arb(9)/10,arb(91)/100
dl,dh=1-hi**2,1-lo**2
sigma_min=dl/(1+3*hi/16)
sigma_max=dh/(1+3*lo/16)
pi=arb.pi()
gamma=pi.sqrt()/2
c1=3*arb(3).sqrt()/(2*pi)
maxB=arb(1)/10**7
coef=pi*lo*dl/(6*(1+3*hi/16)**3)
assert coef>arb(1)/20
assert coef*c1*(c1**2-maxB/coef).sqrt()+coef*c1**2>arb(1)/16
beta=(1-3*hi/16)/(2*dh)

def constants(R):
    ell=2*hi*R/dl
    mult=arb(2).sqrt()*gamma*sigma_max**(arb(3)/2)/dl**2
    xi=ell/(2*beta.sqrt())
    I0=pi.sqrt()*((ell*ell/(4*beta)).exp())*(1+xi.erf())/(2*beta.sqrt())
    I1=(1+ell*I0)/(2*beta)
    I2=(I0+ell*I1)/(2*beta)
    u=hi/dl
    v=hi**2*R/dl
    return (mult*I0).sqrt(), (mult*(u*u*I2+2*u*v*I1+v*v*I0)).sqrt()

strip=arb(1)/4
kap=(strip**3-(strip/2)**3)*(-strip**2/(2*sigma_min)).exp()/(3*arb(2).sqrt()*gamma*sigma_max**(arb(3)/2))
assert kap*(120/(2*pi))**2>16
assert 120*maxB.sqrt()<pi/3
lip=hi/dl.sqrt()*(2/pi).sqrt()
assert lip<arb(176)/100
Ks,_=constants(strip)
assert Ks<arb(259)/100
assert lip*strip*120+8*Ks<74

R=arb(3)/25
K0,K1=constants(R)
assert K0<arb(172)/100 and K1<arb(642)/100
H=arb(2).sqrt()*hi**2/dl
assert H<arb(682)/100
singular=3*lo/(4*(pi*dh).sqrt())
assert singular>arb(87)/100
grad=arb(2).sqrt()*8*K1*maxB.sqrt()
origin=arb(2).sqrt()*(74+8*K0)*maxB.sqrt()
score_ball=arb(3)/250
assert H*R+grad<singular
assert origin+grad*R+H*R**2/2+score_ball<singular*R
print("Core weighted K0,K1, strip weight",K0,K1,kap)
print("Jacobian reserve, boundary reserve",singular-H*R-grad,
      singular*R-origin-grad*R-H*R**2/2-score_ball)

apex_radius = arb(13)/200
assert origin+grad*apex_radius+H*apex_radius**2/2 < singular*apex_radius
print("Apex disk radius",apex_radius)

pair_gradient=3*lo/(2*(2*pi*dh).sqrt())
pair_hessian=hi**2/dl
pressure_and_score=(74+8*K0)*maxB.sqrt()
assert pair_gradient>arb(123)/100
assert pair_hessian<arb(482)/100
assert pressure_and_score<arb(2776)/100000
s_min=arb(7)/100
margins=[pair_gradient*s/2-pair_hessian*s*s/2-pressure_and_score for s in (s_min,R)]
assert all(margin>arb(3)/1000 for margin in margins)
tube_derivative=pair_gradient*arb(3).sqrt()/2-pair_hessian*R-8*K1*maxB.sqrt()
assert tube_derivative>arb(46)/100
print("Annular signed-distance reserves",margins,"tube derivative",tube_derivative)
