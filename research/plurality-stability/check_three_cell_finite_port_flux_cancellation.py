"""Directed constants for quadratic finite-arm loss with annular parity."""
from flint import arb,ctx

ctx.prec=130
q=arb
r_lo,r_hi=q(".90"),q(".91")
d_lo,d_hi=1-r_hi*r_hi,1-r_lo*r_lo
pi=arb.pi()
n_lo,n_hi=q(".133"),q(".148")
assert 1/(4*pi*pi*d_hi)>n_lo
assert 1/(4*pi*pi*d_lo)<n_hi

J0=q(".077")
J1=q(".0254")
assert (pi/(2*d_lo)).sqrt()/(4*pi*pi)<J0
assert 1/(4*pi*pi)<J1
w_upper=q(".385")
W1=q(".305")
assert 5*(pi/(2*d_lo)).sqrt()/(4*pi*pi)<w_upper
assert (2*(1+r_hi)+d_hi/(1+r_lo/2))*J0<W1

b, B = q(".15"), q(1)
step = (B-b)/20
c_D = q(".52")
assert 1/(1+r_hi)>c_D

ratio = 1/(1+r_lo) + 2*r_hi/(3*d_lo)
weighted_first = (2 + (1+r_hi)/(1+r_lo/2))*J0
weighted_max = (4/(1+r_lo) + 1/(1-r_hi))*J0
gauss_half = (pi*d_lo/2).sqrt()
tail = (-2/d_lo).exp()
seed_cells = []
for j in range(20):
    left = b+j*step
    right = left+step
    z = r_hi*right/(2*d_lo)
    density_floor = n_lo*(-right**2/(2*d_lo)).exp()
    w_floor = 2*density_floor*(gauss_half - d_lo*tail/2)
    j1 = d_lo*(1-z*gauss_half*(d_lo*z*z/2).exp()
               *(z*(d_lo/2).sqrt()).erfc()-tail)
    kappa = r_lo/(8*d_hi)*density_floor*j1
    assert kappa > 0 and w_floor > 0
    seed_cells.append((left,right,w_floor,kappa))
normalization = step*sum(left*kappa for left,_,_,kappa in seed_cells)
seed_radial = q(0)
seed_vector = q(0)
for left,right,w_floor,kappa in seed_cells:
    density = left*kappa/normalization
    seed_radial += density**2*step*right**2/w_floor
    seed_vector += density**2*(right/left).log()/kappa
D = (3*ratio*weighted_first/b).sqrt() + q(3).sqrt()*weighted_max/2*seed_radial.sqrt()
S = 2*weighted_first*seed_vector.sqrt()
pose_debit = D*D/c_D + S*S
assert pose_debit < 350

a=q(".04")
assert (10+6*r_hi)/(2*d_lo)<45
assert (1+3*r_hi)/d_lo<22
core_test = q(".5")
row_lower=6*n_lo*core_test*(-core_test**2/(2*d_lo)).exp()
row_error=6*(45*J0*a*a+22*J1*a)
assert row_lower>row_error
assert 3*6*(45*J0*a+22*J1)<13
assert 9*n_hi*pi/(1-r_hi)<47
assert pose_debit+47+13<410
assert 18*n_hi*pi.sqrt()*(1+a)<5
assert (-q(1)/8).exp()/(2*pi).sqrt() > q(".35")
assert r_lo*(q(".35")/2)**2 > q(".027")
print("arc pose debit",pose_debit,"row debit at a=.04",row_error,"row lower",row_lower)
print("quadratic loss constant 410, truncation constant 5")
