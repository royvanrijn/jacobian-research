"""Enclose score, price and derivative margins for the larger winner basin."""
from flint import arb, ctx

ctx.prec = 100
a = arb(".90")
b = arb(".91")
sa = (1 - a*a).sqrt()
sb = (1 - b*b).sqrt()
D0 = arb(4) / 10000
pi = arb.pi()
angle = arb(13) / 40
P = arb("15.61")
spectator = 40
q = arb("0.261")
m = D0 / 2

def cdf(x):
    return (1 + (x / arb(2).sqrt()).erf()) / 2

def pdf(x):
    return (-x*x/2).exp() / (2*pi).sqrt()

def translated_disc_partial(L, M, N=64):
    poisson = (-M).exp()
    value = arb(0)
    for j in range(N+1):
        mass = L.gamma_lower(j+1, regularized=1)
        assert mass.is_finite() and mass > 0 and mass <= 1
        value += poisson * mass
        poisson *= M / (j+1)
    assert M < N+2
    tail = poisson / (1 - M/(N+2))
    return value, tail

# Neyman-Pearson disc of radius .54 lies strictly beyond the
# radius that gives the prescribed standard-Gaussian mass.
radius = arb(54) / 100
center = arb(17) / (5*b)
p_low, _ = translated_disc_partial(radius*radius/2, center*center/2)
q_low, q_tail = translated_disc_partial(
    (radius/sb)**2/2,
    (center*sb)**2/2,
)
assert p_low > m and q_low + q_tail < q
print("posterior", p_low, q_low + q_tail, "upper", q)

Z0=arb(".84")
h=arb("4.185")
assert h*pdf(h*D0)*(cdf(Z0)-arb(".5"))>arb(".5")

def price(u):
    s=(1-u*u).sqrt()
    return h*(2/pi).sqrt()*u/s+((Z0*Z0+(h*D0)**2)/2).exp()/(s*s)
assert price(b)<P
print("price upper",price(b))

floor = arb(1)/3 - 2*P*D0/3
reference_drop = (
    spectator*a/sa * pdf(spectator*b*D0/sb + 1/arb(3).sqrt())
    * (2*cdf(arb(1))-1)
)
assert reference_drop > arb("0.5").exp()/(2*sb*sb) + arb(2*P)/3
print("compact spectator coefficient", reference_drop-arb("0.5").exp()/(2*sb*sb)-arb(2*P)/3)

mid_low = floor-cdf(-a/(2*sa))-D0*arb(2).exp()/(2*sb*sb)
mid_high = floor-cdf(-a/sa)-q
assert mid_low > arb(".169") and mid_high > arb(".048")
print("compact spectator seed",mid_low,mid_high)

start = arb("3.1")
launch = arb("3.4")
# |alpha| in [arccos(start/launch), pi/2], measured from the pair ray.
assert start/launch < (pi/12).cos()
assert q_low + q_tail < q
delta_z = arb(1)/100
slab = (
    floor - cdf((spectator*D0-a*start)/sa)
    - cdf(-((1-b)*start-b*delta_z)/sb)
)
assert (1-b)*start > b*delta_z
assert slab > arb(".071")
print("slab propagation", slab)

physical_min = sb/20
assert physical_min > arb(".0207")
assert arb(".05")/2 > spectator*D0

Smax=arb(".05")
assert b*Smax/sb<1 and a*a>arb(1)/3
forward_lb = 3*b*angle.sin()/(40*(2*pi).sqrt()) * (-(b*angle.sin()/20)**2/2).exp()
price_error = D0*(price(b)+(Smax*Smax/2).exp()/(sb*sb))
m_small = forward_lb-price_error
assert m_small > arb(".00011")
print("inner forward transfer endpoint margin", m_small)
back_depth = physical_min*arb(3).sqrt()/2
back_lb = (cdf(2*a*back_depth/sa)-arb(".5"))/2
back_margin=back_lb-D0*(P+(Smax*Smax/2).exp()/(sb*sb))
assert back_margin>arb(".006")
print("inner backward transfer margin",back_margin)

def forward(R):
    return cdf(a*R/(2*sa)) * (2*cdf(a*R*angle.sin()/sa)-1)

for j in range(1,68):
    lo = arb(j)/20
    hi = arb(j+1)/20
    assert forward(lo) - D0*(P+(hi*hi/2).exp()/(sb*sb)) > arb(".005")
delta = arb(".022")
assert sa/20 < delta
mirror = (
    3*a/(2*(2*pi).sqrt()*sa)*(pi/3+angle).cos()
    - b*b/(sb*sb)*delta
    - 2*D0*(delta*delta/2).exp()/(sb*sb)*(delta+arb("-.5").exp()/sb)
)
assert mirror > arb(".13")
print("central reflection margin", mirror)

rotation=2*pi*D0/(3*(-delta*delta/2).exp())
assert rotation<arb(1)/1100 and angle+rotation<pi/6
print("common rotation",rotation)

assert angle > pi/12 and angle < pi/6
assert 4*angle < 2*pi/3
assert 3*angle < pi/3
