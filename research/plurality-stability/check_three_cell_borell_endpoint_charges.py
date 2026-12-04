"""Directed scalar checks for the Borell endpoint obstructions.

The checker evaluates the closed simplex formulas and the quoted
elementary Gaussian bounds. It does not replay the surface limit,
semigroup identities, conditional-law construction, or interval-coloring
moment proof.
"""
from flint import arb, ctx

ctx.prec = 96
pi = arb.pi()
rho = arb(4) / 5

def phi(x):
    return (-x*x/2).exp() / (2*pi).sqrt()

def cdf(x):
    return (-x/arb(2).sqrt()).erfc()/2

def ray_integral(correlation):
    return (pi/2 + correlation.asin()) / (
        4*pi*pi*(1-correlation*correlation).sqrt()
    )

simplex_stability = (
    arb(1)/3
    + 3*((-rho).acos()**2 - (rho/2).acos()**2)/(4*pi*pi)
)
binary_mass = (1 + (2*simplex_stability-1).sqrt())/2
assert binary_mass > cdf(arb(91)/100)
assert 2*phi(arb(91)/100)**2 < arb(7)/50
signed_conditional_simplex = (
    (1-rho)*(6*ray_integral(rho)+3*ray_integral(-rho/2))
)
assert signed_conditional_simplex > arb(29)/200

# For d = 1-rho <= 3/1000 the upper slab charge bound is
# increasing in d, so evaluate it at its upper endpoint.
d_max = arb(3)/1000
slab_charge_bound = 4/ (pi*d_max.sqrt()) * (-4/(25*d_max)).exp()
assert slab_charge_bound < arb(1)/100
assert (1-d_max)/(2*pi) > arb(1)/100

print("Verified closed-form scalars for both Borell endpoint obstructions.")
print("S_.8(T):", simplex_stability)
print("Binary posterior's large mass:", binary_mass)
print("Simplex conditional centroid energy:", signed_conditional_simplex)
print("Upper bound for high-rate slab initial charge:", slab_charge_bound)
