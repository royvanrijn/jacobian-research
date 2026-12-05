"""Directed replay of the small cyclic score threshold from CDE4–CDE6."""
from flint import arb, ctx

ctx.prec = 100
lower, upper = arb(9) / 10, arb(91) / 100
b_squared = (arb(16) / 10**8) ** 2
mass = arb(2) / 3
cutoff = arb(35)
assert b_squared < mass * arb(-2).exp()
assert 1 + 5 * lower ** 2 - 5 * lower > 0
radial = 3 * b_squared + upper / (4 * (1 - upper) ** 2) * (
    4 * (1 + upper) ** 2
    * (cutoff ** 2 * b_squared
       + (-cutoff).exp() * (2 * cutoff ** 2 + 6 * cutoff + 6))
)
noncyclic = (
    (2 + lower + 1 / lower) * b_squared * ((mass / b_squared).log() / upper.log()) ** 2
)
total = radial + noncyclic
assert total < arb(2456) / 10**11
assert total < arb(25) / 10**9
print("Cyclic cutoff b <= 1.6e-7 gives dilation bound:", total)
