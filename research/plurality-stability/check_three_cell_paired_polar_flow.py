"""Directed scalar checks for PPF2 and PPF3. Run with python-flint."""
from flint import arb, ctx

ctx.prec = 100
pi = arb.pi()
star = 3 / (2 * (2 * pi).sqrt())
assert 2 / (1 + arb(".6")) * star / 3 < arb(".25")
assert (pi / 2).sqrt() * 72 * arb(".0601") < arb("5.43")
assert 2 / pi < arb(".637")


def moments(left, right, steps=4096):
    """Enclose integrals of w, w cos(8 log R), w sin(8 log R)."""
    h = (right - left) / steps
    mass, real, imag = arb(0), arb(0), arb(0)
    for j in range(steps):
        r = left + (j + arb("0.5", "0.5")) * h
        w = (-r*r / 2).exp() / (2*pi)
        mass += w
        real += w * (8*r.log()).cos()
        imag += w * (8*r.log()).sin()
    spread = (real**2 + imag**2).sqrt()
    return mass*h, (mass-spread)*h/2, (mass+spread)*h/2


amp, s, floor = arb(".18"), arb(".85"), arb(".15")
slope = 2*pi*amp*4
assert arb(1)/3 - amp > floor
assert s*(arb("2.6") + 5 + 1/arb(".15") + 20) + 1/(pi*arb(".2")*floor) < 41
assert 1/(1+(1-s*s).sqrt()) + 1/(2*(1+(1-s*s/4).sqrt())) < arb(".95")
mass, _, upper = moments(arb(".2"), arb("2.6"))
_, lower, _ = moments(arb(".35"), arb("2.35"))
radial = slope * (mass * upper).sqrt()
joint = star - 3*arb(".2")/(2*pi) + (s*slope-arb(".95")*s*s)*lower
t = arb(".003")
budget = star + arb("5.43") * t.tan() + arb(".637")*41*t
assert radial < arb(".54") < star
assert joint > arb(".712")
assert budget < arb(".694")
assert joint - 41 * arb(".00043") > budget
print("PASS PPF2 constants, PPF3 radial < .54, joint > .712, budget < .694")

# PPF6. Endpoint and monotone worst cases.
angle = arb(".37")
k = (pi/2).sqrt()
c = 1/k
assert angle.cos() < arb(".9335")
assert 3/(2*pi**2) < arb(".16")
assert 4*(3/(2*pi)-arb(".08")*angle)/3 > arb(".4")
assert 1/(6*(16+angle.tan()**2)) > arb(".009")
assert k*(1-angle**2/2)*(72*arb(".009")-arb(".08")) > star*angle/2
assert arb(1)/3+arb(".4")*angle/arb(6).sqrt() < arb(".4")
assert arb(3).sqrt()*arb("-.5").exp()/(2*pi).sqrt() > arb(1)/3
assert 2*pi*arb(".4")*angle*c < 1
assert 4*pi**2/(6*(2*pi).sqrt())*(arb(".4")*c)**2 < k*arb(6).sqrt()/(8*c)
print("PASS PPF6 uniform obstruction constants")
assert (2+8*arb("-1.5").exp())/(2*pi).sqrt() < arb("1.52")
assert 4*pi**2/(6*(2*pi).sqrt())*(arb(".3")*c)**2 < k*(arb(6).sqrt()-arb("1.52"))/(8*c)
print("PASS PPF6 with halved Taylor allowance")
