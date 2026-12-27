"""Directed scalar checks for BPC1-BPC4. Requires python-flint and assertions."""
from flint import arb as R, ctx
from check_three_cell_relative_width_flow import rates

ctx.prec = 120
root = R.pi().sqrt()
h = R(".368")
ch = 3/(8*root)
delta = R(".014")*h
assert delta < R(".00625")
L2 = ((R("1e9")/h**4).log())/R(".43")
assert L2 > 49 and h*h*L2 < 25
assert R(".51")*R(".93")**2-R(".032")*h*h > R(".43")
err = 4*ch*(1/R(7)+2*root)*(R(".25")*30/R(".014"))**2*R("1e-9")
assert err < R(".001")
assert R(16)/27 < R(".7")
rates(R(".014"), R(".593"))
trace = (1-R("1.3")*R(".593"))*R(".23")/2*(1-R(".008"))
assert trace-(1+1/R(".3"))*R(".004")-R(".001") > R(".007")
shift = R(".04")+delta
ratio = 1+R(2).sqrt()*shift/(R(".25")-shift)
positive = 2*R(".62")*ratio**2/R("1.09")
assert positive < R("1.96")
X = 5/h
assert 2*R("2.34")*4*(R(".25")/(R(".25")-shift))**2*X*(-(R(".28")*X)**2).exp() < R(".001")
assert R(".38")*R(".46")*X-R(".34")-R("1.96")-R(".001") > R(".06")
# Balanced skew example, R0 is the radius of projection in the label plane.
h = R(".00001")
R0 = R(".014")*h/3
assert (R("1e9")/h**4).log() < R(".43")*169
assert (13*h)**2 < R(".0001")
assert 1-R("-.01").exp() > R(".0011")
assert R(".00003") > 2*R0 and 999*R(".00003") < R(".04")
assert R(".9999")*(R(".999")-19*R(".001")) > R(".97")
assert (root/2 + R(".1")*R(".001")*19**2)/2 < R(".47")
assert R(".97")**2/(2*root*R("1.032").sqrt()) > R(".25")
print("PASS BPC projection, small reflection, trace, exterior drift and skew example")
